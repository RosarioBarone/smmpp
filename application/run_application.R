CODE_DIR  <- "."
R_DIR     <- "../R"
DATA_FILE <- file.path(CODE_DIR, "data.RData")
OUT_DIR   <- file.path(CODE_DIR, "fits_w3p95")

TT        <- 36

K_GRID    <- 2:4
MODELS    <- c("gamma", "lognormal", "markov")
N_CHAINS  <- 4
NMCMC     <- 10000
BURN_IN   <- 0.2
J         <- 6
P_FULL    <- 0.3
WAIC_M    <- 100
WAIC_THIN <- 100
WAIC_J    <- 24
CHECKPOINT_EVERY <- 500
BURST_GAP <- 2
BURST_MIN <- 2
N_CORES   <- max(1, parallel::detectCores() - 1)
EXCLUDE   <- data.frame(model = character(0), K = integer(0))

local({ owd <- setwd(R_DIR); on.exit(setwd(owd))
  source("functions_G.R", local = globalenv())
  source("functions_LN.R", local = globalenv())
  source("sampler_sim_G.R", local = globalenv())
  source("sampler_sim_LN.R", local = globalenv()) })
if (!exists("SKIP_RUN")) dir.create(OUT_DIR, showWarnings = FALSE)

load_data <- function(file) {
  e <- new.env(); load(file, envir = e)
  lapply(e$data, function(d) list(Y = sort(d$Y), TT = d$TT, x = 1,
                                  Z = cbind(state = 1, sojourn = d$TT, cens = 1)))
}

find_bursts <- function(y, TT, gap = BURST_GAP, nmin = BURST_MIN) {
  if (is.character(gap)) gap <- BURST_GAP_AUTO
  if (length(y) < nmin) return(matrix(numeric(0), 0, 3))
  cl <- cumsum(c(1, diff(y) > gap))
  b <- do.call(rbind, lapply(split(y, cl), function(v)
    if (length(v) >= nmin) c(max(0, min(v) - gap / 2), min(TT, max(v) + gap / 2), length(v))))
  if (is.null(b)) matrix(numeric(0), 0, 3) else b
}
burst_path <- function(b, TT, K) {
  if (nrow(b) == 0) return(cbind(state = 1, sojourn = TT, cens = 1))
  cuts <- sort(unique(c(0, as.vector(t(b[, 1:2])), TT)))
  mids <- (head(cuts, -1) + tail(cuts, -1)) / 2
  st <- ifelse(sapply(mids, function(m) any(m > b[, 1] & m < b[, 2])), K, 1)
  len <- diff(cuts); keep <- len > 0; st <- st[keep]; len <- len[keep]
  r <- rle(st); ends <- cumsum(r$lengths)
  soj <- tapply(len, rep(seq_along(r$values), r$lengths), sum)
  cbind(state = r$values, sojourn = as.numeric(soj), cens = c(rep(0, length(soj) - 1), 1))
}
make_init <- function(data, K, model, chain) {
  set.seed(1e5 + 100 * K + chain)
  TT <- data[[1]]$TT; n <- length(data)
  if (identical(BURST_GAP, "auto")) {
    g <- unlist(lapply(data, function(d) diff(d$Y)))
    BURST_GAP_AUTO <<- if (length(g)) median(g) else TT
  }
  B <- lapply(data, function(d) find_bursts(d$Y, TT))
  nb <- sum(sapply(B, nrow)); Nb <- sum(sapply(B, function(b) sum(b[, 3])))
  Tb <- sum(sapply(B, function(b) sum(b[, 2] - b[, 1])))
  N  <- sum(sapply(data, function(d) length(d$Y)))
  if (nb == 0 || Tb <= 0 || N == 0) {
    rate <- max(N / (n * TT), 1e-3)
    lam_hi <- 3 * rate; lam_lo <- rate / 3; m_hi <- m_lo <- TT / 4
  } else {
    lam_hi <- Nb / Tb; lam_lo <- max((N - Nb) / (n * TT - Tb), 1e-3)
    m_hi <- Tb / nb; m_lo <- (n * TT - Tb) / (nb + n)
  }
  jit <- function(v, s) v * exp(rnorm(length(v), 0, s))
  sc <- if (chain <= 2) 1 else 2
  lambda <- jit(exp(seq(log(lam_lo), log(lam_hi), length.out = K)), 0.25 * sc)
  msoj   <- jit(exp(seq(log(m_lo), log(m_hi), length.out = K)), 0.25 * sc)
  cv     <- jit(rep(1, K), 0.2 * sc)
  o <- order(lambda); lambda <- lambda[o]; msoj <- msoj[o]
  data <- Map(function(d, b) { d$Z <- burst_path(b, TT, K); d }, data, B)
  par <- switch(model,
    gamma     = list(lambda = lambda, shape = 1 / cv^2, rate = 1 / (cv^2 * msoj)),
    markov    = list(lambda = lambda, shape = rep(1, K), rate = 1 / msoj),
    lognormal = { s2 <- log(1 + cv^2); list(lambda = lambda, sigma2 = s2, gamma = log(msoj) - s2 / 2) })
  list(data = data, par = par)
}

fit_file     <- function(model, K, chain) file.path(OUT_DIR, sprintf("fit_%s_K%d_chain%d.rds", model, K, chain))
partial_file <- function(model, K, chain) file.path(OUT_DIR, sprintf("partial_%s_K%d_chain%d.rds", model, K, chain))
fit_one <- function(model, K, chain, data) {
  f <- fit_file(model, K, chain)
  if (file.exists(f)) return(readRDS(f))
  seed <- 1e4 * K + 100 * chain + match(model, MODELS)
  ini <- make_init(data, K, model, chain)
  set.seed(seed)
  meta <- list(model = model, K = K, chain = chain)
  cp <- partial_file(model, K, chain)
  t0 <- proc.time()[3]
  fit <- tryCatch(switch(model,
    gamma     = run_gamma_sim_fit(ini$data, S = K, J = J, nMCMC = NMCMC, burn.in = BURN_IN,
                                  markov = FALSE, p_full = P_FULL, waic_M = WAIC_M,
                                  waic_thin = WAIC_THIN, waic_J = WAIC_J, verbose = FALSE, seed = seed,
                                  init = ini$par, checkpoint = cp,
                                  checkpoint_every = CHECKPOINT_EVERY, checkpoint_meta = meta),
    markov    = run_gamma_sim_fit(ini$data, S = K, J = J, nMCMC = NMCMC, burn.in = BURN_IN,
                                  markov = TRUE, p_full = P_FULL, waic_M = WAIC_M,
                                  waic_thin = WAIC_THIN, waic_J = WAIC_J, verbose = FALSE, seed = seed,
                                  init = ini$par, checkpoint = cp,
                                  checkpoint_every = CHECKPOINT_EVERY, checkpoint_meta = meta),
    lognormal = run_lognorm_sim_fit(ini$data, S = K, J = J, nMCMC = NMCMC, burn.in = BURN_IN,
                                    covariates = FALSE, p_full = P_FULL, waic_M = WAIC_M,
                                    waic_thin = WAIC_THIN, waic_J = WAIC_J, verbose = FALSE, seed = seed,
                                    init = ini$par, checkpoint = cp,
                                    checkpoint_every = CHECKPOINT_EVERY, checkpoint_meta = meta)),
    error = function(e) list(error = conditionMessage(e)))
  fit$model <- model; fit$K <- K; fit$chain <- chain; fit$init <- ini$par
  fit$cond_llik <- NULL
  fit$elapsed <- as.numeric(proc.time()[3] - t0)
  saveRDS(fit, f)
  if (is.null(fit$error) && file.exists(cp)) file.remove(cp)
  fit
}

full_P <- function(Pij_draw, K) embedded_matrix(Pij_draw, K)
all_perms <- function(K) do.call(rbind, permute(1:K))
par_draws <- function(fit) {
  K <- ncol(fit$lambda); nd <- nrow(fit$lambda)
  if (!is.null(fit$sigma2)) {
    mu <- matrix(fit$gamma[, , 1], nd, K); s2 <- fit$sigma2
    list(lambda = fit$lambda, mu = mu, sigma2 = s2,
         mean_soj = exp(mu + s2 / 2), cv_soj = sqrt(exp(s2) - 1))
  } else
    list(lambda = fit$lambda, shape = fit$shape, rate = fit$rate,
         mean_soj = fit$shape / fit$rate, cv_soj = 1 / sqrt(fit$shape))
}
relabel_chains <- function(fits) {
  K <- fits[[1]]$K; pr <- all_perms(K)
  pd <- lapply(fits, par_draws)
  feat <- function(p) cbind(log(p$lambda + 1e-6), log(p$mean_soj))
  allf <- do.call(rbind, lapply(pd, feat))
  ref <- apply(allf, 2, median)
  ref <- c(sort(ref[1:K]), ref[K + order(ref[1:K])])
  sc <- c(rep(sd(ref[1:K]) + 1e-3, K), rep(sd(ref[K + 1:K]) + 1e-3, K))
  perm_of <- function(f) {
    d <- sapply(seq_len(nrow(pr)), function(h) {
      idx <- c(pr[h, ], K + pr[h, ])
      rowSums(sweep(sweep(f[, idx, drop = FALSE], 2, ref), 2, sc, "/")^2) })
    pr[apply(matrix(d, nrow(f)), 1, which.min), , drop = FALSE]
  }
  for (sweep_i in 1:3) {
    P <- lapply(pd, function(p) perm_of(feat(p)))
    rel <- do.call(rbind, Map(function(p, P) {
      f <- feat(p); t(sapply(seq_len(nrow(f)), function(s) f[s, c(P[s, ], K + P[s, ])])) }, pd, P))
    ref <- colMeans(rel)
  }
  o <- order(ref[1:K])
  Map(function(fit, p, P) {
    nd <- nrow(p$lambda); out <- list()
    for (nm in names(p)) out[[nm]] <- t(sapply(seq_len(nd), function(s) p[[nm]][s, P[s, ][o]]))
    if (K == 1) for (nm in names(out)) out[[nm]] <- t(out[[nm]])
    out$P <- array(NA, c(nd, K, K))
    for (s in 1:nd) {
      Pf <- if (K > 2) full_P(fit$Pij[, , s], K) else matrix(c(0, 1, 1, 0), 2, 2)
      q <- P[s, ][o]; out$P[s, , ] <- Pf[q, q]
    }
    out
  }, fits, pd, P)
}

waic_ll <- function(ll, v = NULL) {
  lppd_i <- apply(ll, 1, function(x) lse(x) - log(length(x)))
  pw_i   <- apply(ll, 1, var)
  if (!is.null(v)) pw_i <- pmax(pw_i - rowMeans(v), 0)
  list(waic = -2 * sum(lppd_i - pw_i), elpd_i = lppd_i - pw_i,
       p_waic = sum(pw_i), lppd = sum(lppd_i))
}
waic_fit <- function(chains) {
  cols <- lapply(chains, function(f) colSums(is.na(f$marg_llik)) == 0)
  ll <- do.call(cbind, Map(function(f, j) f$marg_llik[, j, drop = FALSE], chains, cols))
  v  <- if (all(sapply(chains, function(f) !is.null(f$marg_llik_v))))
    do.call(cbind, Map(function(f, j) f$marg_llik_v[, j, drop = FALSE], chains, cols))
  waic_ll(ll, v)
}
waic_K1 <- function(data, n_draws = 4000, a = 1, b = 1) {
  N <- sapply(data, function(d) length(d$Y))
  lam <- rgamma(n_draws, a + sum(N), b + length(data) * TT)
  waic_ll(outer(N, log(lam)) - outer(rep(TT, length(N)), lam))
}
delta_elpd <- function(wA, wB) {
  d <- wA$elpd_i - wB$elpd_i
  c(delta = sum(d), se = sqrt(length(d)) * sd(d))
}

diag_par <- function(rl_chains, par) {
  K <- ncol(rl_chains[[1]][[par]])
  t(sapply(1:K, function(k) {
    m <- sapply(rl_chains, function(r) r[[par]][, k])
    if (requireNamespace("posterior", quietly = TRUE))
      c(rhat = posterior::rhat(m), ess = posterior::ess_bulk(m))
    else {
      mc <- coda::mcmc.list(lapply(seq_len(ncol(m)), function(j) coda::mcmc(m[, j])))
      c(rhat = if (ncol(m) > 1) coda::gelman.diag(mc, autoburnin = FALSE)$psrf[1, 1] else NA,
        ess = sum(coda::effectiveSize(mc)))
    }
  }))
}
summ <- function(x) c(mean = mean(x), q025 = unname(quantile(x, .025)), q975 = unname(quantile(x, .975)))
post_summary <- function(rl_chains) {
  pars <- intersect(c("lambda", "mean_soj", "cv_soj", "shape", "rate", "mu", "sigma2"),
                    names(rl_chains[[1]]))
  lapply(setNames(pars, pars), function(p) {
    x <- do.call(rbind, lapply(rl_chains, function(r) r[[p]]))
    t(apply(x, 2, summ))
  })
}

analyse_partial <- function() {
  fs <- list.files(OUT_DIR, pattern = "^(partial|fit)_.*\\.rds$", full.names = TRUE)
  do.call(rbind, lapply(fs, function(f) {
    x <- readRDS(f); if (!is.null(x$error)) return(NULL)
    p <- par_draws(x); nd <- nrow(p$lambda); h <- ceiling(nd / 2):nd
    top <- apply(p$lambda[h, , drop = FALSE], 1, which.max)
    data.frame(file = basename(f), iter = if (isTRUE(x$partial)) x$iter_done else x$nMCMC,
               path_acc = round(x$path_acc, 3),
               lambda_max = round(mean(p$lambda[h, ][cbind(seq_along(h), top)]), 2),
               soj_burst = round(mean(p$mean_soj[h, ][cbind(seq_along(h), top)]), 3))
  }))
}

run_application <- function(data) {
  TT <<- data[[1]]$TT
  cat(sprintf("Units: %d | events per unit: median %d, max %d | grid step %.3f months\n",
              length(data), as.integer(median(sapply(data, function(d) length(d$Y)))),
              max(sapply(data, function(d) length(d$Y))), TT / J))

  tasks <- expand.grid(model = MODELS, chain = seq_len(N_CHAINS), K = K_GRID,
                       stringsAsFactors = FALSE)
  if (nrow(EXCLUDE) > 0) tasks <- tasks[!paste(tasks$model, tasks$K) %in% paste(EXCLUDE$model, EXCLUDE$K), ]
  t_all <- proc.time()[3]
  fits <- parallel::mclapply(seq_len(nrow(tasks)), function(r)
            fit_one(tasks$model[r], tasks$K[r], tasks$chain[r], data),
            mc.cores = N_CORES, mc.preschedule = FALSE)
  cat(sprintf("All fits done in %.1f hours\n", (proc.time()[3] - t_all) / 3600))
  summarise_application(data, NULL, tasks)
}

summarise_application <- function(data, fits = NULL, tasks = NULL) {
  if (is.null(fits)) fits <- lapply(list.files(OUT_DIR, pattern = "^fit_.*\\.rds$", full.names = TRUE), readRDS)
  errs <- Filter(function(f) !is.null(f$error), fits)
  if (length(errs)) cat("ERRORS:", sapply(errs, function(f) sprintf("%s K%d ch%d: %s", f$model, f$K, f$chain, f$error)), sep = "\n")
  ok <- Filter(function(f) is.null(f$error), fits)
  key <- function(m, K) Filter(function(f) f$model == m && f$K == K, ok)

  w1 <- waic_K1(data)
  waic <- list(); waic_tab <- matrix(NA, length(K_GRID) + 1, length(MODELS),
                                     dimnames = list(c(1, K_GRID), MODELS))
  for (m in MODELS) {
    waic[[m]] <- list(`1` = w1); waic_tab["1", m] <- w1$waic
    for (K in K_GRID) { ch <- key(m, K); if (length(ch)) {
      waic[[m]][[as.character(K)]] <- waic_fit(ch); waic_tab[as.character(K), m] <- waic[[m]][[as.character(K)]]$waic } }
  }
  print(round(waic_tab, 1))

  delta_tab <- do.call(rbind, lapply(K_GRID, function(K) {
    wm <- waic$markov[[as.character(K)]]
    if (is.null(wm)) return(NULL)
    do.call(rbind, lapply(c("gamma", "lognormal"), function(m) {
      w <- waic[[m]][[as.character(K)]]
      if (is.null(w)) NULL else data.frame(K = K, model = m, t(delta_elpd(w, wm))) }))
  }))
  print(delta_tab)

  diagnostics <- list(); summaries <- list()
  for (m in MODELS) for (K in K_GRID) {
    ch <- key(m, K); if (!length(ch)) next
    rl <- relabel_chains(ch); id <- paste(m, K, sep = "_K")
    pars <- intersect(c("lambda", "mean_soj", "cv_soj"), names(rl[[1]]))
    diagnostics[[id]] <- list(
      rhat_ess = lapply(setNames(pars, pars), function(p) diag_par(rl, p)),
      path_acc = sapply(ch, `[[`, "path_acc"),
      hours    = sapply(ch, `[[`, "elapsed") / 3600)
    summaries[[id]] <- list(par = post_summary(rl),
                            P = Reduce(`+`, lapply(rl, function(r) apply(r$P, c(2, 3), mean))) / length(rl))
  }
  save(waic_tab, delta_tab, waic, diagnostics, summaries, tasks,
       file = file.path(OUT_DIR, "results_application.RData"))
  cat("Saved:", file.path(OUT_DIR, "results_application.RData"), "\n")
  invisible(list(waic_tab = waic_tab, delta_tab = delta_tab, diagnostics = diagnostics,
                 summaries = summaries))
}

if (!exists("SKIP_RUN")) {
  run_application(load_data(DATA_FILE))
  source("run_waic_post.R")
  rm(SKIP_RUN)
}
