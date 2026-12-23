V_HEAVY <- 0.05; V_TOL <- 0.02; ESS_MIN <- 20
M0 <- 200; M_MAX <- 3200; J_FINE <- 288; DRAWS_HEAVY <- 10

exact_mmpp <- function(Y, TT, Q, lambda) {
  S <- length(lambda); B <- Q - diag(lambda, S)
  v <- rep(1 / S, S); ll <- 0; tp <- 0
  for (y in c(Y, TT)) {
    v <- as.vector(v %*% expm_generator(B, y - tp))
    if (y < TT) v <- v * lambda
    s <- sum(v); ll <- ll + log(s); v <- v / s; tp <- y
  }
  ll
}

log_marglik_is_adapt <- function(Y, TT, steps, lambda, Pt, a, logf, logS, pi0) {
  prop <- make_proposal(0, 1L, log(pi0), Y, TT, steps, lambda, Pt, a, logS)
  lw <- c()
  repeat {
    lw <- c(lw, replicate(M0, {
      Zm <- prop$draw()$suffix
      log_pp_lik(Zm, Y, lambda) + log(pi0[Zm[1, 1]]) +
        log_sm_density(Zm, logf, logS, Pt) - prop$log_q(Zm) }))
    M <- length(lw); w <- exp(lw - max(lw)); h <- seq(1, M, by = 2)
    v <- (lse(lw[h]) - lse(lw[-h]))^2 / 4; ess <- sum(w)^2 / sum(w^2)
    if ((v < V_TOL && ess >= ESS_MIN) || M >= M_MAX) break
  }
  c(logml = lse(lw) - log(M), v = v, ess = ess, M = M)
}

unit_ll <- function(f, s, d, TT, steps) {
  K <- ncol(f$lambda); S <- K
  Pij <- if (K > 2) matrix(f$Pij[, , s], K, K - 1) else matrix(1, K, 1)
  Pt <- embedded_matrix(Pij, S); lam <- f$lambda[s, ]
  if (is.null(f$sigma2) && isTRUE(f$markov))
    return(c(logml = exact_mmpp(d$Y, TT, make_generator(f$rate[s, ], Pt), lam), v = 0, ess = NA, M = 0))
  if (!is.null(f$sigma2)) {
    gm <- matrix(f$gamma[s, , 1], K, 1); mu <- .mu_vec(d$x, gm); sd <- sqrt(f$sigma2[s, ])
    log_marglik_is_adapt(d$Y, TT, steps, lam, Pt, bridge_rate_LN(gm, f$sigma2[s, ], d$x),
      logf = function(x, k) dlnorm(x, mu[k], sd[k], log = TRUE),
      logS = function(x, k) plnorm(x, mu[k], sd[k], lower.tail = FALSE, log.p = TRUE), pi0 = rep(1 / S, S))
  } else {
    sh <- f$shape[s, ]; ra <- f$rate[s, ]
    log_marglik_is_adapt(d$Y, TT, steps, lam, Pt, ra / sh,
      logf = function(x, k) dgamma(x, sh[k], ra[k], log = TRUE),
      logS = function(x, k) pgamma(x, sh[k], ra[k], lower.tail = FALSE, log.p = TRUE), pi0 = rep(1 / S, S))
  }
}

waic_terms <- function(ll, v = NULL) {
  lppd <- apply(ll, 1, function(x) lse(x) - log(length(x)))
  p <- apply(ll, 1, var); if (!is.null(v)) p <- pmax(p - rowMeans(v), 0)
  cbind(lppd = lppd, p = p)
}

chain_heavy <- function(f, units, data, cache, ncores) {
  TT <- data[[1]]$TT; steps <- TT / J_FINE
  j <- which(colSums(is.na(f$marg_llik)) == 0)
  markov <- isTRUE(f$markov) && is.null(f$sigma2)
  if (!markov) j <- j[unique(round(seq(1, length(j), length.out = DRAWS_HEAVY)))]
  res <- if (!is.null(cache) && file.exists(cache)) readRDS(cache) else list(draws = j, units = list())
  todo <- setdiff(units, as.integer(names(res$units)))
  if (length(todo)) {
    jobs <- expand.grid(s = j, u = todo)
    out <- do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), function(q)
      unit_ll(f, jobs$s[q], data[[jobs$u[q]]], TT, steps), mc.cores = ncores, mc.preschedule = TRUE))
    for (u in todo) res$units[[as.character(u)]] <- out[jobs$u == u, , drop = FALSE]
    if (!is.null(cache)) saveRDS(res, cache)
  }
  res
}

waic_post <- function(chains, data, caches = NULL, ncores = 1) {
  data <- lapply(data, function(u) { if (is.null(u$x)) u$x <- 1; u })
  n <- length(data)
  cols <- lapply(chains, function(f) which(colSums(is.na(f$marg_llik)) == 0))
  markov <- isTRUE(chains[[1]]$markov) && is.null(chains[[1]]$sigma2)
  if (markov) heavy <- seq_len(n) else {
    medv <- sapply(seq_along(chains), function(c) apply(chains[[c]]$marg_llik_v[, cols[[c]], drop = FALSE], 1, median))
    heavy <- which(apply(matrix(medv, n), 1, max) > V_HEAVY)
  }
  ll <- do.call(cbind, Map(function(f, j) f$marg_llik[, j, drop = FALSE], chains, cols))
  v  <- do.call(cbind, Map(function(f, j) f$marg_llik_v[, j, drop = FALSE], chains, cols))
  tm <- waic_terms(ll, v); src <- rep("in-run", n); det <- NULL
  if (length(heavy)) {
    hr <- lapply(seq_along(chains), function(c) chain_heavy(chains[[c]], heavy, data, caches[c], ncores))
    get <- function(col) t(sapply(heavy, function(u) unlist(lapply(hr, function(r) r$units[[as.character(u)]][, col]))))
    llh <- matrix(get("logml"), length(heavy)); vh <- matrix(get("v"), length(heavy))
    tm[heavy, ] <- waic_terms(llh, vh); src[heavy] <- if (markov) "exact" else "adaptive IS"
    det <- list(ll = llh, v = vh, M = matrix(get("M"), length(heavy)), ess = matrix(get("ess"), length(heavy)))
  }
  elpd_i <- tm[, "lppd"] - tm[, "p"]
  list(waic = -2 * sum(elpd_i), elpd_i = elpd_i, p_waic = sum(tm[, "p"]), lppd = sum(tm[, "lppd"]),
       heavy = heavy, src = src, detail = det)
}

waic_post_all <- function(data, fit_dir, cache_dir, chains_keep = NULL, ncores = 2) {
  dir.create(cache_dir, showWarnings = FALSE)
  fs <- list.files(fit_dir, pattern = "^fit_.*\\.rds$")
  key <- unique(sub("^fit_(.*)_chain[0-9]+\\.rds$", "\\1", fs))
  setNames(lapply(key, function(k) {
    cf <- sort(fs[startsWith(fs, paste0("fit_", k, "_chain"))])
    ci <- as.integer(sub(".*_chain([0-9]+)\\.rds$", "\\1", cf))
    if (!is.null(chains_keep[[k]])) { cf <- cf[ci %in% chains_keep[[k]]]; ci <- ci[ci %in% chains_keep[[k]]] }
    ch <- lapply(file.path(fit_dir, cf), readRDS)
    waic_post(ch, data, file.path(cache_dir, sprintf("heavy_%s_chain%d.rds", k, ci)), ncores)
  }), key)
}
