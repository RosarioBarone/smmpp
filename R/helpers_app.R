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
