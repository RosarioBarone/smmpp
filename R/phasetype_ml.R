PT_PHASES    <- 12
PT_SHAPE_MAX <- 12
PT_SHAPE_MIN <- 0.05
PT_RATE_MAX  <- 50

ph_gamma <- function(shape, mean, m = PT_PHASES) {
  c2 <- 1 / shape
  if (c2 >= 1) {
    p1 <- 0.5 * (1 + sqrt((c2 - 1) / (c2 + 1)))
    mu <- c(2 * p1, 2 * (1 - p1)) / mean
    return(list(tau = c(p1, 1 - p1), Tm = diag(-mu, 2)))
  }
  cv2 <- function(p) { EN <- 1 + (m - 1) * p; (EN + (m - 1) * p * (1 - p)) / EN^2 }
  p <- if (c2 <= 1 / m) 1 else uniroot(function(p) cv2(p) - c2, c(0, 1), tol = 1e-12)$root
  tau <- rev(dbinom(0:(m - 1), m - 1, p))
  rt <- (1 + (m - 1) * p) / mean
  Tm <- diag(-rt, m); Tm[cbind(1:(m - 1), 2:m)] <- rt
  list(tau = tau, Tm = Tm)
}
ph_cox2 <- function(mu1, mu2, p) {
  list(tau = c(1, 0), Tm = matrix(c(-mu1, 0, p * mu1, -mu2), 2, 2))
}
ph_moments <- function(ph) {
  Ui <- solve(-ph$Tm); one <- rep(1, length(ph$tau))
  m1 <- sum(ph$tau %*% Ui); m2 <- 2 * sum(ph$tau %*% Ui %*% Ui)
  c(mean = m1, cv = sqrt(max(m2 - m1^2, 0)) / m1)
}

expand_mmpp <- function(phs, Pt, lambda) {
  K <- length(phs); dims <- sapply(phs, function(p) length(p$tau))
  off <- c(0, cumsum(dims)); D <- sum(dims)
  G <- matrix(0, D, D); lam <- numeric(D); pi0 <- numeric(D)
  for (k in 1:K) {
    ik <- off[k] + seq_len(dims[k])
    G[ik, ik] <- phs[[k]]$Tm; lam[ik] <- lambda[k]
    pi0[ik] <- phs[[k]]$tau / K
    ex <- -rowSums(phs[[k]]$Tm)
    for (j in (1:K)[-k]) if (Pt[k, j] > 0)
      G[ik, off[j] + seq_len(dims[j])] <- outer(ex * Pt[k, j], phs[[j]]$tau)
  }
  list(G = G, lam = lam, pi0 = pi0)
}

mmpp_loglik <- function(data, ex) {
  B <- ex$G - diag(ex$lam); ce <- unif_cache(B); TT <- data[[1]]$TT
  ll <- 0
  for (d in data) {
    v <- ex$pi0; tp <- 0
    for (y in c(d$Y, TT)) {
      v <- as.vector(v %*% expm_unif(ce, y - tp))
      if (y < TT) v <- v * ex$lam
      s <- sum(v); if (!(s > 0)) return(-Inf)
      ll <- ll + log(s); v <- v / s; tp <- y
    }
  }
  ll
}

plogis_r <- function(x, lo, hi) lo + (hi - lo) * plogis(x)
qlogis_r <- function(v, lo, hi) qlogis((v - lo) / (hi - lo))
pt_npar <- function(type, K) K + (if (type == "cox2") 3 * K else 2 * K) + (if (K > 2) K * (K - 2) else 0)

pt_unpack <- function(th, type, K) {
  lambda <- exp(th[1:K]); i <- K
  if (type == "cox2") {
    mu1 <- exp(th[i + 1:K]); mu2 <- exp(th[i + K + 1:K]); p <- plogis(th[i + 2 * K + 1:K]); i <- i + 3 * K
    phs <- lapply(1:K, function(k) ph_cox2(mu1[k], mu2[k], p[k]))
    par <- list(mu1 = mu1, mu2 = mu2, p = p)
  } else {
    shape <- plogis_r(th[i + 1:K], PT_SHAPE_MIN, PT_SHAPE_MAX); mean <- exp(th[i + K + 1:K]); i <- i + 2 * K
    phs <- lapply(1:K, function(k) ph_gamma(shape[k], mean[k]))
    par <- list(shape = shape, mean = mean)
  }
  Pt <- if (K == 2) matrix(c(0, 1, 1, 0), 2, 2) else {
    Pt <- matrix(0, K, K)
    for (k in 1:K) { e <- c(0, th[i + (k - 1) * (K - 2) + seq_len(K - 2)]); Pt[k, -k] <- exp(e) / sum(exp(e)) }
    Pt }
  list(lambda = lambda, phs = phs, Pt = Pt, par = par)
}

pt_derived <- function(th, type, K) {
  u <- pt_unpack(th, type, K)
  mo <- sapply(u$phs, ph_moments)
  out <- c(setNames(u$lambda, paste0("lambda", 1:K)),
           setNames(mo["mean", ], paste0("mean_soj", 1:K)),
           setNames(mo["cv", ], paste0("cv_soj", 1:K)))
  if (type == "ptgamma") out <- c(out, setNames(u$par$shape, paste0("shape", 1:K)))
  out
}

pt_negll <- function(th, data, type, K) {
  u <- pt_unpack(th, type, K)
  rates <- unlist(lapply(u$phs, function(p) -diag(p$Tm)))
  if (any(!is.finite(c(u$lambda, rates))) || any(u$lambda > PT_RATE_MAX) || any(rates > PT_RATE_MAX) || any(rates < 1e-6)) return(1e10)
  ll <- tryCatch(mmpp_loglik(data, expand_mmpp(u$phs, u$Pt, u$lambda)), error = function(e) -Inf)
  if (!is.finite(ll)) 1e10 else -ll
}

pt_start <- function(init, type, K, jitter = 0) {
  lam <- init$lambda; msoj <- init$shape / init$rate
  j <- function(v) v * exp(rnorm(length(v), 0, jitter))
  lam <- j(lam); msoj <- j(msoj); cv <- j(rep(1, K))
  th <- log(lam)
  if (type == "cox2") {
    th <- c(th, log(2 / msoj), log(2 / msoj), qlogis(rep(0.5, K)) + rnorm(K, 0, jitter))
  } else {
    sh <- pmin(pmax(1 / cv^2, 0.2), PT_SHAPE_MAX - 1)
    th <- c(th, qlogis_r(sh, PT_SHAPE_MIN, PT_SHAPE_MAX), log(msoj))
  }
  if (K > 2) th <- c(th, rnorm(K * (K - 2), 0, jitter))
  th
}

fit_phasetype <- function(data, K, type, init, n_start = 3, n_sim = 2000, seed = 1) {
  set.seed(seed); t0 <- proc.time()[3]
  best <- NULL
  for (s in seq_len(n_start)) {
    th0 <- pt_start(init, type, K, jitter = if (s == 1) 0 else 0.3)
    o <- tryCatch(optim(th0, pt_negll, data = data, type = type, K = K, method = "BFGS",
                        control = list(maxit = 500, reltol = 1e-10)),
                  error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(list(error = "optim failed", runtime = proc.time()[3] - t0))
  H <- tryCatch(optimHess(best$par, pt_negll, data = data, type = type, K = K), error = function(e) NULL)
  V <- if (!is.null(H)) tryCatch(solve(H), error = function(e) NULL) else NULL
  ok_V <- !is.null(V) && all(is.finite(V)) && all(diag(V) > 0)
  est <- pt_derived(best$par, type, K)
  ci <- matrix(NA, length(est), 2, dimnames = list(names(est), c("q025", "q975")))
  if (ok_V) {
    Vs <- (V + t(V)) / 2; ev <- eigen(Vs, symmetric = TRUE)
    Rt <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values))
    sims <- t(replicate(n_sim, pt_derived(best$par + as.vector(Rt %*% rnorm(length(best$par))), type, K)))
    ci[] <- t(apply(sims, 2, quantile, c(.025, .975), na.rm = TRUE))
  }
  list(type = type, K = K, est = est, ci = ci, loglik = -best$value, convergence = best$convergence,
       hessian_ok = ok_V, theta = best$par, runtime = as.numeric(proc.time()[3] - t0))
}
