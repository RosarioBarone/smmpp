P3 <- matrix(c(0, .5, .5,
               .5, 0, .5,
               .6, .4, 0), 3, 3, byrow = TRUE)

SCENARIOS <- list(
  S1_base       = list(K = 2, N = 50, TT = 24, family = "gamma", lambda = c(0.3, 2),
                       mean = c(8, 4), shape = c(4, 4)),
  S2_decreasing = list(K = 2, N = 50, TT = 24, family = "gamma", lambda = c(0.3, 2),
                       mean = c(8, 4), shape = c(0.5, 0.5)),
  S3_markov     = list(K = 2, N = 50, TT = 24, family = "gamma", lambda = c(0.3, 2),
                       mean = c(8, 4), shape = c(1, 1)),
  S4_weibull    = list(K = 2, N = 50, TT = 24, family = "weibull", lambda = c(0.3, 2),
                       mean = c(8, 4), shape = c(2.5, 2.5)),
  S5_lognormal  = list(K = 2, N = 50, TT = 24, family = "lognormal", lambda = c(0.3, 2),
                       mean = c(8, 4), cv = c(0.8, 0.8)),
  S6_weak       = list(K = 2, N = 50, TT = 24, family = "gamma", lambda = c(0.7, 1.4),
                       mean = c(8, 4), shape = c(4, 4)),
  S7_censored   = list(K = 2, N = 50, TT = 24, family = "gamma", lambda = c(0.3, 2),
                       mean = c(24, 4), shape = c(4, 4)),
  S8_frequent   = list(K = 2, N = 50, TT = 24, family = "gamma", lambda = c(0.5, 3),
                       mean = c(4, 2), shape = c(4, 4)),
  S9_smallN     = list(K = 2, N = 20, TT = 24, family = "gamma", lambda = c(0.3, 2),
                       mean = c(8, 4), shape = c(4, 4)),
  S10_K3        = list(K = 3, N = 50, TT = 24, family = "gamma", lambda = c(0.2, 1, 4),
                       mean = c(8, 5, 3), shape = c(2, 4, 3), P = P3),
  S11_markovK3  = list(K = 3, N = 50, TT = 24, family = "gamma", lambda = c(0.2, 1, 4),
                       mean = c(8, 5, 3), shape = c(1, 1, 1), P = P3)
)

true_values <- function(s) {
  K <- s$K
  cv <- switch(s$family,
    gamma     = 1 / sqrt(s$shape),
    lognormal = s$cv,
    weibull   = sqrt(gamma(1 + 2 / s$shape) / gamma(1 + 1 / s$shape)^2 - 1))
  med <- switch(s$family,
    gamma     = qgamma(0.5, s$shape, s$shape / s$mean),
    lognormal = { s2 <- log(1 + s$cv^2); exp(log(s$mean) - s2 / 2) },
    weibull   = { sc <- s$mean / gamma(1 + 1 / s$shape); sc * log(2)^(1 / s$shape) })
  list(lambda = s$lambda, mean_soj = s$mean, cv_soj = cv, median_soj = med,
       shape = if (s$family == "gamma") s$shape else rep(NA, K))
}

sojourn_sampler <- function(s) {
  switch(s$family,
    gamma     = function(k) rgamma(1, s$shape[k], s$shape[k] / s$mean[k]),
    lognormal = { s2 <- log(1 + s$cv^2); mu <- log(s$mean) - s2 / 2
                  function(k) rlnorm(1, mu[k], sqrt(s2[k])) },
    weibull   = { sc <- s$mean / gamma(1 + 1 / s$shape)
                  function(k) rweibull(1, s$shape[k], sc[k]) })
}

simulate_data <- function(s, seed) {
  set.seed(seed)
  K <- s$K; TT <- s$TT
  P <- if (is.null(s$P)) matrix(c(0, 1, 1, 0), 2, 2) else s$P
  rs <- sojourn_sampler(s)
  lapply(seq_len(s$N), function(i) {
    k <- sample.int(K, 1); t <- 0; st <- integer(0); so <- numeric(0)
    repeat {
      d <- rs(k)
      if (t + d >= TT) { st <- c(st, k); so <- c(so, TT - t); break }
      st <- c(st, k); so <- c(so, d); t <- t + d
      k <- sample.int(K, 1, prob = P[k, ])
    }
    ent <- c(0, cumsum(so)); y <- numeric(0)
    for (b in seq_along(st)) {
      m <- rpois(1, s$lambda[st[b]] * so[b])
      y <- c(y, runif(m, ent[b], ent[b + 1]))
    }
    list(Y = sort(y), TT = TT, x = 1,
         Z = cbind(state = 1, sojourn = TT, cens = 1),
         Ztrue = cbind(state = st, sojourn = so, cens = c(rep(0, length(st) - 1), 1)))
  })
}

data_seed <- function(sc, r) 1e6 + 1e4 * match(sc, names(SCENARIOS)) + r
