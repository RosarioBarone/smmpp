fs_path <- function(Y, TT, lambda, Q, pi0) {
  S <- length(lambda); B <- Q - diag(lambda, S)
  ceB <- unif_cache(B)
  g <- local_grid(0, TT, TT)
  info <- interval_info(Y, g, ceB, lambda)[[1]]
  lw <- outer(log(pi0), rep(1, S)) + info$logL
  i <- sample_log(as.vector(lw)) - 1L
  k <- i %% S + 1L; r <- i %/% S + 1L
  si <- sample_interval(info, k, r, 0, ceB, lambda)
  make_path(c(k, si$states), c(0, si$times), TT)
}

run_fs_gibbs <- function(data, S, nMCMC = 5000, burn.in = 0.2,
                         a_lambda = 1, b_lambda = 1, a_rate = 1, b_rate = 1,
                         init = NULL, seed = NULL, verbose = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  suppressMessages(library(gtools))
  t0 <- proc.time()[3]
  n <- length(data); TT <- data[[1]]$TT; burnin <- floor(burn.in * nMCMC)
  lambda <- matrix(0, nMCMC, S); rate <- matrix(0, nMCMC, S)
  Pij <- array(NA, c(S, S - 1, nMCMC))
  lambda[1, ] <- init$lambda; rate[1, ] <- init$rate
  Pij[, , 1] <- if (!is.null(init$Pij)) init$Pij else 1 / (S - 1)
  pi0 <- rep(1 / S, S)
  for (iter in 2:nMCMC) {
    if (verbose && iter %% 100 == 0) message("[FS] iter ", iter, "/", nMCMC)
    Pt <- embedded_matrix(Pij[, , iter - 1], S)
    Q <- make_generator(rate[iter - 1, ], Pt)
    for (i in 1:n) data[[i]]$Z <- fs_path(data[[i]]$Y, TT, lambda[iter - 1, ], Q, pi0)
    Ntr <- matrix(0, S, S)
    for (d in data) {
      s <- d$Z[, 1]
      if (length(s) > 1) for (h in 1:(length(s) - 1)) Ntr[s[h], s[h + 1]] <- Ntr[s[h], s[h + 1]] + 1
    }
    ce <- counts_exposure(data, S)
    rate[iter, ]   <- rgamma(S, a_rate + rowSums(Ntr), b_rate + ce$T)
    lambda[iter, ] <- rgamma(S, a_lambda + ce$M, b_lambda + ce$T)
    for (k in 1:S) Pij[k, , iter] <- if (S > 2) rdirichlet(1, 1 + Ntr[k, -k]) else 1
  }
  keep <- (burnin + 1):nMCMC
  list(model = "markov_fs", markov = TRUE,
       lambda = lambda[keep, , drop = FALSE], shape = matrix(1, length(keep), S),
       rate = rate[keep, , drop = FALSE],
       Pij = if (S > 2) Pij[, , keep, drop = FALSE] else NULL,
       path_acc = 1, runtime = as.numeric(proc.time()[3] - t0), waic_time = 0,
       nMCMC = nMCMC, burnin = burnin, S = S, n = n)
}
