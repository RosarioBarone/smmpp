run_gamma_sim_fit <- function(data, S, J,
                              nMCMC = 5000, burn.in = 0.4,
                              markov = FALSE,
                              eval_L = 100,
                              path_thin = 5,
                              path_timeout = Inf,
                              p_full = 1,
                              waic_M = 50, waic_thin = 10,
                              a_lambda = 1, b_lambda = 1,
                              a_shape = 1, b_shape = 1,
                              a_rate  = 1, b_rate  = 1,
                              absorbing.state = 0, KnownEnd = TRUE,
                              verbose = TRUE, seed = NULL,
                              init = NULL,
                              checkpoint = NULL, checkpoint_every = 500,
                              checkpoint_meta = list(),
                              path_reps = NULL, return_paths = FALSE,
                              waic_J = NULL, theta_reps = 1) {

  if (!is.null(seed)) set.seed(seed)
  suppressMessages({
    library(mvtnorm); library(gtools); library(MASS)
  })
  use_timeout <- is.finite(path_timeout) &&
    requireNamespace("R.utils", quietly = TRUE)

  t0 <- proc.time()[3]

  n     <- length(data)
  TT    <- data[[1]]$TT
  steps <- TT / J
  steps_waic <- TT / (if (is.null(waic_J)) 8 * J else waic_J)
  burnin <- floor(burn.in * nMCMC)

  lambda <- array(0, c(nMCMC, S))
  shape  <- array(0, c(nMCMC, S))
  rate   <- array(0, c(nMCMC, S))
  Pij    <- array(NA, dim = c(S, S - 1, nMCMC))
  N.tot  <- array(0, c(n, S, S))
  marg_llik <- matrix(NA_real_, n, nMCMC)
  marg_llik_v <- matrix(NA_real_, n, nMCMC)
  cond_llik <- matrix(0, n, nMCMC)

  l.max <- mean(sapply(1:n, function(i) length(data[[i]]$Y[-1])))
  lambda[1, ] <- seq(0.1, max(l.max, 0.5), length.out = S)
  shape[1, ]  <- if (markov) 1 else 2
  rate[1, ]   <- 2
  Pij[, , 1]  <- 1 / (S - 1)
  if (!is.null(init)) {
    lambda[1, ] <- init$lambda
    shape[1, ]  <- if (markov) 1 else init$shape
    rate[1, ]   <- init$rate
    if (!is.null(init$Pij)) Pij[, , 1] <- init$Pij
  }

  eval_steps <- TT / eval_L
  eval_times <- seq(eval_steps, TT, by = eval_steps)
  Lp         <- length(eval_times)

  path_iters <- seq(burnin + 1, nMCMC, by = path_thin)
  n_path     <- length(path_iters)
  path_count <- array(0L, c(n, Lp, S))
  Lambda_agg <- matrix(0, n_path, Lp)
  pcursor    <- 0L

  adapt_end <- max(burnin, 200)
  Sig_fix <- vector("list", S)
  path_acc_sum <- 0; path_acc_cnt <- 0
  acc_win <- matrix(0, 2, 2); waic_time <- 0
  reps <- if (is.null(path_reps)) rep(1L, n) else as.integer(path_reps)
  path_err <- 0L; path_err_msg <- character(0)

  make_out <- function(upto, partial) {
    keep <- if (partial) 1:upto else (burnin + 1):nMCMC
    out <- c(list(
      model       = "gamma",
      markov      = markov,
      lambda      = lambda[keep, , drop = FALSE],
      shape       = shape[keep, , drop = FALSE],
      rate        = rate[keep, , drop = FALSE],
      Pij         = if (S > 2) Pij[, , keep, drop = FALSE] else NULL,
      marg_llik   = marg_llik[, keep, drop = FALSE],
      marg_llik_v = marg_llik_v[, keep, drop = FALSE],
      path_acc    = if (path_acc_cnt > 0) path_acc_sum / path_acc_cnt else NA_real_,
      path_acc_full = acc_win[1, 1] / max(acc_win[1, 2], 1), path_acc_win = acc_win[2, 1] / max(acc_win[2, 2], 1),
      n_full = acc_win[1, 2], n_win = acc_win[2, 2], waic_time = waic_time,
      path_err    = path_err, path_err_msg = path_err_msg,
      runtime     = as.numeric(proc.time()[3] - t0),
      nMCMC       = nMCMC, burnin = burnin, S = S, n = n,
      partial     = partial, iter_done = upto),
      if (partial) list() else list(cond_llik = cond_llik[, keep, drop = FALSE]))
    if (partial) out[names(checkpoint_meta)] <- checkpoint_meta
    if (return_paths) out$Z_last <- lapply(data, function(d) d$Z)
    out
  }

  iter <- 2
  for (iter in 2:nMCMC) {
    if (verbose && iter %% 100 == 0) message("[G", if (markov) "-M" else "", "] iter ", iter, "/", nMCMC)

    for (i in 1:n) {
      oldZ <- data[[i]]$Z
      for (rep_i in seq_len(reps[i])) {
      call_path <- function()
        SemiMarkovPathSampler(iter,
                              Pij = as.matrix(Pij[, , iter - 1], S, S - 1),
                              lambda = lambda[iter - 1, ], shape = shape[iter - 1, ],
                              rate = rate[iter - 1, ], T.star = TT, data[[i]],
                              absorbing.state, KnownEnd = TRUE, steps, p_full = p_full)
      if (use_timeout) {
        result <- tryCatch(
          R.utils::withTimeout(call_path(), timeout = path_timeout,
                               onTimeout = "silent"),
          error = function(e) NULL)
      } else {
        result <- tryCatch(call_path(), error = function(e) {
          path_err <<- path_err + 1L
          if (length(path_err_msg) < 5) path_err_msg <<- c(path_err_msg, sprintf("iter %d unit %d: %s", iter, i, conditionMessage(e)))
          NULL })
      }
      ran <- is.list(result)
      if (ran) data[[i]] <- result

      states.seq <- data[[i]]$Z[, 1]
      N <- array(0, dim = c(S, S, length(states.seq)))
      for (h in 1:length(states.seq)) {
        p <- states.seq[h]; jj <- states.seq[h + 1]
        N[p, jj, h] <- 1
      }
      transitions <- apply(N, c(1, 2), sum)
      N.tot[i, , ] <- transitions

      if (ran) {
        path_acc_sum <- path_acc_sum + isTRUE(result$accepted)
        wi <- if (isTRUE(result$window == 1)) 1 else 2
        acc_win[wi, ] <- acc_win[wi, ] + c(isTRUE(result$accepted), 1)
        path_acc_cnt <- path_acc_cnt + 1
      }
      }
    }

    Zall <- do.call(rbind, lapply(data, `[[`, "Z"))
    for (j in 1:S) {
      if (j == absorbing.state) { shape[iter, j] <- -Inf; rate[iter, j] <- -Inf; Pij[j, , iter] <- 0; next }

      z <- Zall[which(Zall[, 1] == j), 2:3]
      if (is.null(dim(z))) z <- matrix(z, ncol = 2)
      d_comp <- z[z[, 2] == 0, 1]
      d_cens <- z[z[, 2] == 1, 1]

      for (rep_t in seq_len(theta_reps)) {
      if (!markov) {
        last.shape <- if (rep_t == 1) shape[iter - 1, j] else shape[iter, j]
        last.rate  <- if (rep_t == 1) rate[iter - 1, j] else rate[iter, j]
        last.par   <- c(last.shape, last.rate)
        const <- (2.38^2) / 2
        if (iter < 200) {
          Sigma <- diag(0.01, 2)
        } else if (iter <= adapt_end || is.null(Sig_fix[[j]])) {
          Sigma <- cov(cbind(log(shape[(iter - 200):(iter - 1), j]),
                             log(rate [(iter - 200):(iter - 1), j])))
        } else {
          Sigma <- Sig_fix[[j]]
        }
        if (any(is.nan(Sigma))) Sigma <- diag(0.01, 2)
        if (iter == adapt_end) Sig_fix[[j]] <- Sigma
        prop <- exp(rmvnorm(1, mean = log(last.par), sigma = const * Sigma))
        prop.shape <- prop[1]; prop.rate <- prop[2]

        llik.num <- sum(dgamma(d_comp, shape = prop.shape, rate = prop.rate, log = TRUE))
        llik.den <- sum(dgamma(d_comp, shape = last.shape, rate = last.rate, log = TRUE))
        if (length(d_cens) > 0) {
          llik.num <- llik.num + sum(log(1 - pgamma(d_cens, shape = prop.shape, rate = prop.rate)))
          llik.den <- llik.den + sum(log(1 - pgamma(d_cens, shape = last.shape, rate = last.rate)))
        }
        lprior.num <- dgamma(prop.rate, a_rate, b_rate, log = TRUE) +
          dgamma(prop.shape, a_shape, b_shape, log = TRUE)
        lprior.den <- dgamma(last.rate, a_rate, b_rate, log = TRUE) +
          dgamma(last.shape, a_shape, b_shape, log = TRUE)
        acceptance <- exp(llik.num + lprior.num + log(prop.shape) + log(prop.rate) -
                            llik.den - lprior.den - log(last.shape) - log(last.rate))
        if (is.na(acceptance)) acceptance <- 0
        if (acceptance > runif(1)) { shape[iter, j] <- prop.shape; rate[iter, j] <- prop.rate }
        else                       { shape[iter, j] <- last.shape; rate[iter, j] <- last.rate }

      } else {
        shape[iter, j] <- 1
        last.rate <- if (rep_t == 1) rate[iter - 1, j] else rate[iter, j]
        if (iter < 200) v <- 0.01 else if (iter <= adapt_end || is.null(Sig_fix[[j]]))
          v <- var(log(rate[(iter - 200):(iter - 1), j])) else v <- Sig_fix[[j]]
        if (is.na(v) || is.nan(v) || v <= 0) v <- 0.01
        if (iter == adapt_end) Sig_fix[[j]] <- v
        prop.rate <- exp(rnorm(1, mean = log(last.rate), sd = sqrt((2.38^2) * v)))
        llik.num <- sum(dexp(d_comp, rate = prop.rate, log = TRUE)) - prop.rate * sum(d_cens)
        llik.den <- sum(dexp(d_comp, rate = last.rate, log = TRUE)) - last.rate * sum(d_cens)
        lprior.num <- dgamma(prop.rate, a_rate, b_rate, log = TRUE)
        lprior.den <- dgamma(last.rate, a_rate, b_rate, log = TRUE)
        acceptance <- exp(llik.num + lprior.num + log(prop.rate) -
                            llik.den - lprior.den - log(last.rate))
        if (is.na(acceptance)) acceptance <- 0
        rate[iter, j] <- if (acceptance > runif(1)) prop.rate else last.rate
      }
      }

      if (S > 2) Pij[j, , iter] <- rdirichlet(1, alpha = a_p_eff() + c(colSums(N.tot[, j, -j, drop = FALSE])))
      else       Pij[j, , iter] <- 1
    }

    ce <- counts_exposure(data, S)
    lambda[iter, ] <- rgamma(S, shape = a_lambda + ce$M, rate = b_lambda + ce$T)

    marg_llik[, iter] <- NA_real_
    if (iter > burnin && (iter - burnin) %% waic_thin == 0) { tw <- proc.time()[3]
      mlv <- sapply(1:n, function(jj) unlist(
        marg_loglik_G(data[[jj]], matrix(Pij[, , iter], S, S - 1), lambda[iter, ],
                      shape[iter, ], rate[iter, ], TT, steps_waic, waic_M)[c("logml", "v")]))
      marg_llik[, iter] <- mlv[1, ]; marg_llik_v[, iter] <- mlv[2, ]
      waic_time <- waic_time + as.numeric(proc.time()[3] - tw)
    }
    cond_llik[, iter] <- sapply(1:n, function(jj) ind_cond_lik(data[[jj]], lambda[iter, ]))
    if (!is.null(checkpoint) && iter %% checkpoint_every == 0 && iter < nMCMC)
      saveRDS(make_out(iter, partial = TRUE), checkpoint)

  }

  make_out(nMCMC, partial = FALSE)
}

a_p_eff <- function() 1
