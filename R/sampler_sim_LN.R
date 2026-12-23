run_lognorm_sim_fit <- function(data, S, J,
                                nMCMC = 5000, burn.in = 0.4,
                                covariates = TRUE,
                                eval_L = 100,
                                path_thin = 5,
                                path_timeout = Inf,
                                p_full = 1,
                                waic_M = 50, waic_thin = 10,
                                a_lambda = 1, b_lambda = 1,
                                a_p = 1,
                                m0 = NULL, V0 = NULL,
                                a_sigma = 2, b_sigma = 1,
                                absorbing.state = 0, KnownEnd = TRUE,
                                verbose = TRUE, seed = NULL,
                                init = NULL,
                                checkpoint = NULL, checkpoint_every = 500,
                                checkpoint_meta = list(),
                                path_reps = NULL, return_paths = FALSE,
                              waic_J = NULL) {

  if (!is.null(seed)) set.seed(seed)
  use_timeout <- is.finite(path_timeout) &&
    requireNamespace("R.utils", quietly = TRUE)

  t0 <- proc.time()[3]

  n  <- length(data)
  TT <- data[[1]]$TT
  steps  <- TT / J
  steps_waic <- TT / (if (is.null(waic_J)) 8 * J else waic_J)
  burnin <- floor(burn.in * nMCMC)

  if (!covariates) {
    for (i in seq_len(n)) data[[i]]$x <- 1
    if (!is.null(m0) && length(m0[[1]]) != 1L) m0 <- NULL
    if (!is.null(V0) && NROW(V0[[1]])   != 1L) V0 <- NULL
  }
  p <- length(data[[1]]$x)

  if (is.null(m0)) m0 <- lapply(1:S, function(k) rep(0, p))
  if (is.null(V0)) V0 <- lapply(1:S, function(k) diag(100, p))

  lambda_chain <- matrix(NA, nMCMC, S)
  sigma2_chain <- matrix(NA, nMCMC, S)
  gamma_chain  <- array(NA, dim = c(nMCMC, S, p))
  Pij_chain    <- array(NA, dim = c(S, S - 1, nMCMC))
  marg_llik    <- matrix(NA_real_, n, nMCMC)
  marg_llik_v  <- matrix(NA_real_, n, nMCMC)
  cond_llik    <- matrix(0, n, nMCMC)

  lambda <- rep(1, S)
  sigma2 <- rep(1, S)
  gamma  <- matrix(0, S, p)
  Pij    <- matrix(1 / (S - 1), S, S - 1)
  if (!is.null(init)) {
    lambda <- init$lambda; sigma2 <- init$sigma2
    gamma  <- matrix(init$gamma, S, p)
    if (!is.null(init$Pij)) Pij <- init$Pij
  }

  eval_steps <- TT / eval_L
  eval_times <- seq(eval_steps, TT, by = eval_steps)
  Lp         <- length(eval_times)

  path_iters <- seq(burnin + 1, nMCMC, by = path_thin)
  n_path     <- length(path_iters)
  path_count <- array(0L, c(n, Lp, S))
  Lambda_agg <- matrix(0, n_path, Lp)
  pcursor    <- 0L

  path_acc_sum <- 0; path_acc_cnt <- 0
  acc_win <- matrix(0, 2, 2); waic_time <- 0

  reps <- if (is.null(path_reps)) rep(1L, n) else as.integer(path_reps)
  path_err <- 0L; path_err_msg <- character(0)
  make_out <- function(upto, partial) {
    keep <- if (partial) 1:upto else (burnin + 1):nMCMC
    out <- c(list(
      model      = "lognorm",
      markov     = FALSE,
      lambda     = lambda_chain[keep, , drop = FALSE],
      sigma2     = sigma2_chain[keep, , drop = FALSE],
      gamma      = gamma_chain[keep, , , drop = FALSE],
      Pij        = if (S > 2) Pij_chain[, , keep, drop = FALSE] else NULL,
      marg_llik  = marg_llik[, keep, drop = FALSE],
      marg_llik_v = marg_llik_v[, keep, drop = FALSE],
      path_acc   = if (path_acc_cnt > 0) path_acc_sum / path_acc_cnt else NA_real_,
      path_acc_full = acc_win[1, 1] / max(acc_win[1, 2], 1), path_acc_win = acc_win[2, 1] / max(acc_win[2, 2], 1),
      n_full = acc_win[1, 2], n_win = acc_win[2, 2], waic_time = waic_time,
      path_err   = path_err, path_err_msg = path_err_msg,
      runtime    = as.numeric(proc.time()[3] - t0),
      nMCMC      = nMCMC, burnin = burnin, S = S, n = n, p = p,
      partial    = partial, iter_done = upto),
      if (partial) list() else list(cond_llik = cond_llik[, keep, drop = FALSE]))
    if (partial) out[names(checkpoint_meta)] <- checkpoint_meta
    if (return_paths) out$Z_last <- lapply(data, function(d) d$Z)
    out
  }

  for (iter in 1:nMCMC) {
    if (verbose && iter %% 100 == 0) message("[LN] iter ", iter, "/", nMCMC)

    for (i in 1:n) {
      oldZ <- data[[i]]$Z
      for (rep_i in seq_len(reps[i])) {
      call_path <- function()
        SemiMarkovPathSampler_LN(iter, Pij, lambda, gamma, sigma2,
                                 T.star = TT, data = data[[i]],
                                 absorbing.state, KnownEnd, steps, p_full = p_full)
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
      if (ran) {
        path_acc_sum <- path_acc_sum + isTRUE(result$accepted)
        wi <- if (isTRUE(result$window == 1)) 1 else 2
        acc_win[wi, ] <- acc_win[wi, ] + c(isTRUE(result$accepted), 1)
        path_acc_cnt <- path_acc_cnt + 1
        data[[i]] <- result
      }
      }
    }

    ce <- counts_exposure(data, S); Mik <- ce$M; Tik <- ce$T
    for (k in 1:S) lambda[k] <- rgamma(1, a_lambda + Mik[k], b_lambda + Tik[k])

    up <- update_lognormal_params(data, S, gamma, sigma2, m0, V0,
                                  rep(a_sigma, S), rep(b_sigma, S), absorbing.state)
    gamma <- up$gamma; sigma2 <- up$sigma2

    if (S > 2) {
      Ncount <- matrix(0, S, S)
      for (i in 1:n) {
        st <- data[[i]]$Z[, 1]
        if (length(st) > 1)
          for (h in 1:(length(st) - 1)) Ncount[st[h], st[h + 1]] <- Ncount[st[h], st[h + 1]] + 1
      }
      for (k in 1:S) {
        if (k == absorbing.state) next
        ak <- a_p + Ncount[k, -k]
        g  <- rgamma(length(ak), ak, 1); Pij[k, ] <- g / sum(g)
      }
    }

    lambda_chain[iter, ] <- lambda
    sigma2_chain[iter, ] <- sigma2
    gamma_chain[iter, , ] <- gamma
    Pij_chain[, , iter]   <- Pij
    marg_llik[, iter] <- NA_real_
    if (iter > burnin && (iter - burnin) %% waic_thin == 0) { tw <- proc.time()[3]
      mlv <- sapply(1:n, function(jj) unlist(
        marg_loglik_LN(data[[jj]], Pij, lambda, gamma, sigma2, TT, steps_waic, waic_M)[c("logml", "v")]))
      marg_llik[, iter] <- mlv[1, ]; marg_llik_v[, iter] <- mlv[2, ]
      waic_time <- waic_time + as.numeric(proc.time()[3] - tw)
    }
    cond_llik[, iter] <- sapply(1:n, function(jj) ind_cond_lik_LN(data[[jj]], lambda))
    if (!is.null(checkpoint) && iter %% checkpoint_every == 0 && iter < nMCMC)
      saveRDS(make_out(iter, partial = TRUE), checkpoint)

  }

  make_out(nMCMC, partial = FALSE)
}
