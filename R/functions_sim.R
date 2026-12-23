PRIORS <- list(
  default = list(a_lambda = 1,   b_lambda = 1,   a_shape = 1,   b_shape = 1,   a_rate = 1,   b_rate = 1),
  vague   = list(a_lambda = 0.1, b_lambda = 0.1, a_shape = 0.1, b_shape = 0.1, a_rate = 0.1, b_rate = 0.1),
  markov_centred = list(a_lambda = 1, b_lambda = 1, a_shape = 4, b_shape = 4, a_rate = 1, b_rate = 1))

task_file <- function(id) file.path(RES_DIR, paste0(id, ".rds"))

post_summ <- function(x) {
  q <- quantile(x, c(.025, .5, .975), names = FALSE)
  d <- if (requireNamespace("posterior", quietly = TRUE))
    c(ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x), rhat = posterior::rhat(x)) else
    c(ess_bulk = unname(coda::effectiveSize(x)), ess_tail = NA, rhat = NA)
  c(mean = mean(x), sd = sd(x), q025 = q[1], median = q[2], q975 = q[3], d)
}

summarise_bayes <- function(fit, K) {
  fit$K <- K
  rl <- relabel_chains(list(fit))[[1]]
  pars <- intersect(c("lambda", "mean_soj", "cv_soj", "shape"), names(rl))
  if (isTRUE(fit$markov)) pars <- setdiff(pars, c("cv_soj", "shape"))
  tab <- do.call(rbind, lapply(pars, function(p) do.call(rbind, lapply(1:K, function(k)
    data.frame(par = p, k = k, t(post_summ(rl[[p]][, k])))))))
  th <- seq(1, nrow(rl$lambda), by = 2)
  list(tab = tab, draws = lapply(rl[pars], function(m) m[th, , drop = FALSE]),
       P = apply(rl$P, c(2, 3), mean))
}

fit_bayes <- function(data, K, method, tk) {
  pr <- PRIORS[[tk$prior]]
  ini <- make_init(data, K, method, 1)
  set.seed(tk$seed)
  waic_thin <- if (tk$waic) max(1, floor(tk$nMCMC * (1 - BURN) / WAIC_DRAWS)) else 10^9
  if (method == "lognormal")
    run_lognorm_sim_fit(ini$data, S = K, J = tk$J, nMCMC = tk$nMCMC, burn.in = BURN, covariates = FALSE,
                        p_full = tk$p_full, waic_M = WAIC_M, waic_thin = waic_thin, waic_J = 2 * tk$J,
                        verbose = FALSE, seed = tk$seed, init = ini$par)
  else
    run_gamma_sim_fit(ini$data, S = K, J = tk$J, nMCMC = tk$nMCMC, burn.in = BURN, markov = method == "markov",
                      p_full = tk$p_full, waic_M = WAIC_M, waic_thin = waic_thin, waic_J = 2 * tk$J,
                      a_lambda = pr$a_lambda, b_lambda = pr$b_lambda, a_shape = pr$a_shape, b_shape = pr$b_shape,
                      a_rate = pr$a_rate, b_rate = pr$b_rate, theta_reps = THETA_REPS,
                      verbose = FALSE, seed = tk$seed, init = ini$par)
}

run_task <- function(tk) {
  f_out <- task_file(tk$id)
  if (file.exists(f_out)) return(invisible("done before"))
  t0 <- proc.time()[3]
  res <- tryCatch({
    if (tk$method == "app_gamma") {
      e <- new.env(); load(APP_DATA, envir = e)
      data <- lapply(e$data, function(d) list(Y = sort(d$Y), TT = d$TT, x = 1,
                                              Z = cbind(state = 1, sojourn = d$TT, cens = 1)))
      BURST_GAP <<- 2; K <- 3; truth <- NULL
    } else {
      s <- SCENARIOS[[tk$scenario]]; K <- s$K; truth <- true_values(s)
      data <- simulate_data(s, data_seed(tk$scenario, tk$rep))
      BURST_GAP <<- "auto"
    }
    out <- list(task = tk, truth = truth, n_events = sum(sapply(data, function(d) length(d$Y))))
    if (tk$method %in% c("gamma", "lognormal", "markov", "app_gamma")) {
      fit <- fit_bayes(data, K, if (tk$method == "app_gamma") "gamma" else tk$method, tk)
      out$summary <- summarise_bayes(fit, K)
      out$diag <- c(path_acc = fit$path_acc, path_acc_full = fit$path_acc_full, path_acc_win = fit$path_acc_win,
                    n_full = fit$n_full, n_win = fit$n_win, path_err = fit$path_err,
                    runtime = fit$runtime, waic_time = fit$waic_time)
      if (tk$waic) {
        tw <- proc.time()[3]
        w <- waic_post(list(fit), data, caches = NULL, ncores = 1)
        out$waic <- list(waic = w$waic, p_waic = w$p_waic, elpd_i = w$elpd_i, n_heavy = length(w$heavy))
        out$diag["waic_post_time"] <- proc.time()[3] - tw
      }
    } else if (tk$method == "fs") {
      ini <- make_init(data, K, "markov", 1)
      fit <- run_fs_gibbs(ini$data, K, nMCMC = tk$nMCMC, burn.in = BURN, init = ini$par, seed = tk$seed)
      out$summary <- summarise_bayes(fit, K)
      out$diag <- c(path_acc = 1, runtime = fit$runtime, waic_time = 0)
    } else {
      ini <- make_init(data, K, "gamma", 1)
      out$ml <- fit_phasetype(data, K, tk$method, ini$par, n_start = PT_NSTART, seed = tk$seed)
    }
    out
  }, error = function(e) list(task = tk, error = conditionMessage(e)))
  res$elapsed <- as.numeric(proc.time()[3] - t0)
  saveRDS(res, f_out)
  invisible(if (is.null(res$error)) "ok" else res$error)
}
