args <- commandArgs(TRUE)
RES_DIR <- if (length(args)) args else "results"
OUT <- "tables"; dir.create(OUT, showWarnings = FALSE)
suppressMessages(library(posterior))

fs <- unlist(lapply(RES_DIR, list.files, pattern = "\\.rds$", full.names = TRUE))
R <- lapply(fs, readRDS)
err <- Filter(function(r) !is.null(r$error), R)
R <- Filter(function(r) is.null(r$error), R)
cat(length(R), "tasks OK,", length(err), "with errors\n")
if (length(err)) print(table(sapply(err, function(r) r$task$part), sapply(err, function(r) r$error)))
tk <- function(r, f) r$task[[f]]
sel <- function(part) Filter(function(r) tk(r, "part") == part, R)

par_rows <- function(r) {
  tr <- r$truth; K <- length(tr$lambda)
  if (!is.null(r$summary)) {
    t <- r$summary$tab
    est <- t$mean; lo <- t$q025; hi <- t$q975; par <- t$par; k <- t$k
    ess <- t$ess_bulk; rhat <- t$rhat
  } else {
    e <- r$ml$est; nm <- names(e)
    par <- sub("[0-9]+$", "", nm); k <- as.integer(sub("^[a-z_]+", "", nm))
    est <- unname(e); lo <- r$ml$ci[, 1]; hi <- r$ml$ci[, 2]; ess <- NA; rhat <- NA
  }
  tv <- mapply(function(p, kk) tr[[p]][kk], par, k)
  data.frame(scenario = tk(r, "scenario"), rep = tk(r, "rep"), method = tk(r, "method"),
             J = tk(r, "J"), p_full = tk(r, "p_full"), prior = tk(r, "prior"),
             par = par, k = k, truth = tv, est = est, lo = lo, hi = hi, ess = ess, rhat = rhat)
}
acc_table <- function(d, by) {
  d <- d[!is.na(d$truth), ]
  a <- aggregate(cbind(bias = est - truth, rel_bias = (est - truth) / truth, sq = (est - truth)^2,
                       cover = as.numeric(lo <= truth & truth <= hi), width = hi - lo,
                       ess = ess, rhat_gt_1.05 = as.numeric(rhat > 1.05)) ~ .,
                 data = d[, c(by, "est", "truth", "lo", "hi", "ess", "rhat")],
                 FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass)
  a$rmse <- sqrt(a$sq); a$sq <- NULL
  a$cover[is.nan(a$cover)] <- NA
  n <- aggregate(rep ~ ., data = d[, c(by, "rep")], FUN = length); names(n)[ncol(n)] <- "n_rep"
  merge(a, n)
}
rnd <- function(d) { i <- sapply(d, is.numeric); d[i] <- lapply(d[i], round, 3); d }
show <- function(title, d, file) { cat("\n====", title, "====\n"); print(rnd(d), row.names = FALSE)
  write.csv(d, file.path(OUT, file), row.names = FALSE) }
out <- list()

A <- sel("A")
if (length(A)) {
  dA <- do.call(rbind, lapply(A, par_rows))
  out$A_par <- acc_table(dA, c("scenario", "method", "par", "k"))
  show("A: bias, coverage of 95% intervals, width, ESS (Bayesian fits)", out$A_par, "A_parameters.csv")
  dg <- do.call(rbind, lapply(A, function(r) data.frame(scenario = tk(r, "scenario"), method = tk(r, "method"),
           t(r$diag[c("path_acc", "path_acc_full", "path_acc_win", "runtime", "waic_time")]),
           max_rhat = max(r$summary$tab$rhat), min_ess = min(r$summary$tab$ess_bulk))))
  dg$sampler_min <- (dg$runtime - dg$waic_time) / 60
  out$A_diag <- aggregate(cbind(path_acc, path_acc_full, path_acc_win, sampler_min, min_ess,
                                rhat_ok = max_rhat < 1.05) ~ scenario + method, dg, mean)
  show("A: path acceptance, sampler minutes, min ESS, share of fits with all R-hat < 1.05", out$A_diag, "A_diagnostics.csv")
  W <- do.call(rbind, lapply(A, function(r) data.frame(scenario = tk(r, "scenario"), rep = tk(r, "rep"),
          method = tk(r, "method"), waic = r$waic$waic)))
  EL <- lapply(A, function(r) r$waic$elpd_i)
  key <- sapply(A, function(r) paste(tk(r, "scenario"), tk(r, "rep"), tk(r, "method")))
  cmp <- do.call(rbind, lapply(split(W, paste(W$scenario, W$rep)), function(w) {
    if (nrow(w) < 3) return(NULL)
    em <- EL[[match(paste(w$scenario[1], w$rep[1], "markov"), key)]]
    do.call(rbind, lapply(c("gamma", "lognormal"), function(m) {
      e <- EL[[match(paste(w$scenario[1], w$rep[1], m), key)]]; d <- e - em
      data.frame(scenario = w$scenario[1], rep = w$rep[1], model = m, delta = sum(d),
                 se = sqrt(length(d)) * sd(d), best = w$method[which.min(w$waic)]) }))
  }))
  if (!is.null(cmp)) {
    out$A_waic <- do.call(rbind, lapply(split(cmp, paste(cmp$scenario, cmp$model)), function(c)
      data.frame(scenario = c$scenario[1], model = c$model[1], n_rep = nrow(c),
                 mean_delta_elpd = mean(c$delta), mcse = sd(c$delta) / sqrt(nrow(c)),
                 share_delta_pos = mean(c$delta > 0), share_delta_gt_2se = mean(c$delta > 2 * c$se),
                 share_delta_lt_m2se = mean(c$delta < -2 * c$se))))
    show("A: Delta-ELPD vs Markov (mean, MCSE, share > 0, share > 2 SE, share < -2 SE)", out$A_waic, "A_waic.csv")
    b <- unique(cmp[, c("scenario", "rep", "best")])
    out$A_select <- as.data.frame.matrix(prop.table(table(b$scenario, b$best), 1))
    out$A_select$scenario <- rownames(out$A_select)
    show("A: share of replicates in which each model has the smallest WAIC", out$A_select, "A_selection.csv")
  }
}

B <- sel("B")
if (length(B)) {
  dB <- do.call(rbind, lapply(B, par_rows))
  out$B_par <- acc_table(dB, c("scenario", "method", "par", "k"))
  show("B: phase-type ML, bias, coverage of 95% Wald intervals, width", out$B_par, "B_parameters.csv")
  out$B_diag <- aggregate(cbind(converged = conv == 0, hessian_ok = hok, minutes = rt / 60) ~ scenario + method,
    do.call(rbind, lapply(B, function(r) data.frame(scenario = tk(r, "scenario"), method = tk(r, "method"),
      conv = r$ml$convergence, hok = r$ml$hessian_ok, rt = r$ml$runtime))), mean)
  show("B: convergence, invertible Hessian, minutes", out$B_diag, "B_diagnostics.csv")
}

ess_rate <- function(r) {
  t <- r$summary$tab; m <- (r$diag["runtime"] - r$diag["waic_time"]) / 60
  sapply(split(t$ess_bulk, t$par), min) / m
}
C <- sel("C")
if (length(C)) {
  dC <- do.call(rbind, lapply(C, function(r) data.frame(scenario = tk(r, "scenario"), rep = tk(r, "rep"),
          J = tk(r, "J"), p_full = tk(r, "p_full"), t(r$diag[c("path_acc", "path_acc_full", "path_acc_win")]),
          sec_per_iter = (r$diag["runtime"] - r$diag["waic_time"]) / tk(r, "nMCMC"),
          t(setNames(ess_rate(r), paste0("ess_per_min_", names(ess_rate(r))))))))
  out$C_eff <- aggregate(. ~ scenario + J + p_full, dC[, setdiff(names(dC), "rep")], median)
  show("C: acceptance, seconds per iteration, ESS per minute (medians over replicates)", out$C_eff, "C_efficiency.csv")
  dCp <- do.call(rbind, lapply(C, par_rows))
  out$C_par <- acc_table(dCp, c("scenario", "J", "p_full", "par", "k"))
  show("C: posterior summaries by grid / window setting (the target does not depend on them)", out$C_par, "C_parameters.csv")
}

D <- sel("D")
if (length(D)) {
  dD <- do.call(rbind, lapply(D, function(r) { e <- ess_rate(r)
    data.frame(scenario = tk(r, "scenario"), rep = tk(r, "rep"), method = tk(r, "method"),
               sec_per_iter = (r$diag["runtime"] - r$diag["waic_time"]) / tk(r, "nMCMC"),
               path_acc = r$diag["path_acc"], t(setNames(e, paste0("ess_per_min_", names(e)))),
               t(setNames(sapply(split(r$summary$tab$ess_bulk, r$summary$tab$par), min),
                          paste0("ess_", unique(r$summary$tab$par))))) }))
  out$D_eff <- aggregate(. ~ scenario + method, dD[, setdiff(names(dD), "rep")], median)
  show("D: exact Gibbs (fs) vs path augmentation (markov): medians over replicates", out$D_eff, "D_efficiency.csv")
  dDp <- do.call(rbind, lapply(D, par_rows))
  out$D_par <- acc_table(dDp, c("scenario", "method", "par", "k"))
  show("D: posterior summaries (both samplers target the same posterior)", out$D_par, "D_parameters.csv")
}

E <- sel("E")
if (length(E)) {
  base <- Filter(function(r) tk(r, "method") == "gamma" && tk(r, "scenario") %in% unique(sapply(E, tk, "scenario")) &&
                   tk(r, "rep") <= max(sapply(E, tk, "rep")), A)
  dE <- do.call(rbind, lapply(c(E, base), par_rows))
  out$E_par <- acc_table(dE, c("scenario", "prior", "par", "k"))
  show("E: prior sensitivity, Gamma model", out$E_par, "E_parameters.csv")
}

Fp <- sel("F")
if (length(Fp)) {
  out$F <- do.call(rbind, lapply(Fp, function(r) data.frame(p_full = tk(r, "p_full"),
            t(r$diag[c("path_acc", "path_acc_full", "path_acc_win", "n_full", "n_win", "runtime")]))))
  show("F: application, Gamma K = 3", out$F, "F_application.csv")
}

save(out, file = file.path(OUT, "summary.RData"))
cat("\nTables written to", normalizePath(OUT), "\n")
