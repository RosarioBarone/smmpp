args <- commandArgs(TRUE)
dirs <- if (length(args)) args else "results"
OUT <- "tables_tex"; dir.create(OUT, showWarnings = FALSE)
suppressMessages(library(posterior))
fs <- unlist(lapply(dirs, list.files, pattern = "\\.rds$", full.names = TRUE))
R <- lapply(fs, readRDS)
err <- Filter(function(r) !is.null(r$error), R)
R <- Filter(function(r) is.null(r$error), R)
tk <- function(r, f) r$task[[f]]
sel <- function(part) Filter(function(r) tk(r, "part") == part, R)
SC <- c("S1_base", "S2_decreasing", "S3_markov", "S4_weibull", "S5_lognormal",
        "S6_weak", "S7_censored", "S8_frequent", "S9_smallN", "S10_K3")
LAB <- setNames(c("S1","S2","S3","S4","S5","S6","S7","S8","S9","S10","S11"), c(SC, "S11_markovK3"))

par_rows <- function(r) {
  tr <- r$truth
  if (!is.null(r$summary)) {
    t <- r$summary$tab; est <- t$median; lo <- t$q025; hi <- t$q975; par <- t$par; k <- t$k
    ess <- t$ess_bulk; rhat <- t$rhat
  } else {
    e <- r$ml$est; nm <- names(e); par <- sub("[0-9]+$", "", nm); k <- as.integer(sub("^[a-z_]+", "", nm))
    est <- unname(e); lo <- r$ml$ci[, 1]; hi <- r$ml$ci[, 2]; ess <- NA; rhat <- NA
  }
  tv <- mapply(function(p, kk) tr[[p]][kk], par, k)
  data.frame(part = tk(r, "part"), scenario = tk(r, "scenario"), rep = tk(r, "rep"), method = tk(r, "method"),
             J = tk(r, "J"), p_full = tk(r, "p_full"), prior = tk(r, "prior"),
             par = par, k = k, truth = tv, est = est, lo = lo, hi = hi, ess = ess, rhat = rhat)
}
acc <- function(d, by) {
  d <- d[!is.na(d$truth), ]
  d$rb <- (d$est - d$truth) / d$truth; d$cov <- as.numeric(d$lo <= d$truth & d$truth <= d$hi)
  d$se2 <- ((d$est - d$truth) / d$truth)^2
  a <- aggregate(cbind(rb, cov, se2) ~ ., d[, c(by, "rb", "cov", "se2")], function(x) mean(x, na.rm = TRUE), na.action = na.pass)
  a$rrmse <- sqrt(a$se2); a$se2 <- NULL
  a$rb_med <- aggregate(rb ~ ., d[, c(by, "rb")], median)$rb
  a$n_ci <- aggregate(cov ~ ., d[, c(by, "cov")], function(x) sum(!is.na(x)), na.action = na.pass)$cov
  n <- aggregate(rep ~ ., unique(d[, c(by, "rep")]), length); names(n)[ncol(n)] <- "n_rep"
  merge(a, n)
}
res <- list()

A <- sel("A")
dA <- do.call(rbind, lapply(A, par_rows))
res$A_par <- acc(dA, c("scenario", "method", "par"))
dg <- do.call(rbind, lapply(A, function(r) data.frame(scenario = tk(r, "scenario"), method = tk(r, "method"),
        acc = r$diag["path_acc"], rhat_ok = max(r$summary$tab$rhat) < 1.05, min_ess = min(r$summary$tab$ess_bulk),
        minutes = (r$diag["runtime"] - r$diag["waic_time"]) / 60)))
res$A_diag <- aggregate(cbind(acc, rhat_ok, min_ess, minutes) ~ scenario + method, dg, median)
res$A_diag$rhat_ok <- aggregate(rhat_ok ~ scenario + method, dg, mean)$rhat_ok
EL <- lapply(A, function(r) r$waic$elpd_i); W <- sapply(A, function(r) r$waic$waic)
key <- sapply(A, function(r) paste(tk(r, "scenario"), tk(r, "rep"), tk(r, "method")))
grp <- unique(sapply(A, function(r) paste(tk(r, "scenario"), tk(r, "rep"))))
cmp <- do.call(rbind, lapply(grp, function(g) {
  ii <- match(paste(g, c("gamma", "lognormal", "markov")), key); if (anyNA(ii)) return(NULL)
  sc <- sub(" [0-9]+$", "", g); best <- c("gamma", "lognormal", "markov")[which.min(W[ii])]
  do.call(rbind, lapply(1:2, function(m) { d <- EL[[ii[m]]] - EL[[ii[3]]]
    data.frame(scenario = sc, model = c("gamma", "lognormal")[m], delta = sum(d), se = sqrt(length(d)) * sd(d), best = best) }))
}))
res$A_waic <- do.call(rbind, lapply(split(cmp, paste(cmp$scenario, cmp$model)), function(c)
  data.frame(scenario = c$scenario[1], model = c$model[1], n = nrow(c), mean = mean(c$delta),
             mcse = sd(c$delta) / sqrt(nrow(c)), gt2 = mean(c$delta > 2 * c$se), lt2 = mean(c$delta < -2 * c$se))))
b <- unique(cmp[cmp$model == "gamma", c("scenario", "best", "delta")])
res$A_sel <- as.data.frame.matrix(prop.table(table(factor(b$scenario), factor(b$best, c("gamma", "lognormal", "markov"))), 1))
res$A_cmp <- cmp

B <- sel("B")
dB <- do.call(rbind, lapply(B, par_rows))
res$B_par <- acc(dB, c("scenario", "method", "par"))
res$B_diag <- aggregate(cbind(hok, minutes) ~ scenario + method, do.call(rbind, lapply(c(B, Filter(function(r) tk(r, "part") == "B", err)), function(r)
  data.frame(scenario = tk(r, "scenario"), method = tk(r, "method"),
             hok = if (is.null(r$error)) as.numeric(r$ml$hessian_ok) else 0,
             minutes = if (is.null(r$error)) r$ml$runtime / 60 else NA))), mean, na.action = na.pass)

ess_min_rate <- function(r) { m <- (r$diag["runtime"] - r$diag["waic_time"]) / 60; min(r$summary$tab$ess_bulk) / m }
C <- sel("C")
dC <- do.call(rbind, lapply(C, function(r) data.frame(scenario = tk(r, "scenario"), rep = tk(r, "rep"), J = tk(r, "J"),
        p_full = tk(r, "p_full"), acc = r$diag["path_acc"], acc_full = r$diag["path_acc_full"], acc_win = r$diag["path_acc_win"],
        spi = (r$diag["runtime"] - r$diag["waic_time"]) / tk(r, "nMCMC"), essmin = ess_min_rate(r),
        rhat_ok = max(r$summary$tab$rhat) < 1.05)))
res$C_eff <- aggregate(cbind(acc, acc_full, acc_win, spi, essmin) ~ scenario + J + p_full, dC, median)
res$C_eff$rhat_ok <- aggregate(rhat_ok ~ scenario + J + p_full, dC, mean)$rhat_ok
dCp <- do.call(rbind, lapply(C, par_rows))
res$C_par <- acc(dCp, c("scenario", "J", "p_full", "par"))

D <- sel("D")
dD <- do.call(rbind, lapply(D, function(r) { t <- r$summary$tab; m <- (r$diag["runtime"] - r$diag["waic_time"]) / 60
  data.frame(scenario = tk(r, "scenario"), method = tk(r, "method"), spi = 60 * m / tk(r, "nMCMC"),
             ess_l = min(t$ess_bulk[t$par == "lambda"]) / m, ess_m = min(t$ess_bulk[t$par == "mean_soj"]) / m,
             acc = r$diag["path_acc"]) }))
res$D_eff <- aggregate(cbind(spi, ess_l, ess_m, acc) ~ scenario + method, dD, median)
dDp <- do.call(rbind, lapply(D, par_rows))
res$D_par <- acc(dDp, c("scenario", "method", "par"))
pm <- reshape(dDp[, c("scenario", "rep", "method", "par", "k", "est")], idvar = c("scenario", "rep", "par", "k"),
              timevar = "method", direction = "wide")
res$D_agree <- aggregate(cbind(d = abs(est.fs - est.markov) / abs(est.fs)) ~ scenario + par, pm, function(x) c(med = median(x), max = max(x)))

E <- sel("E")
base <- Filter(function(r) tk(r, "method") == "gamma" && tk(r, "scenario") %in% c("S1_base", "S7_censored") && tk(r, "rep") <= 50, A)
dE <- do.call(rbind, lapply(c(E, base), par_rows))
res$E_par <- acc(dE, c("scenario", "prior", "par"))

Fp <- sel("F")
res$F <- do.call(rbind, lapply(Fp, function(r) data.frame(p_full = tk(r, "p_full"), t(r$diag[c("path_acc", "path_acc_full", "path_acc_win", "runtime")]))))
res$n_err <- table(sapply(err, function(r) paste(tk(r, "part"), tk(r, "scenario"), tk(r, "method"))))
saveRDS(res, file.path(OUT, "sim_tables.rds"))
cat("done:", length(R), "ok,", length(err), "errors\n")
