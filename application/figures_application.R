args    <- commandArgs(TRUE)
FIT_DIR <- if (length(args) >= 1) args[1] else "fits_w3p95"
OUT_FIG <- if (length(args) >= 2) args[2] else "figures"
K1_WAIC <- if (length(args) >= 3) as.numeric(args[3]) else NA
TT      <- 36
KSEL    <- 3
dir.create(OUT_FIG, showWarnings = FALSE)

COL <- c(markov = "#2a78d6", gamma = "#eb6834", lognormal = "#1baf7a")
LAB <- c(markov = "Markov", gamma = "Semi-Markov (Gamma)", lognormal = "Semi-Markov (log-Normal)")
STATE <- c("State 1 (calm)", "State 2 (elevated volatility)", "State 3 (high turbulence)")
CHCOL <- c("#2a78d6", "#eb6834", "#1baf7a", "#8a5cc2")

read_chains <- function(model, K) {
  fs <- file.path(FIT_DIR, sprintf("fit_%s_K%d_chain%d.rds", model, K, 1:4))
  lapply(fs[file.exists(fs)], readRDS)
}
ordered_draws <- function(f) {
  o <- order(colMeans(f$lambda))
  out <- list(lambda = f$lambda[, o, drop = FALSE])
  if (!is.null(f$sigma2)) {
    out$mu <- matrix(f$gamma[, o, 1], nrow(f$lambda)); out$sigma2 <- f$sigma2[, o, drop = FALSE]
  } else { out$shape <- f$shape[, o, drop = FALSE]; out$rate <- f$rate[, o, drop = FALSE] }
  out
}
pool <- function(ch, nm, thin = 10) do.call(rbind, lapply(ch, function(f) {
  d <- ordered_draws(f)[[nm]]; d[seq(1, nrow(d), by = thin), , drop = FALSE] }))

base_par <- function() par(family = "sans", las = 1, mgp = c(2.2, 0.6, 0), tcl = -0.3,
                           cex.axis = 0.85, cex.lab = 0.95, bty = "l")

W <- readRDS(file.path(FIT_DIR, "waic_post_results.rds"))
wk <- sapply(names(COL), function(m) sapply(2:4, function(K) W[[sprintf("%s_K%d", m, K)]]$waic))
if (!is.na(K1_WAIC)) wk <- rbind(K1_WAIC, wk)
Ks <- if (!is.na(K1_WAIC)) 1:4 else 2:4
pdf(file.path(OUT_FIG, "waic_K.pdf"), width = 10, height = 3.8)
base_par(); par(mfrow = c(1, 3), mar = c(4, 4.6, 2.2, 1))
for (zoom in c(FALSE, TRUE)) {
  idx <- if (zoom) which(Ks >= 2) else seq_along(Ks)
  matplot(Ks[idx], wk[idx, ], type = "b", pch = 19, lty = 1, lwd = 2, col = COL, xaxt = "n",
          xlab = "Number of latent states K", ylab = "WAIC", main = if (zoom) "K = 2, 3, 4" else "K = 1, ..., 4",
          font.main = 1, cex.main = 1)
  axis(1, at = Ks[idx]); grid(nx = NA, ny = NULL, col = "grey90", lty = 1)
  if (!zoom) legend("topright", legend = LAB, col = COL, lwd = 2, pch = 19, bty = "n", cex = 0.85)
}
dec <- rbind(wk[Ks == 2, ] - wk[Ks == 3, ], wk[Ks == 3, ] - wk[Ks == 4, ])
barplot(t(dec), beside = TRUE, col = COL, border = NA, names.arg = c("K = 2 to 3", "K = 3 to 4"),
        ylab = "Decrease in WAIC", main = "Successive decrements", font.main = 1, cex.main = 1)
dev.off()

tt <- seq(0.05, TT, length.out = 300)
curves <- function(model, what) {
  ch <- read_chains(model, KSEL); L <- pool(ch, "lambda")
  sapply(1:KSEL, function(k) {
    m <- if (model == "lognormal") {
      mu <- pool(ch, "mu")[, k]; sd <- sqrt(pool(ch, "sigma2")[, k])
      sapply(tt, function(t) { f <- dlnorm(t, mu, sd); S <- plnorm(t, mu, sd, lower.tail = FALSE)
        if (what == "hazard") mean(f / pmax(S, 1e-300)) else mean(f) })
    } else {
      a <- pool(ch, "shape")[, k]; b <- pool(ch, "rate")[, k]
      sapply(tt, function(t) { f <- dgamma(t, a, b); S <- pgamma(t, a, b, lower.tail = FALSE)
        if (what == "hazard") mean(f / pmax(S, 1e-300)) else mean(f) })
    }
    m })
}
for (what in c("hazard", "sojourn")) {
  cv <- lapply(names(COL), curves, what = if (what == "hazard") "hazard" else "density"); names(cv) <- names(COL)
  pdf(file.path(OUT_FIG, sprintf("%s_K%d.pdf", what, KSEL)), width = 10, height = 3.6)
  base_par(); par(mfrow = c(1, KSEL), mar = c(4, 4.4, 2.2, 1))
  for (k in 1:KSEL) {
    yy <- sapply(cv, function(x) x[, k]); yl <- c(0, max(yy[is.finite(yy)]) * 1.05)
    matplot(tt, yy, type = "l", lty = 1, lwd = 2, col = COL, ylim = yl,
            xlab = "Elapsed sojourn time (months)",
            ylab = if (what == "hazard") "Hazard (per month)" else "Density",
            main = STATE[k], font.main = 1, cex.main = 1)
    grid(nx = NA, ny = NULL, col = "grey90", lty = 1)
    if (k == 1) legend("topright", legend = LAB, col = COL, lwd = 2, bty = "n", cex = 0.8)
  }
  dev.off()
}

trace_fig <- function(model, pars, labs, file) {
  ch <- read_chains(model, KSEL); D <- lapply(ch, ordered_draws)
  nd <- nrow(D[[1]]$lambda); keep <- seq(1, nd, by = 10); it <- 2000 + keep
  pdf(file.path(OUT_FIG, file), width = 10, height = 2.6 * length(pars))
  base_par(); par(mfrow = c(length(pars), KSEL), mar = c(3.4, 4.2, 2, 0.8))
  for (p in seq_along(pars)) for (k in 1:KSEL) {
    y <- sapply(D, function(d) d[[pars[p]]][keep, k])
    matplot(it, y, type = "l", lty = 1, lwd = 0.6, col = adjustcolor(CHCOL[seq_len(ncol(y))], 0.8),
            xlab = "Iteration", ylab = "", main = parse(text = sprintf(labs[p], k)), font.main = 1, cex.main = 1.1)
  }
  dev.off()
}
trace_fig("gamma",     c("lambda", "shape", "rate"),  c("lambda[%d]", "alpha[%d]", "beta[%d]"), "trace_gamma_K3.pdf")
trace_fig("lognormal", c("lambda", "mu", "sigma2"),   c("lambda[%d]", "mu[%d]", "sigma[%d]^2"), "trace_lognormal_K3.pdf")
cat("Figures written to", normalizePath(OUT_FIG), "\n")
