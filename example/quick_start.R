suppressMessages({ library(mvtnorm); library(gtools); library(MASS) })
local({ owd <- setwd("../R"); on.exit(setwd(owd))
  for (f in c("functions_G.R", "functions_LN.R", "sampler_sim_G.R", "sampler_sim_LN.R", "helpers_app.R"))
    source(f, local = globalenv()) })
source("../simulations/scenarios.R")

s <- SCENARIOS$S1_base; s$N <- 20
data <- simulate_data(s, seed = 2026)
cat("events per unit:", round(mean(sapply(data, function(d) length(d$Y))), 1), "\n")

BURST_GAP <- "auto"; BURST_MIN <- 2
ini <- make_init(data, K = 2, model = "gamma", chain = 1)

fit <- run_gamma_sim_fit(ini$data, S = 2, J = 24, nMCMC = 2000, burn.in = 0.25,
                         p_full = 0.3, theta_reps = 10, waic_thin = 1e9,
                         verbose = FALSE, seed = 1, init = ini$par)

o <- order(colMeans(fit$lambda))
lam <- fit$lambda[, o]; sh <- fit$shape[, o]; ra <- fit$rate[, o]
summ <- function(x) sprintf("%6.2f [%5.2f, %5.2f]", mean(x), quantile(x, .025), quantile(x, .975))
tv <- true_values(s)
cat("\nposterior mean [95% interval]      true value\n")
for (k in 1:2) {
  cat(sprintf("lambda_%d        %s   %5.2f\n", k, summ(lam[, k]), tv$lambda[k]))
  cat(sprintf("shape_%d         %s   %5.2f\n", k, summ(sh[, k]), tv$shape[k]))
  cat(sprintf("mean sojourn_%d  %s   %5.2f\n", k, summ(sh[, k] / ra[, k]), tv$mean_soj[k]))
}
cat(sprintf("\nacceptance rate of the path update: %.2f\n", fit$path_acc))
