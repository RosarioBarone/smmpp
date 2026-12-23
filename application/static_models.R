SKIP_RUN <- TRUE; suppressMessages(source("run_application.R")); source(file.path(R_DIR, "waic_post.R")); set.seed(1)
data <- load_data("data.RData"); N <- sapply(data, function(d) length(d$Y)); n <- length(N);
mixpois <- function(K, iters = 6000, burn = 1000, a = 1, b = 1) {
  lam <- sort(rgamma(K, a + sum(N) / K, b + n * TT)) * seq(0.5, 2, length.out = K); pi <- rep(1 / K, K); LL <- NULL
  for (it in 1:iters) {
    lp <- sapply(1:K, function(c) log(pi[c]) + N * log(lam[c]) - lam[c] * TT)
    pr <- exp(lp - apply(lp, 1, max)); z <- apply(pr, 1, function(p) sample.int(K, 1, prob = p))
    nc <- tabulate(z, K); sc <- sapply(1:K, function(c) sum(N[z == c]))
    lam <- rgamma(K, a + sc, b + nc * TT); pi <- { g <- rgamma(K, 1 + nc); g / sum(g) }
    if (it > burn && it %% 5 == 0) { l <- sapply(1:K, function(c) log(pi[c]) + N * log(lam[c]) - lam[c] * TT)
      LL <- cbind(LL, apply(l, 1, function(x) max(x) + log(sum(exp(x - max(x)))))) } }
  waic_ll(LL) }
frailty <- function(iters = 20000, burn = 2000) {
  lp_y <- function(al, be) al * log(be) + lgamma(al + N) - lgamma(al) - (al + N) * log(be + TT)
  lpost <- function(th) { al <- exp(th[1]); be <- exp(th[2]); sum(lp_y(al, be)) + dgamma(al, 1, 1, log = TRUE) + dgamma(be, 1, 1, log = TRUE) + sum(th) }
  th <- c(log(0.3), log(1)); cur <- lpost(th); LL <- NULL
  for (it in 1:iters) { p <- th + rnorm(2, 0, 0.25); lp <- lpost(p); if (log(runif(1)) < lp - cur) { th <- p; cur <- lp }
    if (it > burn && it %% 20 == 0) LL <- cbind(LL, lp_y(exp(th[1]), exp(th[2]))) }
  waic_ll(LL) }
S <- list(K1 = waic_K1(data), mix2 = mixpois(2), mix3 = mixpois(3), mix4 = mixpois(4), frailty = frailty())
for (k in names(S)) cat(sprintf("%-8s WAIC %7.1f p %4.1f\n", k, S[[k]]$waic, S[[k]]$p_waic))
saveRDS(S, "static.rds")
