r <- readRDS("tables_tex/sim_tables.rds")
SC <- c("S1_base", "S2_decreasing", "S3_markov", "S4_weibull", "S5_lognormal",
        "S6_weak", "S7_censored", "S8_frequent", "S9_smallN", "S10_K3")
cmp <- r$A_cmp; cmp <- cmp[cmp$scenario %in% SC, ]
sc <- SC[SC %in% unique(cmp$scenario)]
cairo_pdf("tables_tex/fig_sim_delta_elpd.pdf", width = 7.5, height = 4)
par(mar = c(3.2, 4.2, 0.6, 0.6), mgp = c(2.2, 0.6, 0), las = 1, cex.axis = 0.85)
at <- rep(seq_along(sc) * 3, each = 2) + c(-0.55, 0.55)
lst <- unlist(lapply(sc, function(s) list(cmp$delta[cmp$scenario == s & cmp$model == "gamma"],
                                          cmp$delta[cmp$scenario == s & cmp$model == "lognormal"])), recursive = FALSE)
plot(NA, xlim = c(1.5, max(at) + 1.5), ylim = range(unlist(lst)), xaxt = "n", xlab = "", ylab = expression(Delta * "ELPD vs Markov"))
abline(h = 0, lty = 2, col = "grey40")
boxplot(lst, at = at, add = TRUE, xaxt = "n", yaxt = "n", boxwex = 0.9, col = rep(c("grey85", "white"), length(sc)),
        outcex = 0.5, lwd = 0.8)
axis(1, at = seq_along(sc) * 3, labels = sub("_.*", "", sc), tick = FALSE)
legend("topleft", fill = c("grey85", "white"), legend = c("Gamma", "log-Normal"), bty = "n", cex = 0.85)
dev.off()
