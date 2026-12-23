SKIP_RUN <- TRUE
suppressMessages(source("run_application.R")); source(file.path(R_DIR, "waic_post.R"))
data <- load_data(DATA_FILE)
cache_dir <- file.path(OUT_DIR, "waic_post"); dir.create(cache_dir, showWarnings = FALSE)
args <- commandArgs(TRUE)
fs   <- list.files(OUT_DIR, pattern = "^fit_.*\\.rds$")
keys <- if (length(args)) strsplit(args[1], ",")[[1]] else unique(sub("^fit_(.*)_chain[0-9]+\\.rds$", "\\1", fs))

res <- list()
for (k in keys) {
  t0 <- proc.time()[3]
  cf <- sort(fs[startsWith(fs, paste0("fit_", k, "_chain"))]); if (!length(cf)) next
  ci <- as.integer(sub(".*_chain([0-9]+)\\.rds$", "\\1", cf))
  ch <- lapply(file.path(OUT_DIR, cf), readRDS)
  res[[k]] <- waic_post(ch, data, file.path(cache_dir, sprintf("heavy_%s_chain%d.rds", k, ci)), N_CORES)
  cat(sprintf("%-13s %d chains | WAIC %8.1f (p_WAIC %5.1f) | %2d units re-estimated | %.0f min\n",
              k, length(ch), res[[k]]$waic, res[[k]]$p_waic, length(res[[k]]$heavy), (proc.time()[3] - t0) / 60))
  saveRDS(res, file.path(OUT_DIR, "waic_post_results.rds"))
}
