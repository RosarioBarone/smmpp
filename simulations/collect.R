KEEP_DRAWS <- FALSE

source("scenarios.R")
source("tasks.R")

folder <- basename(getwd())
files  <- list.files("results", pattern = "\\.rds$", full.names = TRUE)
ids    <- sub("\\.rds$", "", basename(files))

res <- vector("list", length(files))
names(res) <- ids
bad <- character(0)
for (i in seq_along(files)) {
  x <- tryCatch(readRDS(files[i]), error = function(e) NULL)
  if (is.null(x)) { bad <- c(bad, ids[i]); next }
  if (!KEEP_DRAWS && is.list(x$summary)) x$summary$draws <- NULL
  res[[i]] <- x
}
res <- res[!vapply(res, is.null, logical(1))]

missing <- setdiff(TASKS$id, ids)
extra   <- setdiff(ids, TASKS$id)

out <- list(folder = folder, created = Sys.time(), keep_draws = KEEP_DRAWS,
            n_expected = nrow(TASKS), n_found = length(files), n_ok = length(res),
            missing = missing, unreadable = bad, extra = extra,
            results = res)

outfile <- paste0(folder, "_all.rds")
saveRDS(out, outfile, compress = "xz")

cat("Folder:          ", folder, "\n")
cat("Expected tasks:  ", nrow(TASKS), "\n")
cat("Files found:     ", length(files), "\n")
cat("Read correctly:  ", length(res), "\n")
cat("Missing tasks:   ", length(missing), "\n")
cat("Unreadable files:", length(bad), "\n")
if (length(missing)) print(table(sub("_r[0-9]+_.*", "", missing)))
if (length(bad)) print(bad)
cat("Saved:", outfile, "(", round(file.size(outfile) / 2^20, 1), "MB )\n")
