library(foreach)
library(doSNOW)
library(parallel)

N_CORES  <- as.integer(Sys.getenv("SLURM_NTASKS", "40"))
RES_DIR  <- "results"
APP_DATA <- normalizePath("../application/data.RData", mustWork = FALSE)
CORE_DIR <- normalizePath("../R")
dir.create(RES_DIR, showWarnings = FALSE)

source("scenarios.R")
source("tasks.R")
if (!file.exists(APP_DATA)) TASKS <- TASKS[TASKS$part != "F", ]
args <- commandArgs(TRUE)
if (length(args)) TASKS <- TASKS[grepl(args[1], TASKS$id), ]
todo <- TASKS[!file.exists(file.path(RES_DIR, paste0(TASKS$id, ".rds"))), ]
todo <- todo[order(-todo$cost), ]
cat(sprintf("%s | %d tasks in the design, %d to run, %d cores\n",
            format(Sys.time()), nrow(TASKS), nrow(todo), N_CORES))
print(table(todo$part, todo$method))

cl <- makeCluster(N_CORES, type = "SOCK", outfile = "workers.log")
registerDoSNOW(cl)
clusterExport(cl, c("RES_DIR", "APP_DATA", "CORE_DIR", "N_IT", "BURN", "THETA_REPS", "WAIC_DRAWS", "WAIC_M", "PT_NSTART"))
clusterEvalQ(cl, {
  owd <- setwd(CORE_DIR)
  source("functions_G.R"); source("functions_LN.R")
  source("sampler_sim_G.R"); source("sampler_sim_LN.R")
  source("waic_post.R"); source("fs_gibbs.R"); source("phasetype_ml.R")
  source("helpers_app.R"); source("functions_sim.R")
  setwd(owd)
  source("scenarios.R")
  BURST_GAP <- "auto"; BURST_MIN <- 2
  DRAWS_HEAVY <- 10; J_FINE <- 96; M_MAX <- 1600
  suppressMessages({ library(mvtnorm); library(gtools); library(MASS); library(coda) })
  NULL
})

t_start <- Sys.time()
pb <- function(n) if (n %% 25 == 0)
  cat(sprintf("%s | %d / %d tasks done\n", format(Sys.time()), n, nrow(todo)))
res <- foreach(i = seq_len(nrow(todo)), .options.snow = list(progress = pb),
               .errorhandling = "pass") %dopar% {
  tk <- as.list(todo[i, ])
  cat(sprintf("%s start %s\n", format(Sys.time()), tk$id))
  r <- run_task(tk)
  cat(sprintf("%s end   %s: %s\n", format(Sys.time()), tk$id, r))
  r
}
stopCluster(cl)

st <- unlist(lapply(res, function(r) if (inherits(r, "error")) conditionMessage(r) else as.character(r)))
cat(sprintf("\n%s | finished in %.1f hours\n", format(Sys.time()),
            as.numeric(difftime(Sys.time(), t_start, units = "hours"))))
print(table(ifelse(st %in% c("ok", "done before"), st, "error")))
if (any(!st %in% c("ok", "done before"))) print(head(unique(st[!st %in% c("ok", "done before")]), 20))
