N_IT       <- 10000
BURN       <- 0.2
THETA_REPS <- 10
J_DEF      <- 24
P_FULL_DEF <- 0.3
WAIC_DRAWS <- 40
WAIC_M     <- 50
PT_NSTART  <- 3

R_MAIN  <- 100
R_GRID  <- 20
R_FS    <- 50
R_PRIOR <- 50

MAIN_SCEN <- c("S1_base", "S2_decreasing", "S3_markov", "S4_weibull", "S5_lognormal",
               "S6_weak", "S7_censored", "S8_frequent", "S9_smallN", "S10_K3")
PARTS  <- c("A", "B", "C", "D", "E", "F")
A_SCEN <- MAIN_SCEN

mk <- function(part, scenario, rep, method, J = J_DEF, p_full = P_FULL_DEF, prior = "default",
               waic = FALSE, nMCMC = N_IT) {
  d <- expand.grid(part = part, scenario = scenario, rep = rep, method = method, J = J, p_full = p_full,
                   prior = prior, waic = waic, nMCMC = nMCMC, stringsAsFactors = FALSE)
  d$id <- with(d, sprintf("%s_%s_r%03d_%s_J%d_p%.1f_%s", part, scenario, rep, method, J, p_full, prior))
  d
}

TASKS <- rbind(
  mk("A", A_SCEN, 1:R_MAIN, c("gamma", "lognormal", "markov"), waic = TRUE),
  mk("B", MAIN_SCEN, 1:R_MAIN, c("ptgamma", "cox2"), J = NA, p_full = NA),
  mk("C", c("S1_base", "S7_censored", "S8_frequent"), 1:R_GRID, "gamma",
     J = c(6, 12, 24, 48), p_full = c(0.3, 1)),
  mk("D", c("S3_markov", "S11_markovK3"), 1:R_FS, c("fs", "markov")),
  mk("E", c("S1_base", "S7_censored"), 1:R_PRIOR, "gamma", prior = c("vague", "markov_centred")),
  mk("F", "application", 1, "app_gamma", J = 6, p_full = c(1, 0.3), nMCMC = 2000)
)
TASKS$id <- gsub("_JNA_pNA", "", TASKS$id)
TASKS <- TASKS[TASKS$part %in% PARTS, ]
TASKS$seed <- sapply(TASKS$id, function(s) { u <- utf8ToInt(s); sum(u * seq_along(u)) %% 100000L + 1L })

TASKS$cost <- with(TASKS, {
  N <- sapply(scenario, function(s) if (s == "application") 101 else SCENARIOS[[s]]$N)
  K <- sapply(scenario, function(s) if (s == "application") 3 else SCENARIOS[[s]]$K)
  base <- nMCMC / N_IT * N / 50 * ifelse(K == 3, 2, 1)
  base * ifelse(method %in% c("ptgamma", "cox2"), 0.6, ifelse(method == "fs", 0.5, 1)) *
    ifelse(is.na(J), 1, (J / J_DEF)^0.3) + waic * 0.4 * N / 50 +
    ifelse(method == "app_gamma", 6, 0)
})
