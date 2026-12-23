r <- readRDS("tables_tex/sim_tables.rds")
OUT <- "tables_tex"
SC <- c("S1_base", "S2_decreasing", "S3_markov", "S4_weibull", "S5_lognormal",
        "S6_weak", "S7_censored", "S8_frequent", "S9_smallN", "S10_K3")
LAB <- setNames(paste0("S", 1:10), SC)
NA_ <- "--"
pc  <- function(x) if (length(x) == 0 || is.na(x)) NA_ else sprintf("$%d$", round(100 * x))
pc1 <- function(x) if (length(x) == 0 || is.na(x)) NA_ else sprintf("$%.0f$", 100 * x)
cv2 <- function(x) if (length(x) == 0 || is.na(x)) NA_ else sprintf("$%.2f$", x)
num <- function(x, d = 1) if (length(x) == 0 || is.na(x)) NA_ else sprintf(paste0("$%.", d, "f$"), x)
g <- function(d, ...) { a <- list(...); for (n in names(a)) d <- d[d[[n]] == a[[n]], , drop = FALSE]; d }
wr <- function(x, f) writeLines(x, file.path(OUT, f))

A <- r$A_par; W <- r$A_waic; S <- r$A_sel
rows <- sapply(SC, function(s) {
  ga <- g(A, scenario = s, method = "gamma"); mk <- g(A, scenario = s, method = "markov")
  w <- g(W, scenario = s, model = "gamma"); sl <- if (s %in% rownames(S)) S[s, ] else NULL
  paste(LAB[s], pc(g(ga, par = "mean_soj")$rb_med), cv2(g(ga, par = "mean_soj")$cov), cv2(g(ga, par = "cv_soj")$cov),
        pc(g(mk, par = "mean_soj")$rb_med), cv2(g(mk, par = "mean_soj")$cov),
        if (nrow(w)) sprintf("$%.1f$ ($%.1f$)", w$mean, w$mcse) else NA_, pc(w$gt2),
        if (is.null(sl)) NA_ else sprintf("$%d$/$%d$/$%d$", round(100 * sl$gamma), round(100 * sl$lognormal), round(100 * sl$markov)),
        sep = " & ")
})
wr(paste0(rows, " \\\\"), "main_tabA.tex")

C <- r$C_eff
rowsC <- c()
for (s in c("S1_base", "S7_censored", "S8_frequent")) for (J in c(6, 12, 24, 48)) {
  a <- g(C, scenario = s, J = J, p_full = 0.3); b <- g(C, scenario = s, J = J, p_full = 1)
  rowsC <- c(rowsC, paste(if (J == 6) LAB[s] else "", sprintf("$%d$", J), cv2(a$acc), cv2(b$acc),
                          num(a$essmin, 2), num(b$essmin, 2), cv2(a$rhat_ok), cv2(b$rhat_ok), sep = " & "))
}
rowsC <- paste0(rowsC, " \\\\")
rowsC <- append(rowsC, "\\addlinespace", 4); rowsC <- append(rowsC, "\\addlinespace", 9)
wr(rowsC, "main_tabC.tex")

pn <- c(lambda = "$\\lambda_k$", mean_soj = "mean sojourn", cv_soj = "CV of sojourn")
rows <- c()
for (s in SC) for (p in names(pn)) {
  cell <- function(m) { x <- g(A, scenario = s, method = m, par = p)
    if (m == "markov" && p == "cv_soj") return(c("--", "--")); c(pc(x$rb_med), cv2(x$cov)) }
  rows <- c(rows, paste(c(if (p == "lambda") LAB[s] else "", pn[p], cell("gamma"), cell("lognormal"), cell("markov")), collapse = " & "))
}
rows <- paste0(rows, " \\\\")
idx <- seq(3, length(rows) - 1, by = 3); for (i in rev(idx)) rows <- append(rows, "\\addlinespace", i)
wr(rows, "S_tabA_par.tex")

rows <- sapply(SC, function(s) {
  cell <- function(m) { w <- g(W, scenario = s, model = m)
    if (!nrow(w)) return(rep(NA_, 3)); c(sprintf("$%.1f$ ($%.1f$)", w$mean, w$mcse), pc(w$gt2), pc(w$lt2)) }
  paste(c(LAB[s], cell("gamma"), cell("lognormal")), collapse = " & ") })
wr(paste0(rows, " \\\\"), "S_tabA_waic.tex")

D <- r$A_diag
rows <- sapply(SC, function(s) {
  cell <- function(m) { x <- g(D, scenario = s, method = m); c(cv2(x$acc), cv2(x$rhat_ok), if (nrow(x)) sprintf("$%d$", round(x$min_ess)) else NA_) }
  paste(c(LAB[s], cell("gamma"), cell("lognormal"), cell("markov")), collapse = " & ") })
wr(paste0(rows, " \\\\"), "S_tabA_diag.tex")

B <- r$B_par; BD <- r$B_diag
rowsb <- sapply(SC, function(s) {
  ga <- g(A, scenario = s, method = "gamma")
  f <- function(d, p, what) { x <- g(d, par = p); if (!nrow(x)) NA_ else if (what == "rb") pc(x$rb_med) else cv2(x$cov) }
  pt <- g(B, scenario = s, method = "ptgamma"); cx <- g(B, scenario = s, method = "cox2")
  fail <- function(m) { x <- g(BD, scenario = s, method = m); pc(1 - x$hok) }
  c(rb = paste(c(LAB[s], f(ga, "mean_soj", "rb"), f(pt, "mean_soj", "rb"), f(cx, "mean_soj", "rb"),
                 f(ga, "cv_soj", "rb"), f(pt, "cv_soj", "rb"), f(cx, "cv_soj", "rb")), collapse = " & "),
    cov = paste(c(LAB[s], f(ga, "mean_soj", "cov"), f(pt, "mean_soj", "cov"), f(cx, "mean_soj", "cov"),
                  f(ga, "cv_soj", "cov"), f(pt, "cv_soj", "cov"), f(cx, "cv_soj", "cov"), fail("ptgamma"), fail("cox2")), collapse = " & "))
})
wr(c(paste0(rowsb["rb", ], " &  &  \\\\"), "\\midrule", "\\multicolumn{9}{l}{\\emph{(b) Coverage of $95\\%$ intervals}} \\\\", paste0(rowsb["cov", ], " \\\\")), "S_tabB.tex")

CP <- r$C_par
rows <- c()
for (s in c("S1_base", "S7_censored", "S8_frequent")) for (J in c(6, 12, 24, 48)) {
  f <- function(pf, p) { x <- g(CP, scenario = s, J = J, p_full = pf, par = p); c(pc(x$rb_med), cv2(x$cov)) }
  rows <- c(rows, paste(c(if (J == 6) LAB[s] else "", sprintf("$%d$", J), f(0.3, "mean_soj"), f(1, "mean_soj"), f(0.3, "cv_soj"), f(1, "cv_soj")), collapse = " & "))
}
rows <- paste0(rows, " \\\\"); rows <- append(rows, "\\addlinespace", 4); rows <- append(rows, "\\addlinespace", 9)
wr(rows, "S_tabC_par.tex")

DE <- r$D_eff; DP <- r$D_par
rows <- c()
for (s in c("S3_markov", "S11_markovK3")) for (m in c("fs", "markov")) {
  x <- g(DE, scenario = s, method = m); pl <- g(DP, scenario = s, method = m, par = "lambda"); pm <- g(DP, scenario = s, method = m, par = "mean_soj")
  rows <- c(rows, paste(c(if (m == "fs") (if (s == "S3_markov") "S3 ($K=2$)" else "S11 ($K=3$)") else "",
    if (m == "fs") "Exact Gibbs" else "Path augmentation", num(x$spi, 2), num(x$ess_l, 1), num(x$ess_m, 1),
    pc(pl$rb_med), cv2(pl$cov), pc(pm$rb_med), cv2(pm$cov)), collapse = " & "))
}
rows <- paste0(rows, " \\\\"); rows <- append(rows, "\\addlinespace", 2)
wr(rows, "S_tabD.tex")

E <- r$E_par
rows <- c()
for (s in c("S1_base", "S7_censored")) for (pr in c("default", "vague", "markov_centred")) {
  f <- function(p) { x <- g(E, scenario = s, prior = pr, par = p); c(pc(x$rb_med), cv2(x$cov)) }
  rows <- c(rows, paste(c(if (pr == "default") LAB[s] else "", c(default = "Default", vague = "Vague", markov_centred = "Markov-centred")[pr],
                          f("lambda"), f("mean_soj"), f("shape")), collapse = " & "))
}
rows <- paste0(rows, " \\\\"); rows <- append(rows, "\\addlinespace", 3)
wr(rows, "S_tabE.tex")
cat("ok\n")
