XLSX_FILE <- "Volatility.xlsx"
OUT_FILE  <- "data.RData"
WINDOW    <- 3
PROB      <- 0.95
RUN       <- WINDOW
TT        <- 36

suppressMessages({ library(readxl); library(zoo) })
raw <- suppressMessages(read_excel(XLSX_FILE))
raw <- raw[-(1:2), ]
firm  <- as.character(raw[[2]])
price <- t(apply(as.matrix(raw[, -(1:2)]), 1, function(p) rev(as.numeric(p))))
stopifnot(!anyNA(price))

ret <- t(apply(log(price), 1, diff))
vol <- t(apply(ret, 1, function(r) rollapply(r, WINDOW, sd, fill = NA, align = "right")))
xi  <- unname(quantile(vol, PROB, na.rm = TRUE))
first <- WINDOW; last <- ncol(vol); L <- last - first + 1

onsets <- function(v) {
  e <- which(v > xi)
  if (!length(e)) return(integer(0))
  e[c(TRUE, diff(e) > RUN)]
}
data <- lapply(seq_len(nrow(vol)), function(i) {
  e <- onsets(vol[i, ])
  list(Y = (e - first + 0.5) / L * TT, TT = TT)
})
names(data) <- firm
exc <- rowSums(vol > xi, na.rm = TRUE)
info <- list(firm = firm, threshold = xi, window = WINDOW, prob = PROB, run = RUN, TT = TT,
             days = L, n_exceedance_days = exc, n_events = sapply(data, function(d) length(d$Y)))
save(data, info, file = OUT_FILE)

cat(sprintf("threshold (%.1fth pct of %d-day rolling sd) = %.4f\n", 100 * PROB, WINDOW, xi))
cat(sprintf("exceedance days: %d  ->  events (episodes): %d in %d of %d firms\n",
            sum(exc), sum(info$n_events), sum(info$n_events > 0), length(data)))
