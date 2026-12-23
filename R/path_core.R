lse <- function(v) {
  m <- max(v)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(v - m)))
}
log1mexp <- function(x) {
  out <- rep(-Inf, length(x))
  ok <- x < 0
  big <- ok & x > -log(2)
  out[big] <- log(-expm1(x[big]))
  out[ok & !big] <- log1p(-exp(x[ok & !big]))
  out
}
sample_log <- function(lw) {
  m <- max(lw)
  w <- exp(lw - m); w[!is.finite(w)] <- 0
  sample.int(length(w), 1, prob = w)
}

make_generator <- function(a, Pt) {
  A <- a * Pt
  diag(A) <- -a
  A
}
expm_generator <- function(A, t, tol = 1e-13) {
  S <- nrow(A); mu <- max(-diag(A))
  if (mu <= 0 || t <= 0) return(diag(S))
  R <- diag(S) + A / mu
  nmax <- qpois(1 - tol, mu * t) + 5
  w <- dpois(0:nmax, mu * t)
  P <- w[1] * diag(S); Rn <- diag(S)
  for (n in 1:nmax) { Rn <- Rn %*% R; P <- P + w[n + 1] * Rn }
  P
}

.unif <- new.env()
.unif$list <- list()
unif_cache <- function(Q) {
  for (ce in .unif$list) if (identical(ce$Q, Q)) return(ce)
  ce <- new.env(); S <- nrow(Q)
  ce$Q <- Q; ce$S <- S; ce$mu <- max(-diag(Q)); ce$R <- diag(S) + Q / ce$mu
  ce$pw <- matrix(as.vector(diag(S)), S * S, 1); ce$N <- 0L
  .unif$list <- c(list(ce), .unif$list)[seq_len(min(4L, length(.unif$list) + 1L))]
  ce
}
unif_N <- function(m) as.integer(ceiling(m + 10 * sqrt(m) + 20))
unif_extend <- function(ce, N) {
  if (N <= ce$N) return(invisible(ce))
  N2 <- max(N, 2L * ce$N); S <- ce$S
  new <- matrix(0, S * S, N2 - ce$N)
  Rn <- matrix(ce$pw[, ce$N + 1], S, S)
  for (i in seq_len(N2 - ce$N)) { Rn <- Rn %*% ce$R; new[, i] <- Rn }
  ce$pw <- cbind(ce$pw, new); ce$N <- N2
  invisible(ce)
}
expm_unif <- function(ce, t) {
  if (t <= 0) return(diag(ce$S))
  m <- ce$mu * t; N <- unif_N(m); unif_extend(ce, N)
  matrix(ce$pw[, 1:(N + 1), drop = FALSE] %*% dpois(0:N, m), ce$S, ce$S)
}

as_path <- function(Z) {
  if (is.null(dim(Z))) Z <- matrix(Z, nrow = 1)
  if (ncol(Z) < 3) Z <- cbind(Z[, 1:2, drop = FALSE], 0)
  Z[, 3] <- 0; Z[nrow(Z), 3] <- 1
  Z
}
block_entries <- function(Z) c(0, cumsum(Z[, 2]))[seq_len(nrow(Z))]

state_at <- function(Z, times) {
  ent <- block_entries(Z)
  Z[findInterval(times, ent), 1]
}

local_grid <- function(t0, TT, steps) {
  nint <- max(1L, ceiling((TT - t0) / steps - 1e-9))
  nodes <- c(t0 + (seq_len(nint) - 1) * steps, TT)
  list(nodes = nodes, len = diff(nodes), J = nint + 1L)
}

skeleton_of <- function(Z, g, b = 1) {
  inner <- if (g$J > 2) state_at(Z, g$nodes[2:(g$J - 1)]) else integer(0)
  c(Z[b, 1], inner, Z[nrow(Z), 1])
}

grid_skeleton_from_path <- function(Chain, TT, steps) {
  skeleton_of(as_path(Chain), local_grid(0, TT, steps))
}

interval_events <- function(Y, g, j) {
  lo <- g$nodes[j]; hi <- g$nodes[j + 1]
  if (j == g$J - 1) Y[Y >= lo & Y <= hi] else Y[Y >= lo & Y < hi]
}

interval_info <- function(Y, g, ceB, lambda) {
  S <- length(lambda); Lam <- diag(lambda, S)
  lapply(1:(g$J - 1), function(j) {
    e <- interval_events(Y, g, j)
    gaps <- diff(c(g$nodes[j], e, g$nodes[j + 1]))
    Ms <- lapply(gaps, function(s) expm_unif(ceB, s))
    P <- diag(S); ls <- 0
    for (m in seq_along(gaps)) {
      P <- P %*% Ms[[m]]
      if (m <= length(e)) P <- P %*% Lam
      sc <- max(P); P <- P / sc; ls <- ls + log(sc)
    }
    list(e = e, gaps = gaps, Ms = Ms, logL = log(P) + ls)
  })
}

make_path <- function(states, entries, TT) {
  keep <- c(TRUE, states[-1] != states[-length(states)])
  states <- states[keep]; entries <- entries[keep]
  soj <- diff(c(entries, TT))
  cbind(states, soj, c(rep(0, length(states) - 1), 1))
}

log_pp_lik <- function(Z, Y, lambda) {
  ent <- block_entries(Z)
  N <- tabulate(findInterval(Y, ent), nbins = nrow(Z))
  s <- Z[, 1]
  sum(N * log(lambda[s])) - sum(lambda[s] * Z[, 2])
}

counts_exposure <- function(data, S) {
  M <- numeric(S); Tk <- numeric(S)
  for (d in data) {
    Z <- as_path(d$Z)
    N <- tabulate(findInterval(d$Y, block_entries(Z)), nbins = nrow(Z))
    M  <- M  + tabulate(rep(Z[, 1], N), nbins = S)
    Tk <- Tk + vapply(1:S, function(k) sum(Z[Z[, 1] == k, 2]), 0)
  }
  list(M = M, T = Tk)
}

log_sm_density <- function(Z, logf, logS, Pt, from = 1) {
  L <- nrow(Z); s <- Z[, 1]; d <- Z[, 2]; out <- 0
  if (L > from) for (b in from:(L - 1))
    out <- out + logf(d[b], s[b]) + log(Pt[s[b], s[b + 1]])
  out + logS(d[L], s[L])
}

log_markov_density <- function(Z, a, Pt, from = 1) {
  L <- nrow(Z); s <- Z[, 1]; d <- Z[, 2]
  idx <- from:L
  out <- -sum(a[s[idx]] * d[idx])
  if (L > from) {
    b <- from:(L - 1)
    out <- out + sum(log(a[s[b]] * Pt[cbind(s[b], s[b + 1])]))
  }
  out
}

hsmm_forward <- function(logd, logD, logE, logpi0, logPt) {
  S <- nrow(logd); J <- ncol(logd)
  W <- matrix(0, S, J)
  for (t in seq_len(J - 1)) W[, t + 1] <- W[, t] + diag(logE[[t]])
  alpha  <- matrix(-Inf, S, J)
  inflow <- matrix(-Inf, S, J)
  for (t in seq_len(J - 1)) {
    for (k in 1:S) {
      v <- logpi0[k] + logd[k, t] + W[k, t]
      if (t > 1) {
        dl <- 1:(t - 1)
        v <- c(v, inflow[k, t - dl] + logd[k, dl] + W[k, t] - W[k, t - dl + 1])
      }
      alpha[k, t] <- lse(v)
    }
    for (k in 1:S) inflow[k, t] <- lse(alpha[, t] + logPt[, k] + logE[[t]][, k])
  }
  term <- matrix(-Inf, S, J)
  for (k in 1:S) {
    term[k, J] <- logpi0[k] + logD[k, J] + W[k, J]
    if (J > 1) {
      dl <- 1:(J - 1)
      term[k, dl] <- inflow[k, J - dl] + logD[k, dl] + W[k, J] - W[k, J - dl + 1]
    }
  }
  list(W = W, inflow = inflow, term = term, logZ = lse(term), S = S, J = J)
}

hsmm_sample <- function(fw, logd, logE, logpi0, logPt) {
  S <- fw$S; J <- fw$J; x <- integer(J)
  i <- sample_log(as.vector(fw$term))
  k <- (i - 1) %% S + 1; dl <- (i - 1) %/% S + 1
  x[(J - dl + 1):J] <- k; t <- J - dl; knext <- k
  while (t > 0) {
    lw <- matrix(-Inf, S, t)
    for (k in (1:S)[-knext]) {
      lw[k, t] <- logpi0[k] + logd[k, t] + fw$W[k, t]
      if (t > 1) {
        dl <- 1:(t - 1)
        lw[k, dl] <- fw$inflow[k, t - dl] + logd[k, dl] + fw$W[k, t] - fw$W[k, t - dl + 1]
      }
      lw[k, ] <- lw[k, ] + logPt[k, knext] + logE[[t]][k, knext]
    }
    i <- sample_log(as.vector(lw))
    k <- (i - 1) %% S + 1; dl <- (i - 1) %/% S + 1
    x[(t - dl + 1):t] <- k; t <- t - dl; knext <- k
  }
  x
}

hsmm_logq <- function(x, fw, logd, logD, logE, logpi0, logPt) {
  r <- rle(x); k <- r$values; len <- r$lengths; R <- length(k); J <- length(x)
  lp <- logpi0[k[1]] + sum(vapply(1:(J - 1), function(j) logE[[j]][x[j], x[j + 1]], 0))
  if (R > 1) lp <- lp + sum(logd[cbind(k[-R], len[-R])]) + sum(logPt[cbind(k[-R], k[-1])])
  lp + logD[k[R], len[R]] - fw$logZ
}

discretise_sojourn <- function(logS, S, J, steps) {
  logD <- matrix(0, S, J); logd <- matrix(-Inf, S, J)
  for (k in 1:S) {
    ls <- c(0, logS((1:J) * steps, k))
    logD[k, ] <- ls[1:J]
    logd[k, ] <- ls[1:J] + log1mexp(ls[2:(J + 1)] - ls[1:J])
  }
  list(logd = logd, logD = logD)
}

bridge_unif <- function(k, r, Tm, ce) {
  empty <- list(times = numeric(0), states = integer(0))
  S <- ce$S; m <- ce$mu * Tm; N <- unif_N(m); unif_extend(ce, N)
  w <- dpois(0:N, m) * ce$pw[k + (r - 1) * S, 1:(N + 1)]
  n <- sample.int(N + 1L, 1L, prob = w) - 1L
  if (n == 0L) return(empty)
  tt <- sort(runif(n, 0, Tm))
  colr <- ce$pw[(r - 1) * S + 1:S, 1:(n + 1), drop = FALSE]
  R <- ce$R; s <- k; done <- 0L; times <- numeric(0); states <- integer(0)
  repeat {
    rem <- n - done
    if (rem == 0L) break
    cs <- (1:S)[-s]; j <- 0:(rem - 1L)
    W <- (R[s, s]^j) * t(R[s, cs] * colr[cs, rem - j, drop = FALSE])
    wt <- c(as.vector(W), if (s == r) R[s, s]^rem else 0)
    i <- sample.int(length(wt), 1L, prob = wt)
    if (i > rem * (S - 1L)) break
    jj <- (i - 1L) %% rem; c <- cs[(i - 1L) %/% rem + 1L]
    done <- done + jj + 1L
    times <- c(times, tt[done]); states <- c(states, c); s <- c
  }
  list(times = times, states = states)
}

sample_interval <- function(info, k, r, t_start, ceB, lambda) {
  S <- length(lambda); n <- length(info$e)
  st <- integer(0); en <- numeric(0)
  anchors_s <- k; anchors_t <- t_start
  if (n > 0) {
    al <- matrix(0, n, S); v <- replace(numeric(S), k, 1)
    for (i in 1:n) { v <- (v %*% info$Ms[[i]]) * lambda; v <- v / sum(v); al[i, ] <- v }
    s <- integer(n); nxt <- r
    for (i in n:1) {
      s[i] <- sample.int(S, 1, prob = al[i, ] * info$Ms[[i + 1]][, nxt]); nxt <- s[i]
    }
    anchors_s <- c(k, s); anchors_t <- c(t_start, info$e)
  }
  anchors_s <- c(anchors_s, r)
  for (m in seq_along(info$gaps)) {
    if (info$gaps[m] <= 0) next
    a0 <- anchors_s[m]; b0 <- anchors_s[m + 1]
    br <- bridge_unif(a0, b0, info$gaps[m], ceB)
    st <- c(st, br$states); en <- c(en, anchors_t[m] + br$times)
  }
  list(states = st, times = en)
}

log_pp_lik_suffix <- function(Z, Y, lambda, b) {
  ent <- block_entries(Z); idx <- b:nrow(Z)
  N <- tabulate(findInterval(Y[Y >= ent[b]], ent), nbins = nrow(Z))[idx]
  s <- Z[idx, 1]
  sum(N * log(lambda[s])) - sum(lambda[s] * Z[idx, 2])
}

log_qwin <- function(b, L, p_full) {
  if (L == 1) return(if (b == 1) 0 else -Inf)
  if (b == 1) log(p_full + (1 - p_full) / L) else log((1 - p_full) / L)
}

make_proposal <- function(t0, b, logpi0, Y, TT, steps, lambda, Pt, a, logS) {
  S <- length(lambda); A <- make_generator(a, Pt); B <- A - diag(lambda, S)
  ceA <- unif_cache(A); ceB <- unif_cache(B)
  logPt <- log(Pt)
  g <- local_grid(t0, TT, steps)
  info <- interval_info(Y, g, ceB, lambda)
  ulen <- unique(round(g$len, 12))
  logPl <- lapply(ulen, function(l) log(expm_unif(ceA, l)))
  logE <- lapply(1:(g$J - 1), function(j)
    info[[j]]$logL - logPl[[match(round(g$len[j], 12), ulen)]])
  ds <- discretise_sojourn(logS, S, g$J, steps)
  fw <- hsmm_forward(ds$logd, ds$logD, logE, logpi0, logPt)
  draw <- function() {
    x <- hsmm_sample(fw, ds$logd, logE, logpi0, logPt)
    st <- x[1]; en <- t0
    for (j in 1:(g$J - 1)) {
      si <- sample_interval(info[[j]], x[j], x[j + 1], g$nodes[j], ceB, lambda)
      st <- c(st, si$states); en <- c(en, si$times)
    }
    list(suffix = make_path(st, en, TT), x = x)
  }
  log_q <- function(Zc) {
    xs <- skeleton_of(Zc, g, b)
    lL <- sum(vapply(1:(g$J - 1), function(j) info[[j]]$logL[xs[j], xs[j + 1]], 0))
    hsmm_logq(xs, fw, ds$logd, ds$logD, logE, logpi0, logPt) +
      log_markov_density(Zc, a, Pt, from = b) + log_pp_lik_suffix(Zc, Y, lambda, b) - lL
  }
  list(draw = draw, log_q = log_q, logZ = fw$logZ)
}

path_update <- function(Z, Y, TT, steps, lambda, Pt, a, logf, logS, pi0,
                        p_full = 1, force_accept = FALSE) {
  Z <- as_path(Z); L <- nrow(Z)
  b <- if (L == 1 || runif(1) < p_full) 1L else sample.int(L, 1)
  t0 <- block_entries(Z)[b]
  logpi0 <- if (b == 1) log(pi0) else log(Pt)[Z[b - 1, 1], ]
  prop <- make_proposal(t0, b, logpi0, Y, TT, steps, lambda, Pt, a, logS)
  dr <- prop$draw()
  Znew <- if (b == 1) dr$suffix else
    as_path(rbind(Z[1:(b - 1), , drop = FALSE], cbind(dr$suffix[, 1:2, drop = FALSE], 0)))
  log_target <- function(Zc) log_pp_lik(Zc, Y, lambda) + log_sm_density(Zc, logf, logS, Pt)
  log_rho <- (log_target(Znew) - log_target(Z)) + (prop$log_q(Z) - prop$log_q(Znew)) +
    (log_qwin(b, nrow(Znew), p_full) - log_qwin(b, L, p_full))
  if (is.nan(log_rho)) log_rho <- -Inf
  accepted <- force_accept || (log(runif(1)) < log_rho)
  list(Z = if (accepted) Znew else Z, accepted = accepted, b = b, skeleton = dr$x)
}

log_marglik_is <- function(Y, TT, steps, lambda, Pt, a, logf, logS, pi0, M = 50) {
  prop <- make_proposal(0, 1L, log(pi0), Y, TT, steps, lambda, Pt, a, logS)
  lw <- replicate(M, {
    Zm <- prop$draw()$suffix
    log_pp_lik(Zm, Y, lambda) + log(pi0[Zm[1, 1]]) +
      log_sm_density(Zm, logf, logS, Pt) - prop$log_q(Zm)
  })
  w <- exp(lw - max(lw)); h <- seq(1, M, by = 2)
  list(logml = lse(lw) - log(M), ess = sum(w)^2 / sum(w^2),
       v = if (M >= 2) (lse(lw[h]) - lse(lw[-h]))^2 / 4 else 0)
}
