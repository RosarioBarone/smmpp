ln_mean <- function(mu, sigma2) exp(mu + sigma2/2)

f_LN <- function(d, mu, sigma2, log = FALSE) {
  dlnorm(d, meanlog = mu, sdlog = sqrt(sigma2), log = log)
}

S_LN <- function(d, mu, sigma2) {
  plnorm(d, meanlog = mu, sdlog = sqrt(sigma2), lower.tail = FALSE)
}

d_k_LN <- function(delta, mu, sigma2, Delta) {
  if (delta <= 0) return(0)
  sdlog <- sqrt(sigma2)
  hi <- plnorm(delta * Delta,       meanlog = mu, sdlog = sdlog)
  lo <- if (delta == 1) 0 else plnorm((delta - 1) * Delta, meanlog = mu, sdlog = sdlog)
  out <- hi - lo
  if (is.na(out) || out < 0) return(0)
  out
}

D_k_LN <- function(delta, mu, sigma2, Delta) {
  if (delta <= 1) return(1)
  sdlog <- sqrt(sigma2)
  out <- plnorm((delta - 1) * Delta, meanlog = mu, sdlog = sdlog, lower.tail = FALSE)
  if (is.na(out) || out < 0) return(0)
  out
}

source("path_core.R")

.mu_vec <- function(x_i, gamma) as.numeric(gamma %*% x_i)

bridge_rate_LN <- function(gamma, sigma2, x_i) {
  mu <- .mu_vec(x_i, gamma)
  exp(-(mu + sigma2/2))
}

ind_cond_lik_LN <- function(data, lambda, log = TRUE) {
  out <- log_pp_lik(as_path(data$Z), data$Y, lambda)
  if (isFALSE(log)) out <- exp(out)
  out
}

embedded_matrix <- function(Pij, S) {
  Pij <- matrix(Pij, S, S - 1)
  Pt <- matrix(0, S, S)
  for (k in 1:S) Pt[k, -k] <- Pij[k, ]
  Pt
}

dLogNormSM <- function(Y, gamma, sigma2, x_i, pij, absorbing.state = 0, log = TRUE) {
  mu <- .mu_vec(x_i, gamma); sd <- sqrt(sigma2)
  out <- log_sm_density(as_path(Y),
    function(d, k) dlnorm(d, mu[k], sd[k], log = TRUE),
    function(d, k) plnorm(d, mu[k], sd[k], lower.tail = FALSE, log.p = TRUE),
    embedded_matrix(pij, length(sigma2)))
  if (isTRUE(log)) out else exp(out)
}

dMarkov <- function(Y, b, pij, absorbing.state = 0, log = TRUE) {
  out <- log_markov_density(as_path(Y), b, embedded_matrix(pij, length(b)))
  if (isTRUE(log)) out else exp(out)
}

SemiMarkovPathSampler_LN <- function(iter, Pij, lambda, gamma, sigma2,
                                     T.star, data, absorbing.state = 0,
                                     KnownEnd = TRUE, steps, p_full = 1) {
  S <- length(sigma2)
  if (absorbing.state %in% seq_len(S)) stop("absorbing states are not supported")
  mu <- .mu_vec(data$x, gamma); sd <- sqrt(sigma2)
  a  <- bridge_rate_LN(gamma, sigma2, data$x)
  out <- path_update(
    Z = data$Z, Y = data$Y, TT = T.star, steps = steps, lambda = lambda,
    Pt = embedded_matrix(Pij, S), a = a,
    logf = function(d, k) dlnorm(d, mu[k], sd[k], log = TRUE),
    logS = function(d, k) plnorm(d, mu[k], sd[k], lower.tail = FALSE, log.p = TRUE),
    pi0 = rep(1 / S, S), p_full = p_full, force_accept = FALSE)
  data$Z <- out$Z
  data$u <- out$skeleton
  data$accepted <- out$accepted
  data$window <- out$b
  data
}

marg_loglik_LN <- function(data, Pij, lambda, gamma, sigma2, T.star, steps, M = 50) {
  S <- length(sigma2); mu <- .mu_vec(data$x, gamma); sd <- sqrt(sigma2)
  log_marglik_is(data$Y, T.star, steps, lambda, embedded_matrix(Pij, S),
    bridge_rate_LN(gamma, sigma2, data$x),
    logf = function(d, k) dlnorm(d, mu[k], sd[k], log = TRUE),
    logS = function(d, k) plnorm(d, mu[k], sd[k], lower.tail = FALSE, log.p = TRUE),
    pi0 = rep(1 / S, S), M = M)
}

collect_sojourns <- function(data, S, absorbing.state = 0) {
  comp <- vector("list", S)
  Xc   <- vector("list", S)
  cens <- vector("list", S)
  Xcen <- vector("list", S)
  for (i in seq_along(data)) {
    Z <- data[[i]]$Z; xi <- data[[i]]$x
    if (is.null(dim(Z))) Z <- matrix(Z, ncol = length(Z))
    nb <- nrow(Z)
    for (b in seq_len(nb)) {
      k <- Z[b, 1]; dur <- Z[b, 2]
      if (k == absorbing.state) next
      is_last <- (b == nb)
      cens_flag <- if (ncol(Z) >= 3) Z[b, 3] == 1 else is_last
      if (cens_flag && is.finite(dur)) {
        cens[[k]] <- c(cens[[k]], dur)
        Xcen[[k]] <- rbind(Xcen[[k]], xi)
      } else if (is.finite(dur)) {
        comp[[k]] <- c(comp[[k]], log(dur))
        Xc[[k]]   <- rbind(Xc[[k]], xi)
      }
    }
  }
  list(comp = comp, Xc = Xc, cens = cens, Xcen = Xcen)
}

rtrunc_lognorm_logd <- function(mu, sigma2, c_i) {
  sd <- sqrt(sigma2); a <- (log(c_i) - mu) / sd
  lt <- pnorm(a, lower.tail = FALSE, log.p = TRUE)
  z <- qnorm(log(runif(1)) + lt, lower.tail = FALSE, log.p = TRUE)
  if (!is.finite(z) || z < a) z <- a
  mu + sd * z
}

update_lognormal_params <- function(data, S, gamma, sigma2,
                                     m0, V0, a0, b0, absorbing.state = 0) {
  sj <- collect_sojourns(data, S, absorbing.state)
  p  <- ncol(gamma)
  gamma_new  <- gamma
  sigma2_new <- sigma2
  for (k in 1:S) {
    if (k == absorbing.state) next
    Dk <- sj$comp[[k]]; Xk <- sj$Xc[[k]]
    if (!is.null(sj$cens[[k]]) && length(sj$cens[[k]]) > 0) {
      for (j in seq_along(sj$cens[[k]])) {
        xij <- sj$Xcen[[k]][j, ]
        mu_ij <- sum(xij * gamma_new[k, ])
        logd_aug <- rtrunc_lognorm_logd(mu_ij, sigma2_new[k], sj$cens[[k]][j])
        Dk <- c(Dk, logd_aug)
        Xk <- rbind(Xk, xij)
      }
    }
    if (is.null(Dk) || length(Dk) == 0) next
    Xk <- matrix(Xk, ncol = p)
    V0k_inv <- solve(V0[[k]])
    Vk <- solve(V0k_inv + (t(Xk) %*% Xk) / sigma2_new[k])
    mk <- Vk %*% (V0k_inv %*% m0[[k]] + (t(Xk) %*% Dk) / sigma2_new[k])
    gamma_new[k, ] <- as.numeric(mk + t(chol(Vk)) %*% rnorm(p))
    resid <- Dk - Xk %*% gamma_new[k, ]
    a_post <- a0[k] + length(Dk) / 2
    b_post <- b0[k] + 0.5 * sum(resid^2)
    sigma2_new[k] <- 1 / rgamma(1, shape = a_post, rate = b_post)
  }
  list(gamma = gamma_new, sigma2 = sigma2_new)
}

Homogeneous_Poisson_loglikelihood <- function(lambda, q, T) {
  n <- length(q)
  log_likelihood <- sum(q * log(lambda) - lfactorial(q)) - n * lambda * T
  return(log_likelihood)
}

permute <- function(items){
  n <- length(items)
  if (n == 0) {
    return(list())
  } else if (n == 1) {
    return(list(items))
  } else {
    result <- list()
    for (i in seq_along(items)) {
      item <- items[i]
      remaining_items <- items[-i]
      sub_permutations <- permute(remaining_items)
      for (j in seq_along(sub_permutations)) {
        sub_permutation <- sub_permutations[[j]]
        permutation <- c(item, sub_permutation)
        result <- append(result, list(permutation))
      }
    }
    return(result)
  }
}
