sumlog<-function(x){ log(sum(exp(x))) }

ind_cond_lik <- function(data, lambda, log = TRUE) {
  out <- log_pp_lik(as_path(data$Z), data$Y, lambda)
  if (isFALSE(log)) out <- exp(out)
  out
}

ind_cond_lik_NH<-function(data,lambda,log=TRUE){
  Z<-data$Z
  y<-data$Y
  ind_lik<-0
  entry<-0
  for(z in 1:dim(Z)[1]){
    exit<-entry+Z[z,2]
    y_j<-y[which(y>entry&y<exit)]
    N_j<-length(y_j)
    if(N_j>0){
      ind_lik<-sum(ind_lik,sum(sapply(1:N_j,function(j) dNHpoisevent(y_j[j],lambda[Z[z,1],],log=TRUE))) - lambda_integral(lambda[Z[z,1],],entry,exit))
    }else{
      ind_lik<-sum(ind_lik,-lambda_integral(lambda[Z[z,1],],entry,exit))
    }
    entry<-exit
  }
  if(isFALSE(log)) ind_lik<-exp(ind_lik)
  return(ind_lik)
}

dNHpois <- function(x,lambda,t_start,t_end,log=FALSE){
  b0=lambda[1]
  b1=lambda[2]
  intensity <- function(x) exp(b0 + b1* x)
  integral_lambda <- integrate(intensity, t_start, t_end)$value
  out=x*log(integral_lambda)-integral_lambda-lfactorial(x)
  if(isFALSE(log)) out<-exp(out)
  return(out)
}

dNHpoisevent<-function(t,lambda, log=TRUE){
  if(t>0){
    b0=lambda[1]
    b1=lambda[2]
    out<-b0+b1*t
  }else{
    out<-0
  }
  if(isFALSE(log)) out=exp(out)
  return(out)
}

lambda_integral<-function(lambda,t_start,t_end,log=TRUE){
  b0=lambda[1]
  b1=lambda[2]
  intensity <- function(x) exp(b0 + b1* (x-t_start))
  return(integrate(intensity, 0, t_end-t_start)$value)
}

logsumexp <- function(a, b) {
  if (a == -Inf) return(b)
  if (b == -Inf) return(a)
  m <- max(a, b)
  return(m + log(exp(a - m) + exp(b - m)))
}

logsumexp_vec <- function(log_vals) {
  if (length(log_vals) == 0) return(-Inf)
  m <- max(log_vals)
  return(m + log(sum(exp(log_vals - m))))
}

logsumexp <- function(a, b) {
  if (a == -Inf) return(b)
  if (b == -Inf) return(a)
  m <- max(a, b)
  return(m + log(exp(a - m) + exp(b - m)))
}

logsumexp_vec <- function(log_vals) {
  if (length(log_vals) == 0) return(-Inf)
  m <- max(log_vals)
  return(m + log(sum(exp(log_vals - m))))
}

source("path_core.R")

embedded_matrix <- function(Pij, S) {
  Pij <- matrix(Pij, S, S - 1)
  Pt <- matrix(0, S, S)
  for (k in 1:S) Pt[k, -k] <- Pij[k, ]
  Pt
}

dSemiMarkov <- function(Y, shape, rate, pij, absorbing.state = 0, log = TRUE) {
  Z <- as_path(Y); S <- length(rate)
  out <- log_sm_density(Z,
    function(d, k) dgamma(d, shape[k], rate[k], log = TRUE),
    function(d, k) pgamma(d, shape[k], rate[k], lower.tail = FALSE, log.p = TRUE),
    embedded_matrix(pij, S))
  if (isTRUE(log)) out else exp(out)
}

dMarkov <- function(Y, b, pij, absorbing.state = 0, log = TRUE) {
  Z <- as_path(Y)
  out <- log_markov_density(Z, b, embedded_matrix(pij, length(b)))
  if (isTRUE(log)) out else exp(out)
}

SemiMarkovPathSampler <- function(iter, Pij, lambda, shape, rate, T.star, data,
                                  absorbing.state = 0, KnownEnd = TRUE, steps,
                                  p_full = 1) {
  S <- length(rate)
  if (absorbing.state %in% seq_len(S)) stop("absorbing states are not supported")
  a  <- rate / shape
  out <- path_update(
    Z = data$Z, Y = data$Y, TT = T.star, steps = steps, lambda = lambda,
    Pt = embedded_matrix(Pij, S), a = a,
    logf = function(d, k) dgamma(d, shape[k], rate[k], log = TRUE),
    logS = function(d, k) pgamma(d, shape[k], rate[k], lower.tail = FALSE, log.p = TRUE),
    pi0 = rep(1 / S, S), p_full = p_full, force_accept = FALSE)
  data$Z <- out$Z
  data$u <- out$skeleton
  data$accepted <- out$accepted
  data$window <- out$b
  data
}

marg_loglik_G <- function(data, Pij, lambda, shape, rate, T.star, steps, M = 50) {
  S <- length(rate); a <- rate / shape
  log_marglik_is(data$Y, T.star, steps, lambda, embedded_matrix(Pij, S), a,
    logf = function(d, k) dgamma(d, shape[k], rate[k], log = TRUE),
    logS = function(d, k) pgamma(d, shape[k], rate[k], lower.tail = FALSE, log.p = TRUE),
    pi0 = rep(1 / S, S), M = M)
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
