
# Utility functions for stable log-scale calculations
#with this function truncation normalising constants can be computed on the log scale without underflow or cancellation
.log1mexp <- function(x) {
  stopifnot(all(x <= 0))
  ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
}

#subtracts two probabilities in the log scale
.log_diff <- function(log_x, log_y) {
  result <- log_x + .log1mexp(log_y - log_x)
  result[is.infinite(log_x) & log_x == -Inf] <- -Inf
  result
}

# Adds two log-scale numbers.
.log_sum <- function(x, y) {
  ma <- pmax(x, y)
  result <- ma + log1p(exp(pmin(x, y) - ma))
  result[is.infinite(ma) & ma == -Inf] <- -Inf
  result
}

#a helper function just return a big penalty instead of -Inf so optim doesn't crash.
.safe_negloglik <- function(loglik) {
  if (any(!is.finite(loglik))) 1e10 else -sum(loglik)
}

#length argument check and warns if an argument isn't length of 1.
.check_len <- function(val, nm, len) {
  if (length(val) != 1L && length(val) != len)
    warning("'", nm, "' length (", length(val), ") not equal to 1 or ", len,
            ", recycling may occur", call. = FALSE)
}

#input validation

#basic check on the truncation bounds(a,b) 
.check_truncpois_bounds <- function(a, b) {
  if (!is.numeric(a) || any(a < 0))
    stop("'a' must be a non-negative number", call. = FALSE)
  if (!is.numeric(b) || any(b <= 0))
    stop("'b' must be a positive number", call. = FALSE)
  if (any(a >= b)) 
    stop("Lower bound 'a' must be smaller than 'b'", call. = FALSE)
  invisible(NULL)
}

#basic check on the lambda value 
.check_lambda <- function(lambda) {
  if (!is.numeric(lambda) || any(lambda <= 0))
    stop("'lambda' must be a positive number", call. = FALSE)
  invisible(NULL)
}

#Truncated Poisson
#Log of the normalizing constant for the truncated Poisson: P(a < X <= b) on the log scale.
# This is what we divide the ordinary Poisson pmf by to get the truncated pmf.
.log_denom_truncpois <- function(a, b, lambda) {
  .log_diff(stats::ppois(b, lambda, log.p = TRUE, lower.tail = TRUE),
            stats::ppois(a, lambda, log.p = TRUE, lower.tail = TRUE))
}
.gumbel_max <- function(lprobs, n = 1) {
  gumbel <- matrix(log(stats::rexp(n * length(lprobs), 1)), nrow = n)
  lprobs <- sweep(-gumbel, 2, lprobs, FUN = "+", check.margin = FALSE)
  max.col(lprobs, ties.method = "first")
}




#probability mass function 
#Density (pmf) of the Poisson distribution truncated to the interval (a, b].
dtruncpois <- function(x, lambda, a = 0L, b = Inf, log = FALSE) {
  .check_truncpois_bounds(a, b)
  .check_lambda(lambda)
  if (!is.numeric(x))
    stop("'x' must be numeric", call. = FALSE)
  if (!is.logical(log) || length(log) != 1L)
    stop("'log' must be a single logical", call. = FALSE)
  
  len <- length(x)
  .check_len(lambda, "lambda", len)
  .check_len(a, "a", len)
  .check_len(b, "b", len)
  
  a <- rep(a, length.out = len)
  b <- rep(b, length.out = len)
  lambda <- rep(lambda, length.out = len)
  a_adj <- a - 1L
  log_denom <- .log_denom_truncpois(a_adj, b, lambda)
  dens <- rep(-Inf, len)
  valid <- x > a_adj & x <= b & x == floor(x)
  dens[valid] <- stats::dpois(x[valid], lambda[valid], log = TRUE) - log_denom[valid]
  if (log) dens else exp(dens)
}

#quantile function for the truncated Poisson
qtruncpois <- function(p, lambda, a = 0L, b = Inf,
                       lower.tail = TRUE, log.p = FALSE) {
  .check_truncpois_bounds(a, b); 
  .check_lambda(lambda)
  len <- length(p)
  .check_len(lambda, "lambda", len)
  .check_len(a, "a", len)
  .check_len(b, "b", len)
  
  a <- rep(a, length.out = len)
  b <- rep(b, length.out = len)
  lambda <- rep(lambda, length.out = len)
  
  if (log.p) {
    p <- if (lower.tail) p else .log1mexp(p)
    if (any(p > 0))
      stop("'p' must be <= 0 when 'log.p' is TRUE", call. = FALSE)
  } else {
    if (any(p < 0) || any(p > 1))
      stop("'p' must be in the range [0, 1] when 'log.p' is FALSE", call. = FALSE)
    p <- if (lower.tail) log(p) else log1p(-p)
  }
a_adj <- a - 1L
pa <- stats::ppois(a_adj, lambda, lower.tail = TRUE, log.p = TRUE)
pb <- stats::ppois(b,     lambda, lower.tail = TRUE, log.p = TRUE)
p_adj <- .log_sum(pa + .log1mexp(p), p + pb)
stats::qpois(p_adj, lambda, lower.tail = TRUE, log.p = TRUE)
}

#random number generation
#Random draws from the truncated Poisson. Three interchangeable methods:
  #   inversion - draw a uniform, invert through qtruncpois
  #   bounded   - draw directly from the truncated CDF's range
  #   direct    - enumerate the (finite) support and sample from it with the Gumbel-max trick
rtruncpois <- function(n, lambda, a = 0L, b = Inf,
                       method = c("direct","inversion","bounded")) {
  .check_truncpois_bounds(a, b)
  .check_lambda(lambda)
  if (!is.numeric(n) || length(n) != 1L || n < 0L || n != floor(n))
    stop("'n' must be a single non-negative integer", call. = FALSE)
  if (length(lambda) != 1L)
    stop("'lambda' must be a single value", call. = FALSE)
  if (length(a) != 1L)
    stop("'a' must be a single value", call. = FALSE)
  if (length(b) != 1L)
    stop("'b' must be a single value", call. = FALSE)
  if (!is.character(method))
    stop("'method' must be a single character string", call. = FALSE)
  method <- match.arg(method)
  switch(method,
         
         inversion = {
           x <- qtruncpois(-stats::rexp(n, rate = 1), lambda, a, b,
                           lower.tail = TRUE, log.p = TRUE)
         },
         
         bounded = {
           log_cdf_lower <- stats::ppois(a - 1L, lambda, lower.tail = TRUE, log.p = TRUE)
           log_cdf_upper <- stats::ppois(b,      lambda, lower.tail = TRUE, log.p = TRUE)
           if (is.finite(log_cdf_lower)) {
             log_u <- log_cdf_lower + log1p(expm1(log_cdf_upper - log_cdf_lower) * stats::runif(n))
           } else {
             log_u <- log_cdf_upper + log(stats::runif(n))
           }
           x <- stats::qpois(log_u, lambda, lower.tail = TRUE, log.p = TRUE)
         },
         
         
         direct = {
           lower_support <- stats::qpois(.Machine$double.eps, lambda, lower.tail = TRUE)
           upper_support <- stats::qpois(.Machine$double.eps, lambda, lower.tail = FALSE)
           lower_bound   <- max(a, lower_support)
           upper_bound   <- min(b, upper_support)
           if (!is.finite(lower_bound) || !is.finite(upper_bound)) {
             stop("Infinite support: try another 'method'", call. = FALSE)
           }
           support   <- seq(ceiling(lower_bound), floor(upper_bound), by = 1L)
           log_probs <- dtruncpois(support, lambda, a, b, log = TRUE)
           x         <- support[.gumbel_max(log_probs, n)]
         }
  )
  return(x)
}

#generate count data from the truncated Poisson regression.
rtruncpois_reg <- function(n, beta, X, a, b) {
  lambda <- as.numeric(exp(X %*% beta))
  sapply(lambda, function(l) rtruncpois(1, l, a, b))
}

# Same idea as .log_denom_truncpois but for the negative binomial.
.log_denom_truncnb <- function(a, b, mu, size) {
  .log_diff(stats::pnbinom(b, size = size, mu = mu, log.p = TRUE, lower.tail = TRUE),
            stats::pnbinom(a, size = size, mu = mu, log.p = TRUE, lower.tail = TRUE))
}
#density of the truncated negative binomial
dtruncnb <- function(x, mu, size, a = 0L, b = Inf, log = FALSE) {
  len <- length(x)
  mu <- rep(mu, length.out = len); size <- rep(size, length.out = len)
  a  <- rep(a,  length.out = len); b    <- rep(b,    length.out = len)
  a_adj <- a - 1L
  log_denom <- .log_denom_truncnb(a_adj, b, mu, size)
  dens <- rep(-Inf, len)
  valid <- x > a_adj & x <= b & x == floor(x)
  dens[valid] <- stats::dnbinom(x[valid], size = size[valid], mu = mu[valid], log = TRUE) - log_denom[valid]
  if (log) dens else exp(dens)
}
#Random draw from truncated nb
rtruncnb <- function(n, mu, size, a = 1, b = Inf) {
  qhi <- if (is.finite(b)) b else stats::qnbinom(1 - 1e-12, size = size, mu = mu)
  support <- seq.int(max(a, 1L), max(a, floor(qhi)))
  prob <- dtruncnb(support, mu = mu, size = size, a = a, b = b, log = TRUE)
  support[.gumbel_max(prob, n)]
}

rtruncnb_reg <- function(n, beta, X, size, a, b) {
  mu <- as.numeric(exp(X %*% beta))
  sapply(mu, function(m) rtruncnb(1, mu = m, size = size, a = a, b = b))
}

#Negative log-likelihood for a Poisson model
negloglike_pois <- function(param, dat, ...) {
  loglik <- dpois(dat, lambda = param, log = TRUE)
  .safe_negloglik(loglik)
}

#Negative log-likelihood for a truncated Poisson model
negloglike_truncpois <- function(param, dat, a, b, ...) {
  loglik <- dtruncpois(dat, lambda = param, a = a, b = b, log = TRUE)
  .safe_negloglik(loglik)
}

#Negative log-likelihood for a Poisson regression model

negloglike_pois_reg <- function(beta, X, y, ...) {
  lambda <- as.numeric(exp(X %*% beta))
  if (any(!is.finite(lambda)) || any(lambda <= 0)) return(1e10)
  loglik <- dpois(y, lambda, log = TRUE)
  .safe_negloglik(loglik)
}
#Negative log-likelihood for a truncated Poisson regression model
negloglike_truncpois_reg <- function(beta, X, y, a, b, ...) {
  lambda <- as.numeric(exp(X %*% beta))
  if (any(!is.finite(lambda)) || any(lambda <= 0)) return(1e10)
  loglik <- dtruncpois(y, lambda = lambda, a = a, b = b, log = TRUE)
  .safe_negloglik(loglik)
}

#Negative log-likelihood for truncated NB regression.
negloglike_truncnb_reg <- function(param, X, y, a, b, ...) {
  k <- ncol(X); beta <- param[1:k]; size <- exp(param[k + 1])
  mu <- as.numeric(exp(X %*% beta))
  if (any(!is.finite(mu)) || any(mu <= 0) || !is.finite(size) || size <= 0) return(1e10)
  loglik <- dtruncnb(y, mu = mu, size = size, a = a, b = b, log = TRUE)
  .safe_negloglik(loglik)
}
#Negative log-likelihood for the untruncated NB regression.
negloglike_nb_reg <- function(param, X, y, ...) {
  k <- ncol(X); beta <- param[1:k]; size <- exp(param[k + 1])
  mu <- as.numeric(exp(X %*% beta))
  if (any(!is.finite(mu)) || any(mu <= 0) || !is.finite(size) || size <= 0) return(1e10)
  loglik <- dnbinom(y, size = size, mu = mu, log = TRUE)
  .safe_negloglik(loglik)
}


#model estimation single wrapper function

#one wrapper around the optim() for all the four models .check the methods and assign respective negloglikelihood functions and initial parameters to them.
fit_pois <- function(y, X = NULL, a = 1, b = Inf,
                     method = c("pois","truncpois","pois_reg","truncpois_reg")) {
  method <- match.arg(method)
  if (method %in% c("truncpois","truncpois_reg")) {
    if (any(y < a)) { if (!is.null(X)) X <- X[y >= a,,drop=FALSE]; y <- y[y >= a] }
    if (any(y > b)) { if (!is.null(X)) X <- X[y <= b,,drop=FALSE]; y <- y[y <= b] }
  }
  if (method %in% c("pois","truncpois")) {
    par_init <- mean(y);
    lower <- .Machine$double.xmin;
    upper <- 5 * mean(y)
  } else {
    par_init <- c(mean(y), rep(0, ncol(X) - 1));
    lower <- rep(-20, ncol(X)); 
    upper <- rep(20, ncol(X))
  }
  fn <- switch(method, pois = negloglike_pois, truncpois = negloglike_truncpois,
               pois_reg = negloglike_pois_reg, truncpois_reg = negloglike_truncpois_reg)
  args <- list(par = par_init, fn = fn, method = "L-BFGS-B",
               lower = lower, upper = upper, hessian = TRUE)
  if (method == "pois")              { args$dat <- y }
  else if (method == "truncpois")    { args$dat <- y; args$a <- a; args$b <- b }
  else if (method == "pois_reg")     { args$y <- y; args$X <- X }
  else if (method == "truncpois_reg"){ args$y <- y; args$X <- X; args$a <- a; args$b <- b }
  do.call(optim, args)
}



# Fits the truncated NB regression by optimizing [beta, log(size)] jointly, then unpacks fit$beta and fit$size for future use.
fit_truncnb_reg <- function(y, X, a = 1, b = Inf) {
  if (any(y < a)) { if( !is.null(X)) X <- X[y >= a,,drop=FALSE]; y <- y[y >= a] }
  if (any(y > b)) { if (!is.null(X)) X <- X[y <= b,,drop=FALSE]; y <- y[y <= b] }
  k <- ncol(X)
  par_init <- c(mean(y), rep(0, k - 1), 1)   
  fit <- optim(par = par_init, fn = negloglike_truncnb_reg, X = X, y = y, a = a, b = b,
               method = "L-BFGS-B", lower = c(rep(-20, k), 0), upper = c(rep(20, k), 10), hessian = TRUE)
  fit$beta <- fit$par[1:k]; fit$size <- exp(fit$par[k + 1]); fit
}

RMSE <- function(x, y) sqrt(mean((x - y)^2))



# Fits the  NB regression by optimizing [beta, log(size)] jointly, then we find fit$beta and fit$size values.
fit_nb_reg <- function(y, X) {
  k <- ncol(X)
  par_init <- c(mean(y), rep(0, k - 1), 1)  
  fit <- optim(par = par_init, fn = negloglike_nb_reg, X = X, y = y,
               method = "L-BFGS-B", lower = c(rep(-20, k), 0), upper = c(rep(20, k), 10),
               hessian = TRUE)
  fit$beta <- fit$par[1:k]
  fit$size <- exp(fit$par[k + 1])
  fit
}

# Table 1: scalar Poisson vs truncated Poisson 
# For every combination of sample size, lambda, and data-generating process, fit both models and record the average estimation error.


if (file.exists("Rdata/sim_tab1.Rda")) {
  load("Rdata/sim_tab1.Rda")
} else {
  set.seed(123)
  tab_1 <- expand.grid(model = c("Poisson", "Truncated Poisson"),
                       n = c(100, 250, 500),
                       lambda = c(1, 5, 10),
                       prop_zero = 
                         0,
                       DGP = c("Poisson", "Truncated Poisson"), 
                       estimate = 0,
                       error = 0)
  tab_1 <- tab_1[,c(2:5, 1, 6:7)]
  tab_1
  
  
  
  tab_1 <- as.data.frame(tab_1)
  R <- 10
  
  for(i in 1:nrow(tab_1)) {
    n      <- tab_1[i,"n"]
    lambda <- tab_1[i,"lambda"]
    DGP    <- as.character(tab_1[i,"DGP"])
    model  <- as.character(tab_1[i,"model"])
    a <- 1
    b <- Inf
    
    prop_zeros <- numeric(R)
    estimates  <- numeric(R)
    errors     <- numeric(R)
    
    for(r in 1:R) {  
      
      message("Table 1 | row", i, "of", nrow(tab_1),
          "| rep", r, "of", R,
          "| total run", (i-1)*R + r, "of", nrow(tab_1)*R, "\n")
      
      if(DGP == "Poisson") {
        y <- rpois(n, lambda=lambda)
      } else {
        y <- rtruncpois(n, lambda=lambda, a=a, b=b)
      }
      
      prop_zeros[r] <- mean(y == 0) 
      if(model == "Poisson") {
        fit <- try(fit_pois(y, a=0, b=b, method="pois"), silent=TRUE)
      } else {
        fit <- try(fit_pois(y, a=a, b=b, method="truncpois"), silent=TRUE)
      }
      
      if(inherits(fit, "try-error")) {
        message("optim was unable to estimate the parameters\n")
        estimates[r] <- NA
        errors[r]    <- NA
      } else {
        estimates[r] <- fit$par
        if (model == "Poisson") {
          
          y_nz_r  <- y[y > 0]
          fit_nz  <- fit_pois(y_nz_r, a=0, b=Inf, method="pois")
          errors[r] <- abs(lambda - fit_nz$par)
        } else {
          
          errors[r] <- abs(lambda - fit$par)
        }
      } 
    }
    # average the replications for this design cell
    tab_1[i,"prop_zero"] <- round(mean(prop_zeros, na.rm=TRUE), 3)
    tab_1[i,"estimate"]  <- round(mean(estimates,  na.rm=TRUE), 3)
    tab_1[i,"error"]     <- round(mean(errors,     na.rm=TRUE), 3)
  }
  
  
  RMSE <- function(x, y) sqrt(mean((x - y)^2)) 
  
  
  save(tab_1, file = "Rdata/sim_tab1.Rda")
}

# Table 2:  Poisson regression vs truncated Poisson regression
# For every combination of sample size, lambda, and regression data-generating process, fit both models and record the average estimation error.


if (file.exists("Rdata/sim_tab2.Rda")) {
  load("Rdata/sim_tab2.Rda")
} else {
  
  tab_2 <- expand.grid(model = c("Poisson Regression", "Truncated Poisson Regression"),
                       n = c(100, 250, 500),
                       p = c(1, 2, 5, 10),
                       
                       prop_zero = 0,
                       DGP = c("Poisson Regression", "Truncated Poisson Regression"),
                       RMSE = 0)
  tab_2 <- tab_2[,c(2:5, 1, 6)]
  tab_2
  tab_2 <- as.data.frame(tab_2)
  
  R <- 10
  
  for(i in 1:nrow(tab_2)) {
    n     <- tab_2[i,"n"]
    p     <- tab_2[i,"p"]
    DGP   <- as.character(tab_2[i,"DGP"])
    model <- as.character(tab_2[i,"model"])
    a <- 1
    b <- Inf
    
    
    prop_zeros <- numeric(R)
    rmses      <- numeric(R)
    
    for(r in 1:R) {  
      
      message("Table 2 | row", i, "of", nrow(tab_2),
          "| rep", r, "of", R,
          "| total run", (i-1)*R + r, "of", nrow(tab_2)*R, "\n")
      
      
      beta <- c(0.5, runif(p, -1, 1)/sqrt(p))
      
      Sigma <- matrix(0.3, p, p)
      diag(Sigma) <- 1
      x <- MASS::mvrnorm(n, rep(0, p), Sigma)
      X <- cbind(1, x)
      
      if (DGP == "Poisson Regression") {
        y <- rpois(n, lambda=exp(X %*% beta))
      } else {
        y <- rtruncpois_reg(n, beta, X, a=a, b=b)
      }
      
      prop_zeros[r] <- mean(y == 0)  
      
      if (model == "Poisson Regression") {
        fit <- try(fit_pois(y=y, X=X, method="pois_reg"), silent=TRUE)
      } else {
        fit <- try(fit_pois(y=y, X=X, a=a, b=b, method="truncpois_reg"), silent=TRUE)
      }
      
      if(inherits(fit, "try-error")) {
        message("optim was unable to estimate the parameters\n")
        rmses[r] <- NA                      
      } else {
        if (model == "Poisson Regression") {
          
          y_nz_r  <- y[y > 0]
          X_nz_r  <- X[y > 0, , drop=FALSE]
          fit_nz  <- fit_pois(y=y_nz_r, X=X_nz_r, method="pois_reg")
          rmses[r] <- RMSE(beta, fit_nz$par)
        } else {
          
          rmses[r] <- RMSE(beta, fit$par)
        }    
      }
      
    }  
    
    # 
    tab_2[i,"prop_zero"] <- round(mean(prop_zeros, na.rm=TRUE), 3)
    tab_2[i,"RMSE"]      <- round(mean(rmses,      na.rm=TRUE), 3)
  }
  
  
  save(tab_2, file = "Rdata/sim_tab2.Rda")
}
library(xtable)
xtable(tab_1)
xtable(tab_2)




#Table 3 regression simulation with ZTNB added

if (file.exists("Rdata/sim_tab2a.Rda")) {
  load("Rdata/sim_tab2a.Rda")
} else {
  
  
  set.seed(123)
  tab_2a <- expand.grid(model = c("Poisson Regression", "Truncated Poisson Regression",
                                  "NB Regression", "Truncated NB Regression"),
                        n = c(100, 250, 500),
                        p = c(1, 2, 5, 10),
                        prop_zero = 0,
                        DGP = c("Poisson Regression", "Truncated Poisson Regression"),
                        RMSE = 0)
  tab_2a <- tab_2a[, c(2:5, 1, 6)]
  tab_2a <- as.data.frame(tab_2a)
  R <- 10
  
  for (i in 1:nrow(tab_2a)) {
    n     <- tab_2a[i, "n"]
    p     <- tab_2a[i, "p"]
    DGP   <- as.character(tab_2a[i, "DGP"])
    model <- as.character(tab_2a[i, "model"])
    a <- 1; b <- Inf
    
    prop_zeros <- numeric(R)
    rmses      <- numeric(R)
    
    for (r in 1:R) {
      message("Table 2a | row", i, "of", nrow(tab_2a),
          "| rep", r, "of", R,
          "| total run", (i - 1) * R + r, "of", nrow(tab_2a) * R, "\n")
      
      beta  <- c(0.5, runif(p, -1, 1) / sqrt(p))
      Sigma <- matrix(0.3, p, p); diag(Sigma) <- 1
      x <- MASS::mvrnorm(n, rep(0, p), Sigma)
      X <- cbind(1, x)
      
      if (DGP == "Poisson Regression") {
        y <- rpois(n, lambda = exp(X %*% beta))
      } else {
        y <- rtruncpois_reg(n, beta, X, a = a, b = b)
      }
      prop_zeros[r] <- mean(y == 0)
      
      if (model == "Poisson Regression") {
        fit <- try(fit_pois(y = y, X = X, method = "pois_reg"), silent = TRUE)
      } else if (model == "Truncated Poisson Regression") {
        fit <- try(fit_pois(y = y, X = X, a = a, b = b, method = "truncpois_reg"), silent = TRUE)
      } else if (model == "NB Regression") {
        fit <- try(fit_nb_reg(y = y, X = X), silent = TRUE)
      } else {
        fit <- try(fit_truncnb_reg(y = y, X = X, a = a, b = b), silent = TRUE)
      }
      
      if (inherits(fit, "try-error")) {
        rmses[r] <- NA
      } else if (model == "Poisson Regression") {
        y_nz_r <- y[y > 0]; X_nz_r <- X[y > 0, , drop = FALSE]
        fit_nz <- try(fit_pois(y = y_nz_r, X = X_nz_r, method = "pois_reg"), silent = TRUE)
        rmses[r] <- if (inherits(fit_nz, "try-error")) NA else RMSE(beta, fit_nz$par)
      } else if (model == "Truncated Poisson Regression") {
        rmses[r] <- RMSE(beta, fit$par)
      } else {
        rmses[r] <- RMSE(beta, fit$beta)    
      }
    }
    
    tab_2a[i, "prop_zero"] <- round(mean(prop_zeros, na.rm = TRUE), 3)
    tab_2a[i, "RMSE"]      <- round(mean(rmses,      na.rm = TRUE), 3)
  }
  
  
  
  save(tab_2a, file = "Rdata/sim_tab2a.Rda")
}


tab_2a


#Table 4 :data generated from NB; fit Trunc Poisson, NB, Trunc NB



if (file.exists("Rdata/sim_tab3.Rda")) {
  load("Rdata/sim_tab3.Rda")
} else {
  set.seed(123)
  size_true <- 2
  tab_3 <- expand.grid(model = c("Truncated Poisson Regression",
                                 "NB Regression", "Truncated NB Regression"),
                       n = c(100, 250, 500),
                       p = c(1, 2, 5),
                       RMSE = 0,
                       mean_size = 0)
  tab_3 <- tab_3[, c(2:3, 1, 4:5)]
  tab_3 <- as.data.frame(tab_3)
  R <- 10
  
  for (i in 1:nrow(tab_3)) {
    n     <- tab_3[i, "n"]
    p     <- tab_3[i, "p"]
    model <- as.character(tab_3[i, "model"])
    a <- 1; b <- Inf
    
    rmses <- numeric(R)
    sizes <- numeric(R)
    
    for (r in 1:R) {
      message("Table 3b | row", i, "of", nrow(tab_3),
          "| rep", r, "of", R,
          "| total run", (i - 1) * R + r, "of", nrow(tab_3) * R, "\n")
      
      beta  <- c(0.5, runif(p, -1, 1) / sqrt(p))
      Sigma <- matrix(0.3, p, p); diag(Sigma) <- 1
      x <- MASS::mvrnorm(n, rep(0, p), Sigma)
      X <- cbind(1, x)
      
      y <- rtruncnb_reg(n, beta, X, size = size_true, a = a, b = b)
      
      if (model == "Truncated Poisson Regression") {
        fit <- try(fit_pois(y = y, X = X, a = a, b = b, method = "truncpois_reg"), silent = TRUE)
        if (inherits(fit, "try-error")) { rmses[r] <- NA; sizes[r] <- NA }
        else { rmses[r] <- RMSE(beta, fit$par); sizes[r] <- NA }
      } else if (model == "NB Regression") {
        fit <- try(fit_nb_reg(y = y, X = X), silent = TRUE)
        if (inherits(fit, "try-error")) { rmses[r] <- NA; sizes[r] <- NA }
        else { rmses[r] <- RMSE(beta, fit$beta); sizes[r] <- fit$size }
      } else {
        fit <- try(fit_truncnb_reg(y = y, X = X, a = a, b = b), silent = TRUE)
        if (inherits(fit, "try-error")) { rmses[r] <- NA; sizes[r] <- NA }
        else { rmses[r] <- RMSE(beta, fit$beta); sizes[r] <- fit$size }
      }
    }
    
    tab_3[i, "RMSE"]      <- round(mean(rmses, na.rm = TRUE), 3)
    tab_3[i, "mean_size"] <- round(mean(sizes, na.rm = TRUE), 3)
    
    
  }
  save(tab_3, file = "Rdata/sim_tab3.Rda")
}


tab_3


xtable(tab_2a)
xtable(tab_3)






# From AER package we get the RecreationDemand dataset which is used below.
#install.packages("AER")
library(AER)



data("RecreationDemand")  # load it into the environment


#raw data of the RecreationDemand

head(RecreationDemand)
str(RecreationDemand)
summary(RecreationDemand)

# distribution of the response - how many trips did each household take

table(RecreationDemand$trips)

#DATASET SUMMARY 

n         <- nrow(RecreationDemand) # total number of households
n_zero    <- sum(RecreationDemand$trips == 0) # total number of households who took zero trips
n_nonzero <- n - n_zero # households that took at least one trip


#n total:         
n
#n zeros:         
n_zero
#n non-zero:       
n_nonzero
#Response variable: trips

#Number of covariates:
ncol(RecreationDemand)-1



#reference table describing what each covariate in the dataset means.
covariate_table <- data.frame(
  Covariate = c("quality", "ski", "income",
                "userfee", "costC", "costS", "costT"),
  
  Type = c("Continuous",
           "Categorical (yes/no)",
           "Continuous",
           "Categorical (yes/no)",
           "Continuous",
           "Continuous",
           "Continuous"),
  
  Description = c(
    "Quality of recreational site",
    "Whether respondent skied",
    "Household income",
    "Whether user fee paid",
    "Travel cost to current site",
    "Travel cost to substitute site",
    "Travel time cost"
  )
)

covariate_table

y <- RecreationDemand$trips


trips_nz <- y[y > 0]

# dispersion index = variance / mean.

DI_full <- var(y)    / mean(y)       # dispersion index, full sample
DI_nz   <- var(trips_nz) / mean(trips_nz)    # dispersion index, positive counts only



# DI, full data
round(DI_full, 4)

#DI non-zero 
  round(DI_nz,4)

#DI > 1 indicates overdispersion



summary_table <- data.frame(
  Metric = c("n total",
             "n zeros",
             "n non-zero",
             "prop zeros",
             "mean trips",
             "max trips",
             "DI full",
             "DI non-zero"),
  
  Value = c(
    n,
    n_zero,
    n_nonzero,
    round(n_zero/n,3),
    round(mean(RecreationDemand$trips),3),
    max(RecreationDemand$trips),
    round(DI_full,4),
    round(DI_nz,4)
  )
)

summary_table

covariate_table



# # design matrix for the plain Poisson model - use every covariate
X <- model.matrix(~ . - trips,
                  data = RecreationDemand)

# # design matrix for the Truncated Poisson model matrix -drop costC and quality after step-wise comparison
X_trunc <- model.matrix(~ . - trips - costC - quality,
                        data = RecreationDemand)

# fit ordinary Poisson regression on the full sample (includes the zero-trip households)

fit_poisson <- fit_pois(
  y      = y,
  X      = X,
  method = "pois_reg"
)

#Converged:

fit_poisson$convergence == 0 # 0 means optim converged normally

round(fit_poisson$par,4)  # estimated coefficients


#fit zero-truncated Poisson model

fit_trunc <- fit_pois(
  y      = y,
  X      = X_trunc,
  a      = 1,
  b      = Inf,
  method = "truncpois_reg"
)

#Converged:
fit_trunc$convergence == 0

round(fit_trunc$par,4)


#subset down to the positive-trip households only
y_nz <- y[y >= 1]
X_nz <- X_trunc[y >= 1, , drop = FALSE]






# histogram of trip counts, styled consistently for both samples
plot_counts <- function(counts, title) {
  hist(counts,
       breaks = 30,
       col    = "#3B6E8F",
       border = "white",
       main   = title,
       xlab   = "Count",
       ylab   = "Frequency",
       xlim   = c(0, 90),
       xaxt   = "n")
  axis(1, at = seq(0, 90, by = 10))
}





par(mfrow = c(1, 2))

# full sample (includes households with zero trips)
plot_counts(y, "Recreation Demand: Distribution of Counts")

# restricted sample (positive counts only)

plot_counts(y_nz, "Distribution of Counts (trips > 0)")
par(mfrow = c(1, 1))


k_pois  <- length(fit_poisson$par)
k_trunc <- length(fit_trunc$par)


# log-likelihood of the Poisson model evaluated on the FULL sample (all households, including zeros)
loglik_pois <- -negloglike_pois_reg(
  fit_poisson$par,
  X,
  y
)

# but for a fair AIC/BIC comparison against the truncated model, we also need the Poisson's log-likelihood restricted to just the positive-trip households, since that's the only population the truncated model is defined over
X_nz_pois <- X[y >= 1, , drop = FALSE]
loglik_pois_nz <- -negloglike_pois_reg(
  fit_poisson$par,
  X_nz_pois,
  y_nz
)

# log-likelihood of the truncated Poisson model 
loglik_trunc <- -negloglike_truncpois_reg(
  fit_trunc$par,
  X_nz,
  y_nz,
  a = 1,
  b = Inf
)

#AIC and BIC calculated using negloglik so that we can compare both the models.
AIC_pois  <- -2 * loglik_pois_nz  - 2 * k_pois
AIC_trunc <- -2 * loglik_trunc - 2 * k_trunc

BIC_pois  <- -2 * loglik_pois_nz  - k_pois * log(length(y_nz))

BIC_trunc <- -2 * loglik_trunc - k_trunc * log(length(y_nz))





#Log-likelihood Poisson:          ",
round(loglik_pois_nz,2)

#Log-likelihood Truncated:        ",
round(loglik_trunc,2)


# AIC Poisson
round(AIC_pois, 2)
# AIC Truncated
round(AIC_trunc, 2)

# BIC Poisson
round(BIC_pois, 2)
# BIC Truncated
round(BIC_trunc, 2)


# coefficient tables
coef_table_pois <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(fit_poisson$par,4)
)

coef_table_trunc <- data.frame(
  Predictor = colnames(X_trunc),
  Estimate  = round(fit_trunc$par,4)
)

#POISSON COEFFICIENTS 
coef_table_pois

#TRUNCATED COEFFICIENTS
coef_table_trunc


#calculating standard errors for Poisson and Truncated Poisson model
se_pois <- sqrt(diag(solve(fit_poisson$hessian)))

se_trunc <- sqrt(diag(solve(fit_trunc$hessian)))

se_table_pois <- data.frame(
  Predictor = colnames(X),
  SE        = round(se_pois,4)
)

se_table_trunc <- data.frame(
  Predictor = colnames(X_trunc),
  SE        = round(se_trunc,4)
)

#STANDARD ERRORS: POISSON 
se_table_pois

#STANDARD ERRORS: TRUNCATED 
se_table_trunc


# fitted means (lambda) for each household under the Poisson model and truncated model.
lambda_pois <- as.numeric(exp(X %*% fit_poisson$par))


lambda_pois_nz <- lambda_pois[y >= 1]

lambda_trunc <- as.numeric(exp(X_nz %*% fit_trunc$par))


# observed vs fitted plot.
par(mfrow=c(1,2))


plot(
  y_nz,
  lambda_pois_nz,
  main = "Poisson: Observed vs Fitted",
  xlab = "Observed trips",
  ylab = "Fitted lambda",
  pch  = 16,
  col  = "steelblue"
)

abline(0,1,col="red",lwd=2,lty=2)




plot(
  y_nz,
  lambda_trunc,
  main = "Truncated Poisson: Observed vs Fitted",
  xlab = "Observed trips",
  ylab = "Fitted lambda",
  pch  = 16,
  col  = "darkgreen"
)

abline(0,1,col="red",lwd=2,lty=2)
par(mfrow=c(1,1))


#root-mean-squared error of the fitted means for each model
RMSE_pois <- sqrt(
  mean((y_nz - lambda_pois_nz)^2)
)

RMSE_trunc <- sqrt(
  mean((y_nz - lambda_trunc)^2)
)


#Poisson RMSE:    
    round(RMSE_pois,4)

#Truncated RMSE:  
    round(RMSE_trunc,4)

#Truncated better RMSE? 
    RMSE_trunc < RMSE_pois



# t-statistics and p value for each coefficients.


est_pois  <- fit_poisson$par
est_trunc <- fit_trunc$par


n_full <- length(y)
n_nz   <- length(y_nz)


p_pois  <- length(est_pois)
p_trunc <- length(est_trunc)

# t-statistics value = estimate / standard error
t_stats_pois <- est_pois / se_pois

t_stats_trunc <- est_trunc / se_trunc

# Two-sided p-values. Using pt() with the correct residual df for each model

p_values_pois <- 2 * pt(
  abs(t_stats_pois),
  df = n_full - p_pois,
  lower.tail = FALSE
)

p_values_trunc <- 2 * pt(
  abs(t_stats_trunc),
  df = n_nz - p_trunc,
  lower.tail = FALSE
)

#Rejected/Accepted here means the null hypothesis H0.

#Rejected means predictor is statistically significant and can be included in the model.
#Accepted means predictor is statistically insignificant and cannot be included in the model.

result_table_pois <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(est_pois,4),
  SE        = round(se_pois,4),
  t_value   = round(t_stats_pois,4),
  p_value   = round(p_values_pois,4),
  Decision  = ifelse(
    p_values_pois < 0.05,
    "Rejected",
    "Accepted"
  )
)

result_table_trunc <- data.frame(
  Predictor = colnames(X_trunc),
  Estimate  = round(est_trunc,4),
  SE        = round(se_trunc,4),
  t_value   = round(t_stats_trunc,4),
  p_value   = round(p_values_trunc,4),
  Decision  = ifelse(
    p_values_trunc < 0.05,
    "Rejected",
    "Accepted"
  )
)

# POISSON RESULTS 
result_table_pois

#TRUNCATED POISSON RESULTS 
result_table_trunc





#PEARSON RESIDUALS
# Pearson residual = (observed - fitted) / sqrt(Var(fitted)); 

yhat_pois <- as.numeric(
  exp(X %*% fit_poisson$par)
)




yhat_trunc <- as.numeric(
  exp(X_nz %*% fit_trunc$par)
)

rp_pois <- (y - yhat_pois) /
  sqrt(yhat_pois)


yhat_pois_nz <- yhat_pois[y >= 1]
rp_pois_nz <- (y_nz - yhat_pois_nz) /
  sqrt(yhat_pois_nz)


rp_trunc <- (y_nz - yhat_trunc) /
  sqrt(yhat_trunc)


mean_rp_pois <- mean(abs(rp_pois))

mean_rp_trunc <- mean(abs(rp_trunc))

mean_rp_pois_nz <- mean(abs(rp_pois_nz))

# Poisson mean abs Pearson residual
round(mean_rp_pois, 4)
# Poisson mean abs Pearson residual given y > 0
round(mean_rp_pois_nz, 4)
# Truncated mean abs Pearson residual
round(mean_rp_trunc, 4)


# Chi-squared goodness of fit
# p-value < 0.05  -> model fits well
# p-value > 0.05  -> weaker fit

chisq_pois <- sum(rp_pois^2)
chisq_pois_nz <- sum(rp_pois_nz^2)
chisq_trunc <- sum(rp_trunc^2)




df_pois  <- n - 1  
df_trunc <- n_nonzero - 1  


pval_pois  <- pchisq(chisq_pois,  df = n  - 1)
pval_pois_nz <- pchisq(chisq_pois_nz, df = n_nonzero - 1)
pval_trunc <- pchisq(chisq_trunc, df = n_nonzero  - 1)


# Poisson chi-square statistic
round(chisq_pois, 2)
# Poisson degrees of freedom
df_pois
# Poisson p-value
pval_pois

# Poisson chi-square statistic given y > 0
round(chisq_pois_nz, 2)
# Poisson degrees of freedom given y > 0
df_trunc
# Poisson p-value given y > 0
pval_pois_nz


# Truncated chi-square statistic
round(chisq_trunc, 2)
# Truncated degrees of freedom
df_trunc
# Truncated p-value
round(pval_trunc, 4)

# is the truncated chi-square lower than the Poisson (given y > 0)?
chisq_trunc < chisq_pois_nz

# Pearson residuals vs. fitted values for Poisson and Truncated Poisson model.  
par(mfrow=c(1,2))


plot(
  yhat_pois_nz,
  rp_pois_nz,
  main = "Poisson: Pearson Residuals",
  xlab = "Fitted values",
  ylab = "Pearson residuals",
  pch  = 16,
  col  = "steelblue"
)

abline(h = 0,
       col = "red",
       lwd = 2,
       lty = 2)

plot(
  yhat_trunc,
  rp_trunc,
  main = "Truncated Poisson: Pearson Residuals",
  xlab = "Fitted values",
  ylab = "Pearson residuals",
  pch  = 16,
  col  = "darkgreen"
)

abline(h = 0,
       col = "red",
       lwd = 2,
       lty = 2)

par(mfrow=c(1,1))


# Train/Test split

set.seed(123)

# 80% train 20% test
train_idx <- sample(1:n, size=round(0.8*n))
test_idx  <- setdiff(1:n, train_idx)

# full data split
y_train <- y[train_idx]
X_train <- X[train_idx, , drop=FALSE]
y_test  <- y[test_idx]
X_test  <- X[test_idx,  , drop=FALSE]

# same row indices, but restricted to households with at least one trip - needed
# because the truncated model can only be trained/evaluated on that restricted sample

train_nz_idx <- train_idx[which(y_train > 0)]
test_nz_idx  <- test_idx[which(y_test  > 0)]

y_train_nz   <- y_train[y_train > 0]
X_train_nz   <- X_trunc[train_nz_idx, , drop=FALSE]  
y_test_nz    <- y_test[y_test   > 0]
X_test_nz    <- X_trunc[test_nz_idx,  , drop=FALSE]  

# split summary
# train n
length(y_train)
# train n non-zero
length(y_train_nz)
# test n
length(y_test)
# test n non-zero
length(y_test_nz)

# fit on training data
fit_pois_tr  <- fit_pois(y=y_train,
                         X=X_train,
                         method="pois_reg")

fit_trunc_tr <- fit_pois(y=y_train_nz,
                         X=X_train_nz,
                         a=1, b=Inf,
                         method="truncpois_reg")

# fitted values — both on y>0 only
yhat_pois_tr  <- as.numeric(exp(X_train[y_train > 0, ] %*%
                                  fit_pois_tr$par))
yhat_trunc_tr <- as.numeric(exp(X_train_nz %*%
                                  fit_trunc_tr$par))
yhat_pois_te  <- as.numeric(exp(X_test[y_test > 0, ] %*%
                                  fit_pois_tr$par))
yhat_trunc_te <- as.numeric(exp(X_test_nz %*%
                                  fit_trunc_tr$par))

# Pearson residuals
rp_pois_tr  <- (y_train_nz - yhat_pois_tr)  / sqrt(yhat_pois_tr)
rp_trunc_tr <- (y_train_nz - yhat_trunc_tr) / sqrt(yhat_trunc_tr)
rp_pois_te  <- (y_test_nz  - yhat_pois_te)  / sqrt(yhat_pois_te)
rp_trunc_te <- (y_test_nz  - yhat_trunc_te) / sqrt(yhat_trunc_te)


# chi-squared statistics for each model and split 
chisq_pois_tr  <- sum(rp_pois_tr^2)
chisq_trunc_tr <- sum(rp_trunc_tr^2)
chisq_pois_te  <- sum(rp_pois_te^2)
chisq_trunc_te <- sum(rp_trunc_te^2)

pval_pois_te  <- pchisq(chisq_pois_te,  df = length(y_test_nz) - ncol(X_test),    lower.tail = FALSE)
pval_trunc_te <- pchisq(chisq_trunc_te, df = length(y_test_nz) - ncol(X_test_nz), lower.tail = FALSE)

# summary tables 
train_results <- data.frame(
  Metric    = c("Mean abs Pearson residual", "Chi-squared statistic"),
  Poisson   = c(round(mean(abs(rp_pois_tr)),  4), round(chisq_pois_tr,  2)),
  Truncated = c(round(mean(abs(rp_trunc_tr)), 4), round(chisq_trunc_tr, 2))
)
train_results

test_results <- data.frame(
  Metric    = c("Mean abs Pearson residual", "Chi-squared statistic"),
  Poisson   = c(round(mean(abs(rp_pois_te)),  4), round(chisq_pois_te,  2)),
  Truncated = c(round(mean(abs(rp_trunc_te)), 4), round(chisq_trunc_te, 2))
)
test_results

# does the truncated model have the lower mean abs Pearson residual?
mean(abs(rp_trunc_tr)) < mean(abs(rp_pois_tr))   # on train
mean(abs(rp_trunc_te)) < mean(abs(rp_pois_te))   # on test

# diagnostic plots 


plot_obs_fit <- function(observed, fitted, title, colour) {
  plot(observed, fitted, main = title, xlab = "Observed", ylab = "Fitted",
       pch = 16, col = colour)
  abline(0, 1, col = "red", lwd = 2, lty = 2)
}
plot_resid <- function(fitted, resid, title, colour) {
  plot(fitted, resid, main = title, xlab = "Fitted", ylab = "Pearson residuals",
       pch = 16, col = colour)
  abline(h = 0, col = "red", lwd = 2, lty = 2)
}

# --- observed vs fitted: ---

par(mfrow = c(1, 2))
plot_obs_fit(y_nz, lambda_pois_nz, "Poisson: Obs vs Fitted",   "steelblue")
plot_obs_fit(y_nz, lambda_trunc,   "Truncated: Obs vs Fitted", "darkgreen")
par(mfrow = c(1, 1))


# --- Pearson residuals vs fitted ---
par(mfrow = c(1, 2))
plot_resid(lambda_pois_nz, rp_pois_nz, "Poisson: Pearson Resid",   "steelblue")
plot_resid(lambda_trunc,   rp_trunc, "Truncated: Pearson Resid", "darkgreen")
par(mfrow = c(1, 1))


# training set
png("Figures/rd_diagnostics_train.png", width = 1600, height = 1600, res = 150)
par(mfrow = c(2, 2))
plot_obs_fit(y_train_nz, yhat_pois_tr,  "Poisson Train: Obs vs Fitted",   "steelblue")
plot_obs_fit(y_train_nz, yhat_trunc_tr, "Truncated Train: Obs vs Fitted", "darkgreen")
plot_resid(yhat_pois_tr,  rp_pois_tr,  "Poisson Train: Pearson Resid",   "steelblue")
plot_resid(yhat_trunc_tr, rp_trunc_tr, "Truncated Train: Pearson Resid", "darkgreen")
par(mfrow = c(1, 1))
dev.off()

# test set

png("Figures/rd_diagnostics_test.png", width = 1600, height = 1600, res = 150)
par(mfrow = c(2, 2))
plot_obs_fit(y_test_nz, yhat_pois_te,  "Poisson Test: Obs vs Fitted",   "steelblue")
plot_obs_fit(y_test_nz, yhat_trunc_te, "Truncated Test: Obs vs Fitted", "darkgreen")
plot_resid(yhat_pois_te,  rp_pois_te,  "Poisson Test: Pearson Resid",   "steelblue")
plot_resid(yhat_trunc_te, rp_trunc_te, "Truncated Test: Pearson Resid", "darkgreen")
par(mfrow = c(1, 1))
dev.off()



# second dataset azdrg112

#install.packages("COUNT", dependencies = TRUE)
library(COUNT)

# azdrg112: hospital length-of-stay data - a second, independent count dataset
data(azdrg112)

y2 <- azdrg112$los         
head(azdrg112)
str(azdrg112)
summary(azdrg112)

#Number of zeros in los
sum(y2 == 0) 

#Minimum los
min(y2)                 

#All strictly positive?"
all(y2 >= 1)  

n         <- nrow(azdrg112)
n_zero    <- sum(azdrg112$los == 0)
n_nonzero <- n - n_zero

# n total:       
n
# n zeros
n_zero

# n non-zero:       
n_nonzero

#Number of covariates
ncol(azdrg112)-1

# dispersion index for los

DI_los <- var(y2) / mean(y2)

round(DI_los, 3)



# Summary of los: sample size, zeros, range
c(n = n, zeros = sum(y2 == 0), min = min(y2), max = max(y2))

# Mean and dispersion index
c(mean = round(mean(y2), 3), DI = round(var(y2) / mean(y2), 3))

# Truncation correction at the mean
round(log1p(-exp(-mean(y2))), 5)


X <- model.matrix(~ gender + type1 + age75, data = azdrg112)

#Design matrix columns
colnames(X)

#fitting all four models 
fit_poisson <- fit_pois(y = y2, X = X, method = "pois_reg")
fit_trunc   <- fit_pois(y = y2, X = X, a = 1, b = Inf, method = "truncpois_reg")
fit_nb      <- fit_nb_reg(y = y2, X = X)
fit_ztnb    <- fit_truncnb_reg(y = y2, X = X, a = 1, b = Inf)

# Convergence of each model (0 = converged)
fit_poisson$convergence
fit_trunc$convergence
fit_nb$convergence
fit_ztnb$convergence

# Estimated dispersion (size) for the NB and truncated NB
round(fit_nb$size, 3)
round(fit_ztnb$size, 3)

k_pois <- length(fit_poisson$par); k_trunc <- length(fit_trunc$par)
k_nb   <- length(fit_nb$par);      k_ztnb  <- length(fit_ztnb$par)   

#log-likelihood

ll_pois  <- -negloglike_pois_reg(fit_poisson$par, X, y2)
ll_trunc <- -negloglike_truncpois_reg(fit_trunc$par, X, y2, a = 1, b = Inf)
ll_nb    <- -negloglike_nb_reg(fit_nb$par, X, y2)
ll_ztnb  <- -negloglike_truncnb_reg(fit_ztnb$par, X, y2, a = 1, b = Inf)

#AIC AND BIC calculations


AIC_pois  <- -2 * ll_pois  - 2 * k_pois
AIC_trunc <- -2 * ll_trunc - 2 * k_trunc
AIC_nb    <- -2 * ll_nb    - 2 * k_nb
AIC_ztnb  <- -2 * ll_ztnb  - 2 * k_ztnb

BIC_pois  <- -2 * ll_pois  - k_pois  * log(n)
BIC_trunc <- -2 * ll_trunc - k_trunc * log(n)
BIC_nb    <- -2 * ll_nb    - k_nb    * log(n)
BIC_ztnb  <- -2 * ll_ztnb  - k_ztnb  * log(n)

# Model comparison: log-likelihood, AIC, and BIC
comparison <- data.frame(
  Model  = c("Poisson", "Truncated Poisson", "NB", "Truncated NB"),
  logLik = round(c(ll_pois, ll_trunc, ll_nb, ll_ztnb), 2),
  AIC    = round(c(AIC_pois, AIC_trunc, AIC_nb, AIC_ztnb), 2),
  BIC    = round(c(BIC_pois, BIC_trunc, BIC_nb, BIC_ztnb), 2)
)
comparison

pred <- colnames(X)
pred

coef_table_pois <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(fit_poisson$par, 4)
)
coef_table_trunc <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(fit_trunc$par, 4)
)
coef_table_nb <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(fit_nb$beta, 4)      
)
coef_table_ztnb <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(fit_ztnb$beta, 4)    
)

# check size of truncation correction for Poisson
mean(y2) # not small
log1p(-exp(-mean(y2)))

range(log1p(-exp(-exp(X %*% fit_poisson$par))))

# the correction is fairly small, so parameter estimates will not be very different
fit_poisson$par
fit_trunc$par

# check size of truncation correction for negative binomial
range(log(1 - (fit_nb$size / (fit_nb$size + exp(X %*% fit_nb$beta)))^fit_nb$size))

# the correction is still quite small, but it is a tiny bit larger because of the large size
# this makes the negative binomial behave more like the Poisson,
# but it is still larger, so the estimates below will still differ more than they did in the Poisson case
fit_nb$par
fit_ztnb$par

# coefficient tables for the four models
coef_table_pois
coef_table_trunc
coef_table_nb
coef_table_ztnb

#standard error calculation

se_pois  <- sqrt(diag(solve(fit_poisson$hessian)))
se_trunc <- sqrt(diag(solve(fit_trunc$hessian)))

p <- ncol(X)
se_nb   <- sqrt(diag(solve(fit_nb$hessian)))[1:p]
se_ztnb <- sqrt(diag(solve(fit_ztnb$hessian)))[1:p]


#t-statistics and p value 
t_pois  <- fit_poisson$par / se_pois
t_trunc <- fit_trunc$par   / se_trunc
t_nb    <- fit_nb$beta     / se_nb
t_ztnb  <- fit_ztnb$beta   / se_ztnb

p_pois  <- 2 * pt(abs(t_pois),  df = n - k_pois,  lower.tail = FALSE)
p_trunc <- 2 * pt(abs(t_trunc), df = n - k_trunc, lower.tail = FALSE)
p_nb    <- 2 * pt(abs(t_nb),    df = n - k_nb,    lower.tail = FALSE)
p_ztnb  <- 2 * pt(abs(t_ztnb),  df = n - k_ztnb,  lower.tail = FALSE)


result_pois <- data.frame(
  Predictor = colnames(X), Estimate = round(fit_poisson$par, 4),
  SE = round(se_pois, 4), t_value = round(t_pois, 4), p_value = round(p_pois, 4),
  Decision = ifelse(p_pois < 0.05, "Significant", "Drop candidate"))

result_trunc <- data.frame(
  Predictor = colnames(X), Estimate = round(fit_trunc$par, 4),
  SE = round(se_trunc, 4), t_value = round(t_trunc, 4), p_value = round(p_trunc, 4),
  Decision = ifelse(p_trunc < 0.05, "Significant", "Drop candidate"))

result_nb <- data.frame(
  Predictor = colnames(X), Estimate = round(fit_nb$beta, 4),
  SE = round(se_nb, 4), t_value = round(t_nb, 4), p_value = round(p_nb, 4),
  Decision = ifelse(p_nb < 0.05, "Significant", "Drop candidate"))

result_ztnb <- data.frame(
  Predictor = colnames(X), Estimate = round(fit_ztnb$beta, 4),
  SE = round(se_ztnb, 4), t_value = round(t_ztnb, 4), p_value = round(p_ztnb, 4),
  Decision = ifelse(p_ztnb < 0.05, "Significant", "Drop candidate"))

# POISSON RESULTS 
result_pois
#TRUNCATED POISSON RESULTS
result_trunc
#NEGATIVE BINOMIAL RESULTS
result_nb
#TRUNCATED NB RESULTS
result_ztnb


#variables significance check
sig_check <- data.frame(
  Predictor = colnames(X),
  Poisson   = ifelse(p_pois  < 0.05, "Yes", "No"),
  Truncated = ifelse(p_trunc < 0.05, "Yes", "No"),
  NB        = ifelse(p_nb    < 0.05, "Yes", "No"),
  Trunc_NB  = ifelse(p_ztnb  < 0.05, "Yes", "No")
)
sig_check

# All predictors significant in all four models?
all(p_pois < 0.05) && all(p_trunc < 0.05) &&
  all(p_nb < 0.05) && all(p_ztnb < 0.05)

# Coefficient comparison: Poisson vs truncated (expect near-identical)
data.frame(
  Predictor  = colnames(X),
  Poisson    = round(fit_poisson$par, 4),
  Truncated  = round(fit_trunc$par, 4),
  Difference = round(fit_trunc$par - fit_poisson$par, 4)
)



lambda_pois  <- as.numeric(exp(X %*% fit_poisson$par))
lambda_trunc <- as.numeric(exp(X %*% fit_trunc$par))
mu_nb        <- as.numeric(exp(X %*% fit_nb$beta))
mu_ztnb      <- as.numeric(exp(X %*% fit_ztnb$beta))



rp_pois  <- (y2 - lambda_pois)  / sqrt(lambda_pois)
rp_trunc <- (y2 - lambda_trunc) / sqrt(lambda_trunc)


rp_nb    <- (y2 - mu_nb)   / sqrt(mu_nb   + mu_nb^2   / fit_nb$size)
rp_ztnb  <- (y2 - mu_ztnb) / sqrt(mu_ztnb + mu_ztnb^2 / fit_ztnb$size)




# Residual diagnostics: mean absolute Pearson residual and chi-squared statistic
resid_diag <- data.frame(
  Model = c("Poisson", "Truncated Poisson", "NB", "Truncated NB"),
  MeanAbsPearson = round(c(mean(abs(rp_pois)), mean(abs(rp_trunc)),
                           mean(abs(rp_nb)),   mean(abs(rp_ztnb))), 4),
  ChiSquared = round(c(sum(rp_pois^2), sum(rp_trunc^2),
                       sum(rp_nb^2),   sum(rp_ztnb^2)), 2)
)
resid_diag

resid_table <- data.frame(
  Model = c("Poisson", "Truncated Poisson", "Negative Binomial", "Truncated Neg. Binomial"),
  MeanAbsPearson = round(c(mean(abs(rp_pois)), mean(abs(rp_trunc)),
                           mean(abs(rp_nb)),   mean(abs(rp_ztnb))), 4),
  ChiSquared     = round(c(sum(rp_pois^2), sum(rp_trunc^2),
                           sum(rp_nb^2),   sum(rp_ztnb^2)), 2),
  df             = c(n - k_pois, n - k_trunc, n - k_nb, n - k_ztnb)
)
resid_table

dir.create("Figures", showWarnings = FALSE)

#Observed vs Fitted plot

par(mfrow = c(1, 2))
plot(y2, lambda_pois, main = "Poisson: Observed vs Fitted",
     xlab = "Observed length of stay", ylab = "Fitted mean",
     pch = 16, col = "steelblue")
abline(0, 1, col = "red", lwd = 2, lty = 2)
plot(y2, lambda_trunc, main = "Truncated Poisson: Observed vs Fitted",
     xlab = "Observed length of stay", ylab = "Fitted mean",
     pch = 16, col = "darkgreen")
abline(0, 1, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))



par(mfrow = c(1, 2))
plot(y2, mu_nb, main = "Negative Binomial: Observed vs Fitted",
     xlab = "Observed length of stay", ylab = "Fitted mean",
     pch = 16, col = "steelblue")
abline(0, 1, col = "red", lwd = 2, lty = 2)
plot(y2, mu_ztnb, main = "Truncated NB: Observed vs Fitted",
     xlab = "Observed length of stay", ylab = "Fitted mean",
     pch = 16, col = "darkgreen")
abline(0, 1, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))


#Pearson Residuals vs fitted values plot
par(mfrow = c(1, 2))
plot(lambda_pois, rp_pois, main = "Poisson: Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals",
     pch = 16, col = "steelblue")
abline(h = 0, col = "red", lwd = 2, lty = 2)
plot(lambda_trunc, rp_trunc, main = "Truncated Poisson: Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals",
     pch = 16, col = "darkgreen")
abline(h = 0, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))

par(mfrow = c(1, 2))
plot(mu_nb, rp_nb, main = "Negative Binomial: Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "steelblue")
abline(h = 0, col = "red", lwd = 2, lty = 2)
plot(mu_ztnb, rp_ztnb, main = "Truncated NB: Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "darkgreen")
abline(h = 0, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))

set.seed(123)
train_idx <- sample(1:n, size = round(0.8 * n))
test_idx  <- setdiff(1:n, train_idx)

# same 80/20 split pattern as RecreationDemand earlier, but this time no separate zero-handling needed since every los value is already >= 1

y_tr <- y2[train_idx]; X_tr <- X[train_idx, , drop = FALSE]
y_te <- y2[test_idx];  X_te <- X[test_idx,  , drop = FALSE]
#Train n
length(y_tr)

# Test n
length(y_te)

# refit all four models on the training set only, to check generalisation of new data.

fit_pois_tr  <- fit_pois(y = y_tr, X = X_tr, method = "pois_reg")
fit_trunc_tr <- fit_pois(y = y_tr, X = X_tr, a = 1, b = Inf, method = "truncpois_reg")
fit_nb_tr    <- fit_nb_reg(y = y_tr, X = X_tr)
fit_ztnb_tr  <- fit_truncnb_reg(y = y_tr, X = X_tr, a = 1, b = Inf)

# Convergence of each training-set model (0 = converged)
fit_pois_tr$convergence
fit_trunc_tr$convergence
fit_nb_tr$convergence
fit_ztnb_tr$convergence

# training set - fitted values for all four training-fitted models

yhat_pois_tr  <- as.numeric(exp(X_tr %*% fit_pois_tr$par))
yhat_trunc_tr <- as.numeric(exp(X_tr %*% fit_trunc_tr$par))
yhat_nb_tr    <- as.numeric(exp(X_tr %*% fit_nb_tr$beta))
yhat_ztnb_tr  <- as.numeric(exp(X_tr %*% fit_ztnb_tr$beta))

yhat_pois_te  <- as.numeric(exp(X_te %*% fit_pois_tr$par))
yhat_trunc_te <- as.numeric(exp(X_te %*% fit_trunc_tr$par))
yhat_nb_te    <- as.numeric(exp(X_te %*% fit_nb_tr$beta))
yhat_ztnb_te  <- as.numeric(exp(X_te %*% fit_ztnb_tr$beta))


rp_pois_tr  <- (y_tr - yhat_pois_tr)  / sqrt(yhat_pois_tr)
rp_trunc_tr <- (y_tr - yhat_trunc_tr) / sqrt(yhat_trunc_tr)
rp_nb_tr    <- (y_tr - yhat_nb_tr)    / sqrt(yhat_nb_tr   + yhat_nb_tr^2   / fit_nb_tr$size)
rp_ztnb_tr  <- (y_tr - yhat_ztnb_tr)  / sqrt(yhat_ztnb_tr + yhat_ztnb_tr^2 / fit_ztnb_tr$size)

rp_pois_te  <- (y_te - yhat_pois_te)  / sqrt(yhat_pois_te)
rp_trunc_te <- (y_te - yhat_trunc_te) / sqrt(yhat_trunc_te)
rp_nb_te    <- (y_te - yhat_nb_te)    / sqrt(yhat_nb_te   + yhat_nb_te^2   / fit_nb_tr$size)
rp_ztnb_te  <- (y_te - yhat_ztnb_te)  / sqrt(yhat_ztnb_te + yhat_ztnb_te^2 / fit_ztnb_tr$size)

train_test <- data.frame(
  Set   = rep(c("Train", "Test"), each = 4),
  Model = rep(c("Poisson", "Truncated Poisson",
                "Negative Binomial", "Truncated Neg. Binomial"), 2),
  n     = rep(c(length(y_tr), length(y_te)), each = 4),
  MeanAbsPearson = round(c(
    mean(abs(rp_pois_tr)), mean(abs(rp_trunc_tr)),
    mean(abs(rp_nb_tr)),   mean(abs(rp_ztnb_tr)),
    mean(abs(rp_pois_te)), mean(abs(rp_trunc_te)),
    mean(abs(rp_nb_te)),   mean(abs(rp_ztnb_te))), 4),
  ChiSquared = round(c(
    sum(rp_pois_tr^2), sum(rp_trunc_tr^2),
    sum(rp_nb_tr^2),   sum(rp_ztnb_tr^2),
    sum(rp_pois_te^2), sum(rp_trunc_te^2),
    sum(rp_nb_te^2),   sum(rp_ztnb_te^2)), 2)
)

train_test # train vs test performance in one view

#NB size (train)
round(fit_nb_tr$size, 3)

#ZTNB size (train)
round(fit_ztnb_tr$size, 3)

#Diagnostics plot - train and test

par(mfrow = c(1, 2))
plot(yhat_pois_tr, rp_pois_tr, main = "Poisson (Train): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "steelblue")
abline(h = 0, col = "red", lwd = 2, lty = 2)
plot(yhat_trunc_tr, rp_trunc_tr, main = "Truncated (Train): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "darkgreen")
abline(h = 0, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))


par(mfrow = c(1, 2))
plot(yhat_nb_tr, rp_nb_tr, main = "Negative Binomial (Train): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "steelblue")
abline(h = 0, col = "red", lwd = 2, lty = 2)
plot(yhat_ztnb_tr, rp_ztnb_tr, main = "Truncated NB (Train): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "darkgreen")
abline(h = 0, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))


par(mfrow = c(1, 2))
plot(yhat_pois_te, rp_pois_te, main = "Poisson (Test): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "steelblue")
abline(h = 0, col = "red", lwd = 2, lty = 2)
plot(yhat_trunc_te, rp_trunc_te, main = "Truncated (Test): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "darkgreen")
abline(h = 0, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))


par(mfrow = c(1, 2))
plot(yhat_nb_te, rp_nb_te, main = "Negative Binomial (Test): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "steelblue")
abline(h = 0, col = "red", lwd = 2, lty = 2)
plot(yhat_ztnb_te, rp_ztnb_te, main = "Truncated NB (Test): Pearson Residuals",
     xlab = "Fitted values", ylab = "Pearson residuals", pch = 16, col = "darkgreen")
abline(h = 0, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))


# THIRD APPLICATION — immigrants data 

#we have illegal immigrants data from SupplementC.txt file.

dat <- read.table("RData/SupplementC.txt", skip = 11, sep = "")


#EDA and data cleaning

colnames(dat) <- c("apprehensions", "male", "age40", paste0("Nation", 1:5), "Illegal")


dat$Nation6 <- 1 - rowSums(dat[, paste0("Nation", 1:5)])
dat$Nation  <- factor(max.col(dat[, paste0("Nation", 1:6)]),
                      labels = c("Turkey", "North Africa", "Rest of Africa",
                                 "Surinam", "Asia", "America, Australia"))


dat$age40   <- factor(dat$age40,   levels = c(0, 1), labels = c("<=40 years", ">40 years"))
dat$male    <- factor(dat$male,    levels = c(0, 1), labels = c("Female", "Male"))
dat$Illegal <- factor(dat$Illegal, levels = c(0, 1), labels = c("Other reason", "Being illegal"))

y <- dat$apprehensions
n <- length(y)


# Sample size, zeros, and range of apprehension counts
c(n = n, zeros = sum(y == 0), min = min(y), max = max(y))

# Mean, variance, and dispersion index
c(mean = round(mean(y), 4), variance = round(var(y), 4),
  DI = round(var(y) / mean(y), 4))

# Truncation correction at the mean
round(log1p(-exp(-mean(y))), 4)

# Distribution of apprehension counts
table(y)

make_table <- function(x) {
  out <- as.data.frame.matrix(table(x, dat$apprehensions))
  out$Total <- rowSums(out)
  cbind(Covariate = rownames(out), out)
}
eda_tab <- rbind(make_table(dat$age40),
                 make_table(dat$male),
                 make_table(dat$Nation),
                 make_table(dat$Illegal))
rownames(eda_tab) <- NULL

eda_tab #EDA table


X <- model.matrix(~ male + age40 + Illegal + Nation, data = dat)
X <- X[, -ncol(X)]                

colnames(X)

#fitting all four models

fit_poisson <- fit_pois(y = y, X = X, method = "pois_reg")
fit_trunc   <- fit_pois(y = y, X = X, a = 1, b = Inf, method = "truncpois_reg")
fit_nb      <- fit_nb_reg(y = y, X = X)                        # plain NB
fit_ztnb    <- fit_truncnb_reg(y = y, X = X, a = 1, b = Inf)   # truncated NB
# Convergence of each model (0 = converged)
fit_poisson$convergence
fit_trunc$convergence
fit_nb$convergence
fit_ztnb$convergence

# Estimated dispersion (size): large => under/equidispersed, NB behaves like Poisson
round(fit_nb$size, 2)
round(fit_ztnb$size, 2)


k_pois <- length(fit_poisson$par); k_trunc <- length(fit_trunc$par)
k_nb   <- length(fit_nb$par);      k_ztnb  <- length(fit_ztnb$par)   # include dispersion

ll_pois  <- -negloglike_pois_reg(fit_poisson$par, X, y)
ll_trunc <- -negloglike_truncpois_reg(fit_trunc$par, X, y, a = 1, b = Inf)
ll_nb    <- -negloglike_nb_reg(fit_nb$par, X, y)
ll_ztnb  <- -negloglike_truncnb_reg(fit_ztnb$par, X, y, a = 1, b = Inf)

comparison <- data.frame(
  Model  = c("Poisson", "Truncated Poisson", "Negative Binomial", "Truncated Neg. Binomial"),
  logLik = round(c(ll_pois, ll_trunc, ll_nb, ll_ztnb), 2),
  k      = c(k_pois, k_trunc, k_nb, k_ztnb),
  AIC    = round(c(-2*ll_pois  - 2*k_pois,       -2*ll_trunc - 2*k_trunc,
                   -2*ll_nb    - 2*k_nb,         -2*ll_ztnb  - 2*k_ztnb), 2),
  BIC    = round(c(-2*ll_pois  - k_pois *log(n), -2*ll_trunc - k_trunc*log(n),
                   -2*ll_nb    - k_nb   *log(n), -2*ll_ztnb  - k_ztnb *log(n)), 2)
)
# MODEL COMPARISON 
comparison

# Best model by AIC and by BIC
comparison$Model[which.min(comparison$AIC)]
comparison$Model[which.min(comparison$BIC)]

p <- ncol(X)
se_pois  <- sqrt(diag(solve(fit_poisson$hessian)))
se_trunc <- sqrt(diag(solve(fit_trunc$hessian)))
se_nb    <- sqrt(diag(solve(fit_nb$hessian)))[1:p]    
se_ztnb  <- sqrt(diag(solve(fit_ztnb$hessian)))[1:p]


mk_result <- function(est, se, k) {
  tval <- est / se
  pval <- 2 * pt(abs(tval), df = n - k, lower.tail = FALSE)
  data.frame(Predictor = colnames(X), Estimate = round(est, 4),
             SE = round(se, 4), t_value = round(tval, 4), p_value = round(pval, 4),
             Decision = ifelse(pval < 0.05, "Significant", "Drop candidate"))
}
result_pois  <- mk_result(fit_poisson$par, se_pois,  k_pois)
result_trunc <- mk_result(fit_trunc$par,   se_trunc, k_trunc)
result_nb    <- mk_result(fit_nb$beta,     se_nb,    k_nb)
result_ztnb  <- mk_result(fit_ztnb$beta,   se_ztnb,  k_ztnb)

# Poisson coefficient results
result_pois


# check size of truncation correction for Poisson
mean(y) # not small
log1p(-exp(-mean(y)))

range(log1p(-exp(-exp(X %*% fit_poisson$par)))) # much bigger than for azdrg112!

# the correction is fairly large, so parameter estimates will now be very different
fit_poisson$par
fit_trunc$par

#Truncated Poisson coefficient results
result_trunc

# Negative binomial coefficient results
result_nb

# Truncated negative binomial coefficient results
result_ztnb

# Poisson vs truncated coefficients (large differences expected here)
data.frame(
  Predictor  = colnames(X),
  Poisson    = round(fit_poisson$par, 4),
  Truncated  = round(fit_trunc$par, 4),
  Difference = round(fit_trunc$par - fit_poisson$par, 4)
)
range(log(1 - (fit_nb$size / (fit_nb$size + exp(X %*% fit_nb$beta)))^fit_nb$size))