.log1mexp <- function(x) {
  stopifnot(all(x <= 0))
  ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
}

.log_diff <- function(log_x, log_y) {
  result <- log_x + .log1mexp(log_y - log_x)
  result[is.infinite(log_x) & log_x == -Inf] <- -Inf
  return(result)
}

.log_sum <- function(x, y) {
  ma     <- pmax(x, y)
  result <- ma + log1p(exp(pmin(x, y) - ma))
  result[is.infinite(ma) & ma == -Inf] <- -Inf
  return(result)
}

.check_truncpois_bounds <- function(a, b) {
  if (!is.numeric(a) || any(a < 0L))
    stop("'a' must be non-negative and numeric", call. = FALSE)
  if (!is.numeric(b) || any(b <= 0))
    stop("'b' must be strictly positive and numeric", call. = FALSE)
  if (any(a >= b))
    stop("Lower bound 'a' must be less than upper bound 'b'", call. = FALSE)
  invisible(NULL)
}

.check_lambda <- function(lambda) {
  if (!is.numeric(lambda) || any(lambda <= 0))
    stop("'lambda' must be positive and numeric", call. = FALSE)
  invisible(NULL)
}

.log_denom_truncpois <- function(a, b, lambda) {
  .log_diff(
    stats::ppois(b, lambda, log.p = TRUE, lower.tail = TRUE),
    stats::ppois(a, lambda, log.p = TRUE, lower.tail = TRUE)
  )
}

.gumbel_max <- function(lprobs, n = 1) {
  gumbel <- matrix(log(stats::rexp(n * length(lprobs), 1)), nrow = n)
  lprobs <- sweep(-gumbel, 2, lprobs, FUN = "+", check.margin = FALSE)
  return(max.col(lprobs, ties.method = "first"))
}


dtruncpois <- function(x, lambda, a = 0L, b = Inf, log = FALSE) {
  .check_truncpois_bounds(a, b)
  .check_lambda(lambda)
  if (!is.numeric(x))
    stop("'x' must be numeric", call. = FALSE)
  if (!is.logical(log) || length(log) != 1L)
    stop("'log' must be a single logical", call. = FALSE)
  
  len <- length(x)
  if (length(lambda) != 1L && length(lambda) != len)
    warning("'lambda' length (", length(lambda), ") not equal to 1 or length(x) (", len, "), recycling may occur", call. = FALSE)
  if (length(a) != 1L && length(a) != len)
    warning("'a' length (", length(a), ") not equal to 1 or length(x) (", len, "), recycling may occur", call. = FALSE)
  if (length(b) != 1L && length(b) != len)
    warning("'b' length (", length(b), ") not equal to 1 or length(x) (", len, "), recycling may occur", call. = FALSE)
  
  a <- rep(a, length.out = len)
  b <- rep(b, length.out = len)
  lambda <- rep(lambda, length.out = len)
  
  a_adj <- a - 1L
  log_denom <- .log_denom_truncpois(a_adj, b, lambda)
  
  dens <- rep(-Inf, len)
  valid <- x > a_adj & x <= b & x == floor(x)
  dens[valid] <- stats::dpois(x[valid], lambda[valid], log = TRUE) - log_denom[valid]
  
  if (log) return(dens) else return(exp(dens))
}

qtruncpois <- function(p, lambda, a = 0L, b = Inf,
                       lower.tail = TRUE, log.p = FALSE) {
  .check_truncpois_bounds(a, b)
  .check_lambda(lambda)
  if (!is.numeric(p))
    stop("'p' must be numeric", call. = FALSE)
  if (!is.logical(lower.tail) || length(lower.tail) != 1L)
    stop("'lower.tail' must be a single logical", call. = FALSE)
  if (!is.logical(log.p) || length(log.p) != 1L)
    stop("'log.p' must be a single logical", call. = FALSE)
  
  len <- length(p)
  if (length(lambda) != 1L && length(lambda) != len)
    warning("'lambda' length (", length(lambda), ") not equal to 1 or length(p) (", len, "), recycling may occur", call. = FALSE)
  if (length(a) != 1L && length(a) != len)
    warning("'a' length (", length(a), ") not equal to 1 or length(p) (", len, "), recycling may occur", call. = FALSE)
  if (length(b) != 1L && length(b) != len)
    warning("'b' length (", length(b), ") not equal to 1 or length(p) (", len, "), recycling may occur", call. = FALSE)
  
  a <- rep(a, length.out = len)
  b <- rep(b, length.out = len)
  lambda <- rep(lambda, length.out = len)
  
  if (log.p) {
    p <- if (lower.tail) p else .log1mexp(p)
    if (any(p > 0))
      stop("'p' must be <= 0 when 'log.p' is TRUE", call. = FALSE)
  } else {
    if (any(p < 0) || any(p > 1))
      stop("'p' must be in the range [0, 1] when 'log.p' is FALSE",
           call. = FALSE)
    p <- if (lower.tail) log(p) else log1p(-p)
  }
  
  a_adj <- a - 1L
  pa <- stats::ppois(a_adj, lambda, lower.tail = TRUE, log.p = TRUE)
  pb <- stats::ppois(b, lambda, lower.tail = TRUE, log.p = TRUE)
  p_adj <- .log_sum(pa + .log1mexp(p), p + pb)
  q <- stats::qpois(p_adj, lambda, lower.tail = TRUE, log.p = TRUE)
  return(q)
}

rtruncpois <- function(n, lambda, a = 0L, b = Inf,
                       method = c("direct", "inversion", "bounded")) {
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
           lpa <- stats::ppois(a - 1L, lambda, lower.tail = TRUE, log.p = TRUE)
           lpb <- stats::ppois(b,      lambda, lower.tail = TRUE, log.p = TRUE)
           if (is.finite(lpa)) {
             log_u <- lpa + log1p(expm1(lpb - lpa) * stats::runif(n, 0, 1))
           } else {
             log_u <- lpb + log(stats::runif(n))
           }
           x <- stats::qpois(log_u, lambda, lower.tail = TRUE, log.p = TRUE)
         },
         
         direct = {
           qlo <- stats::qpois(.Machine$double.eps, lambda,
                               lower.tail = TRUE,  log.p = FALSE)
           qhi <- stats::qpois(.Machine$double.eps, lambda,
                               lower.tail = FALSE, log.p = FALSE)
           a_eff   <- max(a, qlo)
           b_eff   <- min(b, qhi)
           if (!is.finite(a_eff) || !is.finite(b_eff))
             stop("Infinite support: try another 'method'", call. = FALSE)
           support <- seq(ceiling(a_eff), floor(b_eff), by = 1L)
           prob    <- dtruncpois(support, lambda, a, b, log = TRUE)
           x       <- support[.gumbel_max(prob, n)]
         }
  )
  return(x)
}

rtruncpois_reg <- function(n, beta, X, a, b) {
  lambda <- as.numeric(exp(X %*% beta)) 
  Y <- sapply(lambda, function(l) rtruncpois(1, l, a, b))
  return(Y)
}

negloglike_pois <- function(param, dat, ...) {
  loglik <- dpois(dat, lambda=param, log=TRUE)
  if(any(!is.finite(loglik))) return(1e10) else return(-sum(loglik))
}

negloglike_truncpois <- function(param, dat, a, b, ...) {
  loglik <- dtruncpois(dat, lambda=param, a=a, b=b, log=TRUE)
  if(any(!is.finite(loglik))) return(1e10) else return(-sum(loglik))
}



#negloglike_pois_reg <- function(beta,   # vector of regression coefficients INCLUDING the intercept
 #                               X,      # design matrix INCLUDING column of 1s in first column
  #                              y,      # actual count data
   #                             ...) {  # parameters to estimate are BETAs not lambda
  #lambda <- as.numeric(exp(X %*% beta)) 
  #loglik <- dpois(y, lambda, log = TRUE)
  #if(any(!is.finite(loglik))) return(1e10) else return(-sum(loglik))}
negloglike_pois_reg <- function(beta, X, y, ...) {
  lambda <- as.numeric(exp(X %*% beta))
  if(any(!is.finite(lambda)) || any(lambda <= 0)) return(1e10)  # <-- guard
  loglik <- dpois(y, lambda, log = TRUE)
  if(any(!is.finite(loglik))) return(1e10) else return(-sum(loglik))
}


negloglike_truncpois_reg <- function(beta, X, y, a, b, ...) {
  lambda <- as.numeric(exp(X %*% beta))
  if(any(!is.finite(lambda)) || any(lambda <= 0)) return(1e10)  # <-- guard
  loglik <- dtruncpois(y, lambda=lambda, a=a, b=b, log=TRUE)
  if(any(!is.finite(loglik))) return(1e10) else return(-sum(loglik))
}

fit_pois <- function(y,
                     X      = NULL,
                     a      = 1,
                     b      = Inf,
                     method = c("pois",
                                "truncpois",
                                "pois_reg",
                                "truncpois_reg")) {
  
  method <- match.arg(method)
  
  
  if (method %in% c("truncpois", "truncpois_reg")) {
    has_zeros <- any(y < a)
    if (has_zeros) {
      cat("Note: removing", sum(y < a),
          "zeros before fitting truncated model\n")
      if (!is.null(X)) X <- X[y >= a,, drop=FALSE]
      y <- y[y >= a]
    }
    
    above_upper <- any(y > b)
    if (above_upper) {
      cat("Note: removing", sum(y > b),
          "values above upper limit before fitting truncated model\n")
      if (!is.null(X)) X <- X[y <= b,, drop=FALSE]
      y <- y[y <= b]
    }
  }
  
  if (method %in% c("pois", "truncpois")) {
    par_init <- mean(y)
    lower    <- .Machine$double.xmin
    upper    <- 5 * mean(y)
  } else {
    par_init <- c(mean(y), rep(0, ncol(X) - 1))
    lower    <- rep(-20, ncol(X))
    upper    <- rep(20, ncol(X))
  }
  
  fn <- switch(method,
               pois          = negloglike_pois,
               truncpois     = negloglike_truncpois,
               pois_reg      = negloglike_pois_reg,
               truncpois_reg = negloglike_truncpois_reg
  )
  
  args <- list(
    par     = par_init,
    fn      = fn,
    method  = "L-BFGS-B",
    lower   = lower,
    upper   = upper,
    hessian = TRUE
  )
  
  if (method == "pois") {
    args$dat <- y
  } else if (method == "truncpois") {
    args$dat <- y
    args$a   <- a
    args$b   <- b
  } else if (method == "pois_reg") {
    args$y   <- y
    args$X   <- X
  } else if (method == "truncpois_reg") {
    args$y   <- y
    args$X   <- X
    args$a   <- a
    args$b   <- b
  }
  
  fit <- do.call(optim, args)
  return(fit)
}


set.seed(123)
tab_1 <- expand.grid(model = c("Poisson", "Truncated Poisson"),
                     n = c(100, 250, 500),
                     lambda = c(1, 5, 10),
                     prop_zero = 0,
                     DGP = c("Poisson", "Truncated Poisson"), 
                     estimate = 0,
                     error = 0)
tab_1 <- tab_1[,c(2:5, 1, 6:7)]
tab_1



tab_2 <- expand.grid(model = c("Poisson Regression", "Truncated Poisson Regression"),
                     n = c(100, 250, 500),
                     p = c(1, 2, 5, 10),
                     
                     prop_zero = 0,
                     DGP = c("Poisson Regression", "Truncated Poisson Regression"),
                     RMSE = 0)
tab_2 <- tab_2[,c(2:5, 1, 6)]
tab_2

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
    
    cat("Table 1 | row", i, "of", nrow(tab_1),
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

  tab_1[i,"prop_zero"] <- round(mean(prop_zeros, na.rm=TRUE), 3)
  tab_1[i,"estimate"]  <- round(mean(estimates,  na.rm=TRUE), 3)
  tab_1[i,"error"]     <- round(mean(errors,     na.rm=TRUE), 3)
}


RMSE <- function(x, y) sqrt(mean((x - y)^2)) 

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
    
    cat("Table 2 | row", i, "of", nrow(tab_2),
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


library(xtable)
xtable(tab_1)
xtable(tab_2)



install.packages("AER")
library(AER)



data("RecreationDemand")


head(RecreationDemand)
str(RecreationDemand)
summary(RecreationDemand)

table(RecreationDemand$trips)

cat("=== DATASET SUMMARY ===\n")

n         <- nrow(RecreationDemand)
n_zero    <- sum(RecreationDemand$trips == 0)
n_nonzero <- n - n_zero

cat("n total:          ", n, "\n")
cat("n zeros:          ", n_zero, "\n")
cat("n non-zero:       ", n_nonzero, "\n")
cat("Response variable: trips\n")
cat("Number of covariates:", ncol(RecreationDemand)-1, "\n")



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

print(covariate_table)


DI_full <- var(RecreationDemand$trips) /
  mean(RecreationDemand$trips)

DI_nz <- var(RecreationDemand$trips[RecreationDemand$trips > 0]) /
  mean(RecreationDemand$trips[RecreationDemand$trips > 0])

cat("\n=== DISPERSION INDEX ===\n")

cat("DI full data (n=", n, "): ",
    round(DI_full,4), "\n")

cat("DI non-zero (n=", n_nonzero, "): ",
    round(DI_nz,4), "\n")

cat("DI > 1 indicates overdispersion\n")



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

print(summary_table)

print(covariate_table)

y <- RecreationDemand$trips

# Full Poisson model matrix
X <- model.matrix(~ . - trips,
                  data = RecreationDemand)

# Truncated Poisson model matrix
X_trunc <- model.matrix(~ . - trips - costC - quality,
                        data = RecreationDemand)


cat("\n=== POISSON REGRESSION ===\n")

fit_poisson <- fit_pois(
  y      = y,
  X      = X,
  method = "pois_reg"
)

cat("Converged:",
    fit_poisson$convergence == 0,
    "\n")

print(round(fit_poisson$par,4))



cat("\n=== TRUNCATED POISSON REGRESSION ===\n")

fit_trunc <- fit_pois(
  y      = y,
  X      = X_trunc,
  a      = 1,
  b      = Inf,
  method = "truncpois_reg"
)

cat("Converged:",
    fit_trunc$convergence == 0,
    "\n")

print(round(fit_trunc$par,4))


y_nz <- y[y >= 1]
X_nz <- X_trunc[y >= 1, , drop = FALSE]


k_pois  <- length(fit_poisson$par)
k_trunc <- length(fit_trunc$par)

loglik_pois <- -negloglike_pois_reg(
  fit_poisson$par,
  X,
  y
)

  X_nz_pois <- X[y >= 1, , drop = FALSE]
  loglik_pois_nz <- -negloglike_pois_reg(
    fit_poisson$par,
    X_nz_pois,
    y_nz
  )

loglik_trunc <- -negloglike_truncpois_reg(
  fit_trunc$par,
  X_nz,
  y_nz,
  a = 1,
  b = Inf
)


AIC_pois  <- -2 * loglik_pois_nz  - 2 * k_pois
AIC_trunc <- -2 * loglik_trunc - 2 * k_trunc

BIC_pois  <- -2 * loglik_pois_nz  - k_pois * log(length(y_nz))

BIC_trunc <- -2 * loglik_trunc - k_trunc * log(length(y_nz))





cat("Log-likelihood:\n")
cat("Poisson:          ",
    round(loglik_pois_nz,2), "\n")

cat("Truncated:        ",
    round(loglik_trunc,2), "\n\n")

cat("AIC:\n")
cat("Poisson:          ",
    round(AIC_pois,2), "\n")

cat("Truncated:        ",
    round(AIC_trunc,2), "\n\n")

cat("BIC:\n")
cat("Poisson:          ",
    round(BIC_pois,2), "\n")

cat("Truncated:        ",
    round(BIC_trunc,2), "\n")



coef_table_pois <- data.frame(
  Predictor = colnames(X),
  Estimate  = round(fit_poisson$par,4)
)

coef_table_trunc <- data.frame(
  Predictor = colnames(X_trunc),
  Estimate  = round(fit_trunc$par,4)
)

cat("\n=== POISSON COEFFICIENTS ===\n")
print(coef_table_pois)

cat("\n=== TRUNCATED COEFFICIENTS ===\n")
print(coef_table_trunc)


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

cat("\n=== STANDARD ERRORS: POISSON ===\n")
print(se_table_pois)

cat("\n=== STANDARD ERRORS: TRUNCATED ===\n")
print(se_table_trunc)



lambda_pois <- as.numeric(exp(X %*% fit_poisson$par))


lambda_pois_nz <- lambda_pois[y >= 1]

lambda_trunc <- as.numeric(exp(X_nz %*% fit_trunc$par))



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



RMSE_pois <- sqrt(
  mean((y_nz - lambda_pois_nz)^2)
)

RMSE_trunc <- sqrt(
  mean((y_nz - lambda_trunc)^2)
)

cat("\n=== RMSE ===\n")

cat("Poisson RMSE:     ",
    round(RMSE_pois,4), "\n")

cat("Truncated RMSE:   ",
    round(RMSE_trunc,4), "\n")

cat("Truncated better RMSE? ",
    RMSE_trunc < RMSE_pois,
    "\n")



cat("\n=== T-VALUES AND P-VALUES ===\n")


est_pois  <- fit_poisson$par
est_trunc <- fit_trunc$par


n_full <- length(y)
n_nz   <- length(y_nz)


p_pois  <- length(est_pois)
p_trunc <- length(est_trunc)


t_stats_pois <- est_pois / se_pois

t_stats_trunc <- est_trunc / se_trunc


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

cat("\n=== POISSON RESULTS ===\n")
print(result_table_pois)

cat("\n=== TRUNCATED POISSON RESULTS ===\n")
print(result_table_trunc)





cat("\n=== PEARSON RESIDUALS ===\n")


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

cat("Poisson mean abs Pearson residual: ",
    round(mean_rp_pois,4), "\n")

cat("Poisson mean abs Pearson residual given y > 0: ",
    round(mean_rp_pois_nz,4), "\n")

cat("Truncated mean abs Pearson residual: ",
    round(mean_rp_trunc,4), "\n")

#cat("Truncated smaller residuals? ",
#    mean_rp_trunc < mean_rp_pois, "\n")


cat("\n=== CHI-SQUARED GOODNESS OF FIT ===\n")

cat("Interpretation:\n")
cat("p-value < 0.05  -> model fits well\n")
cat("p-value > 0.05  -> weaker fit\n\n")


chisq_pois <- sum(rp_pois^2)
chisq_pois_nz <- sum(rp_pois_nz^2)
chisq_trunc <- sum(rp_trunc^2)




df_pois  <- n - 1  
df_trunc <- n_nonzero - 1  


pval_pois  <- pchisq(chisq_pois,  df = n  - 1)
pval_pois_nz <- pchisq(chisq_pois_nz, df = n_nonzero - 1) # this is also new
pval_trunc <- pchisq(chisq_trunc, df = n_nonzero  - 1)


cat("Poisson chi-square statistic: ",
    round(chisq_pois,2), "\n")

cat("Poisson degrees freedom: ",
    df_pois, "\n")

cat("Poisson p-value: ",pval_pois )

cat("Poisson fits well? ",
    pval_pois < 0.05, "\n\n")


cat("Poisson chi-square statistic given y > 0: ",
    round(chisq_pois_nz,2), "\n")

cat("Poisson degrees freedom given y > 0: ",
    df_trunc, "\n")

cat("Poisson p-value given y > 0: ",pval_pois_nz )

cat("Poisson fits well? ",
    pval_pois_nz < 0.05, "\n\n")



cat("Truncated chi-square statistic: ",
    round(chisq_trunc,2), "\n")

cat("Truncated degrees freedom: ",
    df_trunc, "\n")

cat("Truncated p-value: ",
    round(pval_trunc,4), "\n")

cat("Truncated fits well? ",
    pval_trunc < 0.05, "\n\n")

cat("Better fit based on chi-square? ",
    chisq_trunc < chisq_pois_nz, "\n")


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


# ============================================================
# TRAIN/TEST SPLIT

set.seed(123)

# 80% train 20% test
train_idx <- sample(1:n, size=round(0.8*n))
test_idx  <- setdiff(1:n, train_idx)

# full data split
y_train <- y[train_idx]
X_train <- X[train_idx, , drop=FALSE]
y_test  <- y[test_idx]
X_test  <- X[test_idx,  , drop=FALSE]


train_nz_idx <- train_idx[which(y_train > 0)]
test_nz_idx  <- test_idx[which(y_test  > 0)]

y_train_nz   <- y_train[y_train > 0]
X_train_nz   <- X_trunc[train_nz_idx, , drop=FALSE]  
y_test_nz    <- y_test[y_test   > 0]
X_test_nz    <- X_trunc[test_nz_idx,  , drop=FALSE]  

cat("=== SPLIT SUMMARY ===\n")
cat("Train n:          ", length(y_train),    "\n")
cat("Train n non-zero: ", length(y_train_nz), "\n")
cat("Test n:           ", length(y_test),     "\n")
cat("Test n non-zero:  ", length(y_test_nz),  "\n\n")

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

# chi-squared
pval_pois_tr  <- pchisq(sum(rp_pois_tr^2),
                        df=length(y_train_nz)-1)
pval_trunc_tr <- pchisq(sum(rp_trunc_tr^2),
                        df=length(y_train_nz)-1)
pval_pois_te  <- pchisq(sum(rp_pois_te^2),
                        df=length(y_test_nz)-1)
pval_trunc_te <- pchisq(sum(rp_trunc_te^2),
                        df=length(y_test_nz)-1)

# results
cat("=== TRAINING RESULTS ===\n")
cat("                         Poisson    Truncated\n")
cat("Mean abs Pearson res:   ",
    round(mean(abs(rp_pois_tr)),  4), "    ",
    round(mean(abs(rp_trunc_tr)), 4), "\n")
cat("Chi-sq p-value:         ",
    round(pval_pois_tr,  4), "    ",
    round(pval_trunc_tr, 4), "\n")
cat("Fits well (p<0.05)?     ",
    pval_pois_tr  < 0.05, "    ",
    pval_trunc_tr < 0.05, "\n\n")

cat("=== TEST RESULTS ===\n")
cat("                         Poisson    Truncated\n")
cat("Mean abs Pearson res:   ",
    round(mean(abs(rp_pois_te)),  4), "    ",
    round(mean(abs(rp_trunc_te)), 4), "\n")
cat("Chi-sq p-value:         ",
    round(pval_pois_te,  4), "    ",
    round(pval_trunc_te, 4), "\n")
cat("Fits well (p<0.05)?     ",
    pval_pois_te  < 0.05, "    ",
    pval_trunc_te < 0.05, "\n\n")

cat("Truncated better train? ",
    mean(abs(rp_trunc_tr)) < mean(abs(rp_pois_tr)), "\n")
cat("Truncated better test?  ",
    mean(abs(rp_trunc_te)) < mean(abs(rp_pois_te)), "\n")

# plots
par(mfrow=c(2,2))

plot(y_train_nz, yhat_pois_tr,
     main="Poisson Train: Obs vs Fitted",
     xlab="Observed", ylab="Fitted",
     pch=16, col="steelblue")
abline(0, 1, col="red", lwd=2, lty=2)

plot(y_train_nz, yhat_trunc_tr,
     main="Truncated Train: Obs vs Fitted",
     xlab="Observed", ylab="Fitted",
     pch=16, col="darkgreen")
abline(0, 1, col="red", lwd=2, lty=2)

plot(yhat_pois_tr, rp_pois_tr,
     main="Poisson Train: Pearson Resid",
     xlab="Fitted", ylab="Pearson residuals",
     pch=16, col="steelblue")
abline(h=0, col="red", lwd=2, lty=2)

plot(yhat_trunc_tr, rp_trunc_tr,
     main="Truncated Train: Pearson Resid",
     xlab="Fitted", ylab="Pearson residuals",
     pch=16, col="darkgreen")
abline(h=0, col="red", lwd=2, lty=2)

par(mfrow=c(1,1))



par(mfrow=c(2,2))

plot(y_test_nz, yhat_pois_te,
     main="Poisson Test: Obs vs Fitted",
     xlab="Observed", ylab="Fitted",
     pch=16, col="steelblue")
abline(0, 1, col="red", lwd=2, lty=2)

plot(y_test_nz, yhat_trunc_te,
     main="Truncated Test: Obs vs Fitted",
     xlab="Observed", ylab="Fitted",
     pch=16, col="darkgreen")
abline(0, 1, col="red", lwd=2, lty=2)

plot(yhat_pois_te, rp_pois_te,
     main="Poisson Test: Pearson Resid",
     xlab="Fitted", ylab="Pearson residuals",
     pch=16, col="steelblue")
abline(h=0, col="red", lwd=2, lty=2)

plot(yhat_trunc_te, rp_trunc_te,
     main="Truncated Test: Pearson Resid",
     xlab="Fitted", ylab="Pearson residuals",
     pch=16, col="darkgreen")
abline(h=0, col="red", lwd=2, lty=2)

par(mfrow=c(1,1))



