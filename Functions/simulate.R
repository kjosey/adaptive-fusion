#' Simulate Target and Source Studies with One Secondary Outcome
#'
#' The \code{generate_data()} function draws covariates, study membership, and treatment for \code{N} units,
#' the secondary outcome \code{Z} in both studies, and the primary outcome \code{Y} in the target study (S = 1)
#' only. When \code{exchangeable = FALSE}, the effect of \code{A} on \code{Z} in the source study (S = 0) is
#' shifted by \code{par$delta}, both in the main effect and in the modification by \code{X}.
#'
#' @param N the total sample size across both studies.
#' @param par a list of data-generating parameters with elements \code{alpha0_S}, \code{alpha1_S}, \code{p_A1},
#' \code{p_A0}, \code{beta0}-\code{beta3}, \code{delta}, \code{gamma0}-\code{gamma3}, \code{sigmaZ}, and
#' \code{sigmaY}.
#' @param exchangeable a logical indicating whether the conditional mean of \code{Z} is shared across studies.
#' @param n_X the number of covariates. Their row mean \code{X} enters every model.
#'
#' @references
#'
#' Wang N, Josey KP, Bekelman DB, Barnatchez K. Adaptive Data Fusion with Misaligned Outcomes Using Control
#' Variates. Working paper.
generate_data <- function(N, par, exchangeable = TRUE, n_X = 5) {

  X_mat <- matrix(rnorm(N*n_X), nrow = N, ncol = n_X)
  colnames(X_mat) <- paste0("X", seq_len(n_X))
  X <- rowMeans(X_mat)
  X_df <- as.data.frame(X_mat)

  p_Sx <- plogis(par$alpha0_S + par$alpha1_S*X)
  S <- rbinom(N, size = 1, prob = p_Sx)

  p_A <- ifelse(S == 1, par$p_A1, par$p_A0)
  A <- rbinom(N, size = 1, prob = p_A)

  Z <- numeric(N)

  if (exchangeable) {
    Z <- par$beta0 + par$beta1*A + par$beta2*X + par$beta3*A*X +
      rnorm(N, mean = 0, sd = par$sigmaZ)
  } else {
    idx1 <- which(S == 1)
    Z[idx1] <- par$beta0 + par$beta1*A[idx1] + par$beta2*X[idx1] + par$beta3*A[idx1]*X[idx1] +
      rnorm(length(idx1), mean = 0, sd = par$sigmaZ)
    idx0 <- which(S == 0)
    Z[idx0] <- par$beta0 + par$beta1*A[idx0] + par$delta*A[idx0] + par$beta2*X[idx0] +
      (par$beta3 + par$delta)*A[idx0]*X[idx0] + rnorm(length(idx0), mean = 0, sd = par$sigmaZ)
  }

  Y <- rep(NA, times = N)
  Y[S == 1] <- par$gamma0 + par$gamma1*A[S == 1] + par$gamma2*X[S == 1] + par$gamma3*Z[S == 1] +
    rnorm(sum(S == 1), mean = 0, sd = par$sigmaY)

  full_data <- data.frame(X = X, X_df, A = A, Z = Z, Y = Y)
  study1 <- full_data[S == 1,,drop = FALSE]
  study0 <- full_data[S == 0,setdiff(names(full_data), "Y"),drop = FALSE]

  return(list(study1 = study1, study0 = study0))

}

#' Monte Carlo Target ATE with One Secondary Outcome
#'
#' The \code{compute_true_ate()} function approximates the ATE of \code{A} on \code{Y} in the target
#' population under the data-generating process of \code{generate_data()}. Both arms share the same draws of
#' \code{X} and \code{S} to reduce Monte Carlo error in the contrast.
#'
#' @param par a list of data-generating parameters (see \code{generate_data()}).
#' @param exchangeable a logical indicating whether the conditional mean of \code{Z} is shared across studies.
#' @param N the Monte Carlo sample size.
#' @param n_X the number of covariates.
compute_true_ate <- function(par, exchangeable = TRUE, N = 1e6, n_X = 5) {

  X_mat <- matrix(rnorm(N*n_X), nrow = N, ncol = n_X)
  X <- rowMeans(X_mat)
  p_Sx <- plogis(par$alpha0_S + par$alpha1_S*X)
  S <- rbinom(N, size = 1, prob = p_Sx)
  idx1 <- which(S == 1)

  mu_a <- function(a_val) {

    A <- rep(a_val, times = N)
    Z <- numeric(N)

    if (exchangeable) {
      Z <- par$beta0 + par$beta1*A + par$beta2*X + par$beta3*A*X +
        rnorm(N, mean = 0, sd = par$sigmaZ)
    } else {
      Z[idx1] <- par$beta0 + par$beta1*A[idx1] + par$beta2*X[idx1] +
        par$beta3*A[idx1]*X[idx1] + rnorm(length(idx1), mean = 0, sd = par$sigmaZ)
      idx0 <- which(S == 0)
      Z[idx0] <- par$beta0 + par$beta1*A[idx0] + par$delta*A[idx0] + par$beta2*X[idx0] +
        (par$beta3 + par$delta)*A[idx0]*X[idx0] + rnorm(length(idx0), mean = 0, sd = par$sigmaZ)
    }

    Y1 <- par$gamma0 + par$gamma1*A[idx1] + par$gamma2*X[idx1] +
      par$gamma3*Z[idx1] + rnorm(length(idx1), mean = 0, sd = par$sigmaY)

    return(mean(Y1))

  }

  return(mu_a(1) - mu_a(0))

}

# check a parameter vector has one finite entry per secondary outcome
check_vector_length <- function(x, K, name) {

  if (length(x) != K || any(!is.finite(x)))
    stop(name, " must be a finite vector of length ", K)

  return(as.numeric(x))

}

# K x K correlation matrix with common off-diagonal rho
equicorrelation_matrix <- function(K, rho) {

  if (K == 1)
    return(matrix(1, nrow = 1, ncol = 1))

  if (!is.finite(rho) || rho <= -1/(K - 1) || rho >= 1)
    stop("rho_Z must produce a positive-definite correlation matrix")

  out <- matrix(rho, nrow = K, ncol = K)
  diag(out) <- 1
  return(out)

}

# rescale the Y loadings on Z so that Var(sum_k y_loading_k Z_k) = Var(Z_k)
normalize_y_loading <- function(y_loading, cor_z) {

  y_loading <- as.numeric(y_loading)
  scale <- sqrt(drop(crossprod(y_loading, cor_z %*% y_loading)))

  if (!is.finite(scale) || scale <= 0)
    stop("Invalid Y loading or Z correlation matrix")

  return(y_loading/scale)

}

#' Simulate Target and Source Studies with K Secondary Outcomes
#'
#' The \code{generate_multivariate_data()} function extends \code{generate_data()} to \code{K} shared secondary
#' outcomes with equicorrelated errors. The effect of \code{A} on \code{Z_k} in the source study is shifted by
#' \code{delta_z[k]}, and \code{Y} depends on \code{Z} through \code{par$gamma_scale} times the loadings
#' \code{par$y_loading}.
#'
#' @param N the total sample size across both studies.
#' @param par a list of data-generating parameters with elements \code{alpha0_S}, \code{alpha1_S}, \code{p_A1},
#' \code{p_A0}, \code{beta0_z}-\code{beta3_z} (each of length K), \code{y_loading}, \code{gamma0}-\code{gamma2},
#' \code{gamma_scale}, \code{sigmaZ}, and \code{sigmaY}.
#' @param delta_z the source study shifts in the effect of \code{A} on each secondary outcome.
#' @param n_X the number of covariates.
#' @param rho_Z the common correlation between the secondary outcome errors.
#' @param z_cols the names of the secondary outcomes. Default is \code{Z1}, ..., \code{ZK}.
generate_multivariate_data <- function(N, par, delta_z, n_X = 5,
                                       rho_Z = 0.4, z_cols = NULL) {

  K <- length(delta_z)

  if (is.null(z_cols))
    z_cols <- paste0("Z", seq_len(K))

  if (length(z_cols) != K)
    stop("z_cols and delta_z must have the same length")

  beta0_z <- check_vector_length(par$beta0_z, K, "beta0_z")
  beta1_z <- check_vector_length(par$beta1_z, K, "beta1_z")
  beta2_z <- check_vector_length(par$beta2_z, K, "beta2_z")
  beta3_z <- check_vector_length(par$beta3_z, K, "beta3_z")
  y_loading <- check_vector_length(par$y_loading, K, "y_loading")
  delta_z <- check_vector_length(delta_z, K, "delta_z")

  X_mat <- matrix(rnorm(N*n_X), nrow = N, ncol = n_X)
  colnames(X_mat) <- paste0("X", seq_len(n_X))
  X <- rowMeans(X_mat)

  p_Sx <- plogis(par$alpha0_S + par$alpha1_S*X)
  S <- rbinom(N, size = 1, prob = p_Sx)
  p_A <- ifelse(S == 1, par$p_A1, par$p_A0)
  A <- rbinom(N, size = 1, prob = p_A)

  mu_Z <- matrix(rep(beta0_z, each = N), nrow = N) +
    outer(A, beta1_z) + outer(X, beta2_z) + outer(A*X, beta3_z) +
    outer((1 - S)*(A + A*X), delta_z)

  cor_z <- equicorrelation_matrix(K, rho_Z)
  Sigma_Z <- par$sigmaZ^2*cor_z
  Z_error <- matrix(rnorm(N*K), nrow = N) %*% chol(Sigma_Z)
  Z <- mu_Z + Z_error
  colnames(Z) <- z_cols

  Y <- rep(NA_real_, times = N)
  idx1 <- which(S == 1)
  Y[idx1] <- par$gamma0 + par$gamma1*A[idx1] + par$gamma2*X[idx1] +
    par$gamma_scale*drop(Z[idx1,,drop = FALSE] %*% y_loading) +
    rnorm(length(idx1), mean = 0, sd = par$sigmaY)

  full_data <- data.frame(X = X, as.data.frame(X_mat), A = A,
                          as.data.frame(Z), Y = Y, check.names = FALSE)
  study1 <- full_data[S == 1,,drop = FALSE]
  study0 <- full_data[S == 0,setdiff(names(full_data), "Y"),drop = FALSE]

  return(list(study1 = study1, study0 = study0))

}

#' Monte Carlo Target ATE with K Secondary Outcomes
#'
#' The \code{compute_true_multivariate_ate()} function approximates the ATE of \code{A} on \code{Y} in the
#' target population under the data-generating process of \code{generate_multivariate_data()}. Both arms share
#' the same draws of \code{X} and \code{S}.
#'
#' @param par a list of data-generating parameters (see \code{generate_multivariate_data()}).
#' @param N the Monte Carlo sample size.
#' @param n_X the number of covariates.
compute_true_multivariate_ate <- function(par, N = 1e6, n_X = 5) {

  K <- length(par$beta0_z)
  beta0_z <- check_vector_length(par$beta0_z, K, "beta0_z")
  beta1_z <- check_vector_length(par$beta1_z, K, "beta1_z")
  beta2_z <- check_vector_length(par$beta2_z, K, "beta2_z")
  beta3_z <- check_vector_length(par$beta3_z, K, "beta3_z")
  y_loading <- check_vector_length(par$y_loading, K, "y_loading")

  X_mat <- matrix(rnorm(N*n_X), nrow = N, ncol = n_X)
  X <- rowMeans(X_mat)
  S <- rbinom(N, size = 1, prob = plogis(par$alpha0_S + par$alpha1_S*X))
  idx1 <- which(S == 1)

  mean_y <- function(a) {

    mu_Z <- matrix(rep(beta0_z, each = length(idx1)), nrow = length(idx1)) +
      outer(rep(a, times = length(idx1)), beta1_z) +
      outer(X[idx1], beta2_z) + outer(a*X[idx1], beta3_z)

    return(par$gamma0 + par$gamma1*a + par$gamma2*X[idx1] +
             par$gamma_scale*drop(mu_Z %*% y_loading))

  }

  return(mean(mean_y(1) - mean_y(0)))

}
