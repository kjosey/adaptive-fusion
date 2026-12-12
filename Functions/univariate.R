#' Doubly Robust Arm-Specific Means in the Target Population
#'
#' The \code{est_psi_Y()} function computes the augmented inverse probability weighted (AIPW) estimate of
#' E[Y(a) | S = 1] from the target study. The companion \code{estimate_psiZ1_aipw()} does the same for the
#' secondary outcome \code{Z}, and \code{estimate_psiZ0_transport()} transports E[Z(a) | S = 1] from the source
#' study. Nuisance models are fit on \code{study0} and \code{study1} and evaluated on \code{eval0} and
#' \code{eval1}, so the same functions give the held-out estimates during penalty selection. Each function
#' returns the point estimate and its influence function on the stacked evaluation data (source rows first).
#'
#' @param study0 the source study (S = 0) used to fit the nuisance models.
#' @param study1 the target study (S = 1) used to fit the nuisance models.
#' @param a the treatment arm.
#' @param eps the truncation level for the estimated probabilities.
#' @param eval0 the source study on which the influence function is evaluated. Default is \code{study0}.
#' @param eval1 the target study on which the influence function is evaluated. Default is \code{study1}.
#' @param pA_target the known randomization probability in the target study. The propensity score is
#' estimated when \code{NULL}.
#'
#' @references
#'
#' Wang N, Josey KP, Bekelman DB, Barnatchez K. Adaptive Data Fusion with Misaligned Outcomes Using Control
#' Variates. Working paper.
est_psi_Y <- function(study0, study1, a, eps = 0.01,
                      eval0 = NULL, eval1 = NULL, pA_target = NULL) {

  if (is.null(eval0)) eval0 <- study0
  if (is.null(eval1)) eval1 <- study1

  covariates <- get_x_covariates(study1)
  combined_cols <- unique(c("X", covariates, "A", "Z"))
  nuisance_rhs <- covariate_rhs(study1)

  # fit nuisance models
  study1_a <- subset(study1, A == a)
  outcome_model <- lm(as.formula(paste("Y ~", nuisance_rhs)), data = study1_a)

  treat_model <- NULL

  if (is.null(pA_target)) {
    treat_model <- glm(as.formula(paste("I(A == a) ~", nuisance_rhs)),
                       data = study1, family = binomial)
  }

  # evaluate on the requested data
  m0 <- nrow(eval0)
  m1 <- nrow(eval1)
  m <- m0 + m1
  e1 <- eval1[,combined_cols]
  e1$S <- 1
  e0 <- eval0[,combined_cols]
  e0$S <- 0
  combined_data <- rbind(e0, e1)
  combined_data$Y <- c(rep(0, times = m0), eval1$Y)

  mhat_a <- predict(outcome_model, newdata = combined_data)

  if (is.null(pA_target)) {
    pihat_a <- predict(treat_model, type = "response", newdata = combined_data)
    pihat_a <- pmin(pmax(pihat_a, eps), 1 - eps)
  } else {
    pihat_a <- rep(if (a == 1) pA_target else 1 - pA_target, times = nrow(combined_data))
  }

  # estimate
  aipw_terms <- mhat_a[(m0 + 1):m] +
    ((eval1$A == a)/pihat_a[(m0 + 1):m])*(eval1$Y - mhat_a[(m0 + 1):m])
  psi_hat <- mean(aipw_terms)

  eif_term <- mhat_a + ((combined_data$A == a & combined_data$S == 1)/pihat_a)*(combined_data$Y - mhat_a)
  eif <- combined_data$S/mean(combined_data$S)*(eif_term - psi_hat)

  se_hat <- sqrt(var(eif)/m)

  return(list(psi_hat = psi_hat, eif = eif, se_hat = se_hat))

}

# AIPW estimate of E[Z(a) | S = 1] from the target study (Z regression fit in study1 only, so d != 0)
estimate_psiZ1_aipw <- function(study0, study1, a, eps = 0.01,
                                eval0 = NULL, eval1 = NULL, pA_target = NULL) {

  if (is.null(eval0)) eval0 <- study0
  if (is.null(eval1)) eval1 <- study1

  covariates <- get_x_covariates(study1)
  combined_cols <- unique(c("X", covariates, "A", "Z"))
  nuisance_rhs <- covariate_rhs(study1)

  # fit nuisance models
  study1_a <- subset(study1, A == a)
  outcome_model <- lm(as.formula(paste("Z ~", nuisance_rhs)), data = study1_a)

  treat_model <- NULL

  if (is.null(pA_target)) {
    treat_model <- glm(as.formula(paste("I(A == a) ~", nuisance_rhs)),
                       data = study1, family = binomial)
  }

  # evaluate on the requested data
  m0 <- nrow(eval0)
  m1 <- nrow(eval1)
  m <- m0 + m1
  e1 <- eval1[,combined_cols]
  e1$S <- 1
  e0 <- eval0[,combined_cols]
  e0$S <- 0
  combined_data <- rbind(e0, e1)

  mhatZ_a <- predict(outcome_model, newdata = combined_data)

  if (is.null(pA_target)) {
    pihat_a <- predict(treat_model, type = "response", newdata = combined_data)
    pihat_a <- pmin(pmax(pihat_a, eps), 1 - eps)
  } else {
    pihat_a <- rep(if (a == 1) pA_target else 1 - pA_target, times = nrow(combined_data))
  }

  # estimate
  aipw_terms <- mhatZ_a[(m0 + 1):m] +
    ((eval1$A == a)/pihat_a[(m0 + 1):m])*(eval1$Z - mhatZ_a[(m0 + 1):m])
  psi_hat <- mean(aipw_terms)

  eif_term <- mhatZ_a + ((combined_data$A == a & combined_data$S == 1)/pihat_a)*(combined_data$Z - mhatZ_a)
  eif <- combined_data$S/mean(combined_data$S)*(eif_term - psi_hat)
  se_hat <- sqrt(var(eif)/m)

  return(list(psi_hat = psi_hat, eif = eif, se_hat = se_hat))

}

# doubly robust estimate of E[Z(a) | S = 1] transported from the source study
estimate_psiZ0_transport <- function(study0, study1, a_val, eps = 0.01,
                                     eval0 = NULL, eval1 = NULL, pA_source = NULL) {

  if (is.null(eval0)) eval0 <- study0
  if (is.null(eval1)) eval1 <- study1

  study0$S <- 0
  study1$S <- 1
  eval0$S <- 0
  eval1$S <- 1

  covariates <- get_x_covariates(study0)
  full_cols <- unique(c("X", covariates, "A", "Z", "S"))

  # fit nuisance models
  train_data <- rbind(study0[,full_cols], study1[,full_cols])
  nuisance_rhs <- covariate_rhs(train_data)

  mu_model <- lm(as.formula(paste("Z ~", nuisance_rhs)),
                 data = subset(study0[,full_cols], A == a_val))

  ga_model <- NULL

  if (is.null(pA_source)) {
    ga_model <- glm(as.formula(paste("I(A == a_val) ~", nuisance_rhs)),
                    data = study0[,full_cols], family = binomial)
  }

  kappa_model <- glm(as.formula(paste("S ~", nuisance_rhs)),
                     data = train_data, family = binomial)

  # evaluate on the requested data
  full_data <- rbind(eval0[,full_cols], eval1[,full_cols])

  mu_hat <- predict(mu_model, newdata = full_data)

  if (is.null(pA_source)) {
    ga_hat <- predict(ga_model, newdata = full_data, type = "response")
    ga_hat <- pmin(pmax(ga_hat, eps), 1 - eps)
  } else {
    ga_hat <- rep(if (a_val == 1) pA_source else 1 - pA_source, times = nrow(full_data))
  }

  kappa_hat <- predict(kappa_model, newdata = full_data, type = "response")
  kappa_hat <- pmin(pmax(kappa_hat, eps), 1 - eps)

  ps1_hat <- mean(full_data$S)

  # estimate
  term1 <- full_data$S*mu_hat
  ipw_component <- ((1 - full_data$S)*(full_data$A == a_val)*kappa_hat*(full_data$Z - mu_hat))/
    (ga_hat*(1 - kappa_hat))

  psi_hat <- (1/ps1_hat)*mean(term1 + ipw_component)
  eif_vector <- (1/ps1_hat)*(full_data$S*(mu_hat - psi_hat) + ipw_component)

  return(list(psi_hat = psi_hat, eif = eif_vector))

}

# rate-indexed penalty lambda = c*n1^nu with nu in (0, 1/2) (Figure S1)
lambda_from_nu <- function(nu, n1, scaling_factor) {

  return(scaling_factor*n1^nu)

}

# soft-thresholded control variate coefficient
soft_threshold_b <- function(v, w, d, lambda) {

  if (is.na(v) || is.na(w) || is.na(d) || w <= 0)
    return(NA_real_)

  return(sign(v)*max(0, (abs(v) - 0.5*lambda*d^2)/w))

}

#' Adaptive Control Variate Estimator with One Secondary Outcome
#'
#' The \code{cv_estimator_new()} function estimates the target ATE of \code{A} on \code{Y} and corrects the
#' estimate with the discrepancy \code{d} between the target study estimate of the ATE on \code{Z} and the
#' estimate transported from the source study, \code{psi_cv = psi_naive - b_hat*d}. The coefficient is soft thresholded,
#' \code{b_hat = sign(v)*max(0, (|v| - lambda*d^2/2)/w)}, where \code{v} is the covariance between the influence
#' functions of the target ATE and \code{d}, and \code{w} is the variance of the influence function of \code{d}.
#' The unpenalized coefficient \code{b_star = v/w} gives the fixed control variate estimator \code{cv_star}.
#' Standard errors treat the coefficient as fixed.
#'
#' @param study0 the source study (S = 0) used to fit the nuisance models.
#' @param study1 the target study (S = 1) used to fit the nuisance models.
#' @param nu the rate exponent of the penalty \code{lambda = scaling_factor*n1^nu}. Ignored when \code{lambda}
#' is supplied.
#' @param scaling_factor the constant multiplying \code{n1^nu}.
#' @param eps the truncation level for the estimated probabilities.
#' @param eval0 the source study on which the influence functions are evaluated. Default is \code{study0}.
#' @param eval1 the target study on which the influence functions are evaluated. Default is \code{study1}.
#' @param pA_target the known randomization probability in the target study.
#' @param pA_source the known randomization probability in the source study.
#' @param lambda an optional penalty that overrides \code{nu}.
#'
#' @references
#'
#' Wang N, Josey KP, Bekelman DB, Barnatchez K. Adaptive Data Fusion with Misaligned Outcomes Using Control
#' Variates. Working paper.
cv_estimator_new <- function(study0, study1, nu = 0.3, scaling_factor = 1, eps = 0.01,
                             eval0 = NULL, eval1 = NULL, pA_target = NULL, pA_source = NULL,
                             lambda = NULL) {

  if (is.null(eval0)) eval0 <- study0
  if (is.null(eval1)) eval1 <- study1

  m0 <- nrow(eval0)
  m1 <- nrow(eval1)
  m <- m0 + m1

  # use lambda directly for adaptive tuning or derive it from nu (Figure S1)
  lambda <- if (!is.null(lambda)) {
    lambda
  } else {
    lambda_from_nu(nu, nrow(study1), scaling_factor)
  }

  psiY_1 <- est_psi_Y(study0, study1, 1, eps = eps, eval0 = eval0, eval1 = eval1, pA_target = pA_target)
  psiY_0 <- est_psi_Y(study0, study1, 0, eps = eps, eval0 = eval0, eval1 = eval1, pA_target = pA_target)
  psiY_hat <- psiY_1$psi_hat - psiY_0$psi_hat
  eif_Y <- psiY_1$eif - psiY_0$eif

  psiZ1_1 <- estimate_psiZ1_aipw(study0, study1, 1, eps = eps, eval0 = eval0, eval1 = eval1,
                                 pA_target = pA_target)
  psiZ1_0 <- estimate_psiZ1_aipw(study0, study1, 0, eps = eps, eval0 = eval0, eval1 = eval1,
                                 pA_target = pA_target)
  psiZ1_hat <- psiZ1_1$psi_hat - psiZ1_0$psi_hat
  eif_Z1 <- psiZ1_1$eif - psiZ1_0$eif

  psiZ0_1 <- estimate_psiZ0_transport(study0, study1, 1, eps = eps, eval0 = eval0, eval1 = eval1,
                                      pA_source = pA_source)
  psiZ0_0 <- estimate_psiZ0_transport(study0, study1, 0, eps = eps, eval0 = eval0, eval1 = eval1,
                                      pA_source = pA_source)
  psiZ0_hat <- psiZ0_1$psi_hat - psiZ0_0$psi_hat
  eif_Z0 <- psiZ0_1$eif - psiZ0_0$eif

  # control variate
  d <- psiZ1_hat - psiZ0_hat
  eif_d <- eif_Z1 - eif_Z0
  v <- cov(eif_Y, eif_d)
  w <- var(eif_d)

  b_hat <- soft_threshold_b(v, w, d, lambda)
  b_star <- if (is.na(w) || w <= 0) NA_real_ else v/w

  # estimate
  psi_cv <- psiY_hat - b_hat*d
  cv_star <- psiY_hat - b_star*d

  eif_cv <- eif_Y - b_hat*eif_d
  eif_cv_star <- eif_Y - b_star*eif_d
  se_cv <- sqrt(var(eif_cv)/m)
  se_cv_star <- sqrt(var(eif_cv_star)/m)

  out <- list(psi_cv = psi_cv, psi_naive = psiY_hat,
              b_hat = b_hat, b_star = b_star,
              d = d, v = v, w = w,
              cv_star = cv_star, se_cv = se_cv, se_cv_star = se_cv_star,
              eif_Y = eif_Y, eif_d = eif_d,
              n_eval = m, n1_fit = nrow(study1),
              eif_cv = eif_cv, eif_cv_star = eif_cv_star)

  return(out)

}

# re-penalize a fitted cv_estimator_new() object with the rate-indexed (Figure S1) or a fixed (Figure 1) lambda
apply_penalty <- function(base, nu = NULL, scaling_factor = 1, lambda = NULL) {

  lambda_val <- if (!is.null(lambda)) {
    lambda
  } else {
    lambda_from_nu(nu, base$n1_fit, scaling_factor)
  }

  b_hat <- soft_threshold_b(base$v, base$w, base$d, lambda_val)
  psi_cv <- base$psi_naive - b_hat*base$d
  eif_cv <- base$eif_Y - b_hat*base$eif_d

  return(list(b_hat = b_hat, psi_cv = psi_cv, se_cv = sqrt(var(eif_cv)/base$n_eval)))

}

# squared distance between the penalized training estimate and the held-out target-only estimate
validation_loss <- function(train_fit, val_fit, b_hat) {

  if (is.na(b_hat))
    return(NA_real_)

  # with an independent unbiased validation estimate, the expected loss is the training MSE plus a constant
  psi_cv_train <- train_fit$psi_naive - b_hat*train_fit$d
  return((psi_cv_train - val_fit$psi_naive)^2)

}

#' Train-Validation Selection of the Penalty
#'
#' The \code{select_best_penalty()} function splits both studies into \code{k_folds} folds. On each fold, the
#' function fits \code{cv_estimator_new()} to the training split and the target-only estimator to the held-out
#' split, using nuisance models fit to the training split. Each candidate in \code{penalty_grid} is scored by the
#' mean squared distance between the penalized training estimate and the held-out target-only estimate. Ties are
#' broken in favor of the largest penalty. The \code{fallback} penalty is returned when a study has fewer than
#' \code{k_folds} observations or no fold can be fit.
#'
#' @param study0 the source study (S = 0).
#' @param study1 the target study (S = 1).
#' @param k_folds the number of folds.
#' @param scaling_factor_val the scaling factor passed to \code{cv_estimator_new()}.
#' @param penalty_grid the candidate penalties.
#' @param fallback the penalty returned when selection fails.
#' @param pA_target the known randomization probability in the target study.
#' @param pA_source the known randomization probability in the source study.
select_best_penalty <- function(study0, study1, k_folds, scaling_factor_val,
                                penalty_grid = lambda_grid, fallback = 1,
                                pA_target = NULL, pA_source = NULL) {

  n0 <- nrow(study0)
  n1 <- nrow(study1)

  if (n0 < k_folds || n1 < k_folds)
    return(list(best = fallback, used_fallback = TRUE))

  folds0 <- sample(rep(seq_len(k_folds), length.out = n0))
  folds1 <- sample(rep(seq_len(k_folds), length.out = n1))
  fold_fits <- vector("list", k_folds)

  for (k in seq_len(k_folds)) {

    fold_fits[[k]] <- tryCatch({

      train_s0 <- study0[folds0 != k,,drop = FALSE]
      val_s0 <- study0[folds0 == k,,drop = FALSE]
      train_s1 <- study1[folds1 != k,,drop = FALSE]
      val_s1 <- study1[folds1 == k,,drop = FALSE]

      # use NULL so a failed fold does not exit select_best_penalty()
      if (nrow(val_s0) < 2 || nrow(val_s1) < 2) {
        NULL
      } else if (length(unique(train_s1$A)) < 2 || length(unique(train_s0$A)) < 2) {
        NULL
      } else {
        train_fit <- cv_estimator_new(train_s0, train_s1,
                                      scaling_factor = scaling_factor_val,
                                      pA_target = pA_target, pA_source = pA_source)
        val_y1 <- est_psi_Y(train_s0, train_s1, 1,
                            eval0 = val_s0, eval1 = val_s1,
                            pA_target = pA_target)
        val_y0 <- est_psi_Y(train_s0, train_s1, 0,
                            eval0 = val_s0, eval1 = val_s1,
                            pA_target = pA_target)
        val_fit <- list(psi_naive = val_y1$psi_hat - val_y0$psi_hat)
        list(train = train_fit, val = val_fit)
      }

    }, error = function(e) NULL)

  }

  # compare the candidate penalties using the stored fold fits
  best_pen <- NA_real_
  best_Q <- Inf

  for (cand in penalty_grid) {

    Q_fold <- c()

    for (ff in fold_fits) {
      if (is.null(ff)) next
      b_hat <- apply_penalty(ff$train, lambda = cand)$b_hat
      Q_fold <- c(Q_fold, validation_loss(ff$train, ff$val, b_hat))
    }

    if (length(Q_fold) == 0) next
    avg_Q <- mean(Q_fold, na.rm = TRUE)
    if (is.nan(avg_Q)) next

    # keep the largest lambda on ties for the conservative choice
    if (!is.na(avg_Q) && avg_Q <= best_Q) {
      best_Q <- avg_Q
      best_pen <- cand
    }

  }

  if (is.na(best_pen))
    return(list(best = fallback, used_fallback = TRUE))

  return(list(best = best_pen, used_fallback = FALSE))

}
