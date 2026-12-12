# secondary outcome columns (Z1, Z2, ...) observed in both studies
get_z_covariates <- function(data, z_cols = NULL) {

  if (is.null(z_cols)) {
    z_cols <- grep("^Z[0-9]+$", names(data), value = TRUE)
    if (length(z_cols) == 0 && "Z" %in% names(data)) z_cols <- "Z"
  }

  if (length(z_cols) == 0 || anyDuplicated(z_cols))
    stop("z_cols must contain distinct secondary-outcome names")

  missing_cols <- setdiff(z_cols, names(data))

  if (length(missing_cols) > 0)
    stop(paste("z_cols not in data:", paste(missing_cols, collapse = ", ")))

  return(z_cols)

}

# truncate estimated probabilities to [eps, 1 - eps]
clip_probability <- function(x, eps) {

  return(pmin(pmax(x, eps), 1 - eps))

}

# stack the evaluation data and fit the study selection model shared by every arm and outcome
prepare_study_nuisance <- function(study0, study1, eval0, eval1, eps,
                                   fit_kappa = TRUE, extra_cols = character(0)) {

  covariates <- get_x_covariates(study1)
  rhs <- paste(covariates, collapse = " + ")
  keep <- unique(c(covariates, "A", extra_cols))

  train0 <- study0[,keep,drop = FALSE]
  train1 <- study1[,keep,drop = FALSE]
  train0$S <- 0
  train1$S <- 1
  train <- rbind(train0, train1)

  eval0_base <- eval0[,keep,drop = FALSE]
  eval1_base <- eval1[,keep,drop = FALSE]
  eval0_base$S <- 0
  eval1_base$S <- 1
  eval <- rbind(eval0_base, eval1_base)

  kappa <- rep(NA_real_, times = nrow(eval))

  if (fit_kappa) {
    kappa_model <- glm(as.formula(paste("S ~", rhs)), data = train,
                       family = binomial)
    kappa <- clip_probability(predict(kappa_model, newdata = eval, type = "response"), eps)
  }

  out <- list(eval = eval, kappa = kappa, ps1 = mean(eval$S), rhs = rhs,
              m0 = nrow(eval0), m1 = nrow(eval1))

  return(out)

}

# target and source propensity scores for treatment arm a
fit_arm_nuisance <- function(study0, study1, eval0, eval1, a, eps,
                             pA_target, pA_source, shared = NULL,
                             need_transport = TRUE) {

  if (is.null(shared)) {
    shared <- prepare_study_nuisance(study0, study1, eval0, eval1, eps,
                                     fit_kappa = need_transport)
  }

  rhs <- shared$rhs
  eval <- shared$eval

  if (is.null(pA_target)) {
    covariates <- get_x_covariates(study1)
    train1 <- study1[,unique(c(covariates, "A")),drop = FALSE]
    train1$A_is_a <- as.integer(train1$A == a)
    target_model <- glm(as.formula(paste("A_is_a ~", rhs)),
                        data = train1, family = binomial)
    p_target <- clip_probability(predict(target_model, newdata = eval, type = "response"), eps)
  } else {
    p_target <- rep(if (a == 1) pA_target else 1 - pA_target, times = nrow(eval))
  }

  if (need_transport && is.null(pA_source)) {
    covariates <- get_x_covariates(study0)
    train0 <- study0[,unique(c(covariates, "A")),drop = FALSE]
    train0$A_is_a <- as.integer(train0$A == a)
    source_model <- glm(as.formula(paste("A_is_a ~", rhs)),
                        data = train0, family = binomial)
    p_source <- clip_probability(predict(source_model, newdata = eval, type = "response"), eps)
  } else if (need_transport) {
    p_source <- rep(if (a == 1) pA_source else 1 - pA_source, times = nrow(eval))
  } else {
    p_source <- rep(NA_real_, times = nrow(eval))
  }

  return(c(shared, list(p_target = p_target, p_source = p_source)))

}

# outcome regression fully interacted with treatment (equivalent to separate fits by arm)
fit_interacted_outcome <- function(data, outcome, rhs) {

  return(lm(as.formula(paste(outcome, "~ A * (", rhs, ")")), data = data))

}

# AIPW estimate of E[outcome(a) | S = 1] from the target study and its influence function
estimate_target_arm <- function(study1, eval1, outcome, a, nuisance,
                                model = NULL) {

  if (is.null(model)) {

    train_a <- study1[study1$A == a,,drop = FALSE]

    if (nrow(train_a) < 2)
      stop("sum(study1$A == a) < 2")

    model <- lm(as.formula(paste(outcome, "~", nuisance$rhs)), data = train_a)
    prediction_data <- nuisance$eval

  } else {

    prediction_data <- nuisance$eval
    prediction_data$A <- a

  }

  mu <- predict(model, newdata = prediction_data)
  m0 <- nuisance$m0
  m <- m0 + nuisance$m1
  target_index <- (m0 + 1):m
  observed <- eval1[[outcome]]

  # estimate
  aipw_terms <- mu[target_index] +
    ((eval1$A == a)/nuisance$p_target[target_index])*(observed - mu[target_index])
  psi <- mean(aipw_terms)

  outcome_all <- c(rep(0, times = m0), observed)
  eif_term <- mu + ((nuisance$eval$A == a & nuisance$eval$S == 1)/nuisance$p_target)*(outcome_all - mu)
  eif <- nuisance$eval$S/nuisance$ps1*(eif_term - psi)

  return(list(psi_hat = psi, eif = eif))

}

# doubly robust estimate of E[outcome(a) | S = 1] transported from the source study
estimate_transport_arm <- function(study0, eval0, outcome, a, nuisance,
                                   model = NULL) {

  if (is.null(model)) {

    train_a <- study0[study0$A == a,,drop = FALSE]

    if (nrow(train_a) < 2)
      stop("sum(study0$A == a) < 2")

    model <- lm(as.formula(paste(outcome, "~", nuisance$rhs)), data = train_a)
    prediction_data <- nuisance$eval

  } else {

    prediction_data <- nuisance$eval
    prediction_data$A <- a

  }

  mu <- predict(model, newdata = prediction_data)
  outcome_all <- c(eval0[[outcome]], rep(0, times = nuisance$m1))

  # estimate
  ipw <- ((1 - nuisance$eval$S)*(nuisance$eval$A == a)*nuisance$kappa*(outcome_all - mu))/
    (nuisance$p_source*(1 - nuisance$kappa))
  psi <- mean(nuisance$eval$S*mu + ipw)/nuisance$ps1
  eif <- (nuisance$eval$S*(mu - psi) + ipw)/nuisance$ps1

  return(list(psi_hat = psi, eif = eif))

}

# target-only AIPW estimate of the ATE on Y (the held-out estimate during penalty selection)
estimate_target_ate <- function(study0, study1, eval0 = NULL, eval1 = NULL,
                                eps = 0.01, pA_target = NULL,
                                baseline_cols = NULL) {

  if (is.null(eval0)) eval0 <- study0
  if (is.null(eval1)) eval1 <- study1

  y_base <- if ("Y" %in% names(baseline_cols)) baseline_cols[["Y"]] else NULL

  if (!is.null(y_base)) {
    if (!y_base %in% names(study0)) study0[[y_base]] <- 0
    if (!y_base %in% names(eval0)) eval0[[y_base]] <- 0
  }

  shared <- prepare_study_nuisance(study0, study1, eval0, eval1, eps, fit_kappa = FALSE,
                                   extra_cols = if (is.null(y_base)) character(0) else y_base)
  y_rhs <- if (is.null(y_base)) shared$rhs else paste(shared$rhs, "+", y_base)
  y_model <- fit_interacted_outcome(study1, "Y", y_rhs)

  arm <- function(a) {

    nuisance <- fit_arm_nuisance(study0, study1, eval0, eval1, a, eps,
                                 pA_target = pA_target, pA_source = NULL,
                                 shared = shared, need_transport = FALSE)

    return(estimate_target_arm(study1, eval1, "Y", a, nuisance, model = y_model))

  }

  fit1 <- arm(1)
  fit0 <- arm(0)
  eif <- fit1$eif - fit0$eif
  n_eval <- nrow(eval0) + nrow(eval1)

  out <- list(psi_hat = fit1$psi_hat - fit0$psi_hat,
              eif = eif, se_hat = sqrt(var(eif)/n_eval))

  return(out)

}

# Moore-Penrose inverse of a symmetric matrix with its rank and condition number
symmetric_pseudoinverse <- function(V) {

  V <- (V + t(V))/2
  eig <- eigen(V, symmetric = TRUE)
  largest <- max(eig$values, 0)
  cutoff <- max(dim(V))*.Machine$double.eps*max(1, largest)
  keep <- eig$values > cutoff
  inv_values <- rep(0, times = length(eig$values))
  inv_values[keep] <- 1/eig$values[keep]
  inverse <- eig$vectors %*% (inv_values*t(eig$vectors))
  condition <- if (sum(keep) == nrow(V)) largest/min(eig$values[keep]) else Inf

  out <- list(inverse = inverse, rank = sum(keep), condition = condition,
              eigenvalues = eig$values, cutoff = cutoff)

  return(out)

}

#' Penalty-Independent Fit of the Multivariate Control Variate Estimator
#'
#' The \code{fit_multivariate_base()} function computes every quantity of the control variate estimator that
#' does not depend on the penalty: the target-only AIPW estimate of the ATE on \code{Y}, the discrepancies
#' \code{d} between the target study and transported estimates of the ATE on each secondary outcome, the
#' covariance \code{Gamma} between the influence functions of the target ATE and \code{d}, the covariance
#' \code{V} of the influence functions of \code{d}, and the unpenalized (fixed) control variate estimator with
#' coefficient \code{V^+ Gamma}. Outcome regressions are fully interacted with treatment.
#'
#' @param study0 the source study (S = 0) used to fit the nuisance models.
#' @param study1 the target study (S = 1) used to fit the nuisance models.
#' @param z_cols the names of the shared secondary outcomes. Default is every \code{Z1}, ..., \code{ZK} column.
#' @param eps the truncation level for the estimated probabilities.
#' @param eval0 the source study on which the influence functions are evaluated. Default is \code{study0}.
#' @param eval1 the target study on which the influence functions are evaluated. Default is \code{study1}.
#' @param pA_target the known randomization probability in the target study. Estimated when \code{NULL}.
#' @param pA_source the known randomization probability in the source study. Estimated when \code{NULL}.
#' @param baseline_cols an optional named vector mapping an outcome to its baseline column, which is added to
#' that outcome's regression only, e.g. \code{c(Y = "Y_base", Z1 = "Z1_base")}.
#'
#' @references
#'
#' Wang N, Josey KP, Bekelman DB, Barnatchez K. Adaptive Data Fusion with Misaligned Outcomes Using Control
#' Variates. Working paper.
fit_multivariate_base <- function(study0, study1, z_cols = NULL, eps = 0.01,
                                  eval0 = NULL, eval1 = NULL,
                                  pA_target = NULL, pA_source = NULL,
                                  baseline_cols = NULL) {

  if (is.null(eval0)) eval0 <- study0
  if (is.null(eval1)) eval1 <- study1

  z_cols <- get_z_covariates(study1, z_cols)

  if (!all(z_cols %in% names(study0)))
    stop("z_cols must be observed in study0")

  baseline_cols <- baseline_cols[names(baseline_cols) %in% c("Y", z_cols)]

  # a target-only baseline (Y_base) is zero in the source, where target predictions never enter the EIF
  for (col in unlist(baseline_cols)) {
    if (!col %in% names(study0)) study0[[col]] <- 0
    if (!col %in% names(eval0)) eval0[[col]] <- 0
  }

  outcome_rhs <- function(shared_rhs, outcome) {

    if (outcome %in% names(baseline_cols)) {
      paste(shared_rhs, "+", baseline_cols[[outcome]])
    } else {
      shared_rhs
    }

  }

  # nuisance models
  shared <- prepare_study_nuisance(study0, study1, eval0, eval1, eps,
                                   extra_cols = unlist(baseline_cols))
  target_models <- setNames(lapply(c("Y", z_cols), function(outcome) {
    fit_interacted_outcome(study1, outcome, outcome_rhs(shared$rhs, outcome))
  }), c("Y", z_cols))
  source_models <- setNames(lapply(z_cols, function(outcome) {
    fit_interacted_outcome(study0, outcome, outcome_rhs(shared$rhs, outcome))
  }), z_cols)

  arm_fit <- function(a) {

    nuisance <- fit_arm_nuisance(study0, study1, eval0, eval1, a, eps, pA_target, pA_source,
                                 shared = shared)
    y <- estimate_target_arm(study1, eval1, "Y", a, nuisance,
                             model = target_models[["Y"]])
    z_target <- lapply(z_cols, function(z) {
      estimate_target_arm(study1, eval1, z, a, nuisance,
                          model = target_models[[z]])
    })
    z_source <- lapply(z_cols, function(z) {
      estimate_transport_arm(study0, eval0, z, a, nuisance,
                             model = source_models[[z]])
    })

    return(list(y = y, z_target = z_target, z_source = z_source))

  }

  # arm-specific estimates
  fit1 <- arm_fit(1)
  fit0 <- arm_fit(0)
  psi_target <- fit1$y$psi_hat - fit0$y$psi_hat
  eif_Y <- fit1$y$eif - fit0$y$eif

  target_contrast <- vapply(seq_along(z_cols), function(j) {
    fit1$z_target[[j]]$psi_hat - fit0$z_target[[j]]$psi_hat
  }, numeric(1))
  source_contrast <- vapply(seq_along(z_cols), function(j) {
    fit1$z_source[[j]]$psi_hat - fit0$z_source[[j]]$psi_hat
  }, numeric(1))
  eif_target <- do.call(cbind, lapply(seq_along(z_cols), function(j) {
    fit1$z_target[[j]]$eif - fit0$z_target[[j]]$eif
  }))
  eif_source <- do.call(cbind, lapply(seq_along(z_cols), function(j) {
    fit1$z_source[[j]]$eif - fit0$z_source[[j]]$eif
  }))
  colnames(eif_target) <- colnames(eif_source) <- z_cols

  # control variates
  d <- target_contrast - source_contrast
  names(d) <- z_cols
  eif_d <- eif_target - eif_source
  Gamma <- as.numeric(cov(eif_Y, eif_d))
  names(Gamma) <- z_cols

  V <- if (length(z_cols) == 1) {
    matrix(var(eif_d[,1]), nrow = 1, ncol = 1, dimnames = list(z_cols, z_cols))
  } else {
    cov(eif_d)
  }

  V <- (V + t(V))/2

  # unpenalized coefficient
  pinv <- symmetric_pseudoinverse(V)
  b_unpenalized <- drop(pinv$inverse %*% Gamma)
  names(b_unpenalized) <- z_cols
  eif_unpenalized <- as.numeric(eif_Y - eif_d %*% b_unpenalized)
  n_eval <- nrow(eval0) + nrow(eval1)

  out <- list(psi_target = psi_target,
              se_target = sqrt(var(eif_Y)/n_eval),
              psi_unpenalized = psi_target - sum(b_unpenalized*d),
              se_unpenalized = sqrt(var(eif_unpenalized)/n_eval),
              b_unpenalized = b_unpenalized,
              d = d, Gamma = Gamma, V = V,
              target_contrast = target_contrast,
              source_contrast = source_contrast,
              eif_Y = eif_Y, eif_d = eif_d,
              eif_unpenalized = eif_unpenalized,
              z_cols = z_cols, n_eval = n_eval, n1_fit = nrow(study1),
              covariance_rank = pinv$rank,
              covariance_condition = pinv$condition,
              covariance_eigenvalues = pinv$eigenvalues,
              covariance_cutoff = pinv$cutoff)

  return(out)

}

# penalty weights d_k^2/sqrt(V_kk), with coefficients fixed at zero when V_kk is degenerate
multivariate_penalty_weights <- function(base) {

  diag_V <- diag(base$V)
  cutoff <- max(1, max(diag_V, na.rm = TRUE))*1e-12
  active <- is.finite(diag_V) & diag_V > cutoff
  weights <- rep(Inf, times = length(diag_V))
  weights[active] <- base$d[active]^2/sqrt(diag_V[active])
  names(weights) <- base$z_cols

  return(list(weights = weights, active = active, cutoff = cutoff))

}

#' Weighted Lasso Solve for the Control Variate Coefficients
#'
#' The \code{solve_multivariate_penalty()} function minimizes \code{b'Vb - 2b'Gamma + lambda*sum_k w_k|b_k|} by
#' coordinate descent (appendix on multiple secondary outcomes), where the penalty weights are
#' \code{w_k = d_k^2/sqrt(V_kk)}. A zero penalty returns the unpenalized coefficients. The largest violation of
#' the Karush-Kuhn-Tucker (KKT) conditions is returned as a convergence diagnostic.
#'
#' @param base a fitted \code{fit_multivariate_base()} object.
#' @param lambda the penalty.
#' @param max_iter the maximum number of coordinate descent sweeps.
#' @param tol the relative convergence tolerance.
solve_multivariate_penalty <- function(base, lambda, max_iter = 10000,
                                       tol = 1e-10) {

  if (length(lambda) != 1 || !is.finite(lambda) || lambda < 0)
    stop("lambda must be one finite nonnegative number")

  penalty <- multivariate_penalty_weights(base)
  active <- penalty$active
  b <- rep(0, times = length(base$Gamma))
  names(b) <- base$z_cols

  if (lambda == 0) {
    b <- base$b_unpenalized
    return(list(b = b, converged = TRUE, iterations = 0L,
                kkt_violation = 0, active = active,
                penalty_weights = penalty$weights))
  }

  if (!any(active)) {
    return(list(b = b, converged = TRUE, iterations = 0L,
                kkt_violation = 0, active = active,
                penalty_weights = penalty$weights))
  }

  V <- base$V
  Gamma <- base$Gamma
  converged <- FALSE
  iterations <- max_iter

  # coordinate descent
  for (iter in seq_len(max_iter)) {

    old <- b

    for (j in which(active)) {
      other <- setdiff(which(active), j)
      partial <- Gamma[j]
      if (length(other) > 0) partial <- partial - sum(V[j,other]*b[other])
      threshold <- 0.5*lambda*penalty$weights[j]
      b[j] <- sign(partial)*max(0, abs(partial) - threshold)/V[j,j]
    }

    if (max(abs(b - old)) <= tol*(1 + max(abs(old)))) {
      converged <- TRUE
      iterations <- iter
      break
    }

  }

  # KKT conditions
  gradient <- 2*(drop(V %*% b) - Gamma)
  kkt <- numeric(length(b))

  for (j in seq_along(b)) {

    if (!active[j]) {
      kkt[j] <- abs(b[j])
    } else if (abs(b[j]) > tol) {
      kkt[j] <- abs(gradient[j] + lambda*penalty$weights[j]*sign(b[j]))
    } else {
      kkt[j] <- max(0, abs(gradient[j]) - lambda*penalty$weights[j])
    }

  }

  out <- list(b = b, converged = converged, iterations = iterations,
              kkt_violation = max(kkt), active = active,
              penalty_weights = penalty$weights)

  return(out)

}

# adaptive control variate estimate and standard error for a given penalty
apply_multivariate_penalty <- function(base, lambda, max_iter = 10000,
                                       tol = 1e-10) {

  solved <- solve_multivariate_penalty(base, lambda, max_iter, tol)

  if (!solved$converged || any(!is.finite(solved$b))) {
    return(c(solved, list(lambda = lambda, psi_adaptive = NA_real_,
                          se_adaptive = NA_real_, eif_adaptive = NULL)))
  }

  # estimate
  eif <- as.numeric(base$eif_Y - base$eif_d %*% solved$b)

  out <- c(solved, list(lambda = lambda,
                        psi_adaptive = base$psi_target - sum(solved$b*base$d),
                        se_adaptive = sqrt(var(eif)/base$n_eval),
                        eif_adaptive = eif))

  return(out)

}

# squared distance between the penalized training estimate and the held-out target-only estimate
multivariate_validation_loss <- function(train_base, validation_target, b) {

  if (any(!is.finite(b)) || !is.finite(validation_target))
    return(NA_real_)

  psi_train <- train_base$psi_target - sum(b*train_base$d)
  return((psi_train - validation_target)^2)

}

#' Train-Validation Selection of the Multivariate Penalty
#'
#' The \code{select_multivariate_lambda()} function splits both studies into \code{k_folds} folds. On each fold,
#' the function fits \code{fit_multivariate_base()} to the training split and \code{estimate_target_ate()} to the
#' held-out split, using nuisance models fit to the training split. Each candidate in \code{penalty_grid} is
#' scored by the mean squared distance between the penalized training estimate and the held-out target-only
#' estimate. Ties are broken in favor of the largest penalty. The \code{fallback} penalty is returned when a
#' study has fewer than \code{k_folds} observations or no candidate can be scored.
#'
#' @param study0 the source study (S = 0).
#' @param study1 the target study (S = 1).
#' @param z_cols the names of the shared secondary outcomes.
#' @param k_folds the number of folds.
#' @param penalty_grid the candidate penalties.
#' @param fallback the penalty returned when selection fails.
#' @param eps the truncation level for the estimated probabilities.
#' @param pA_target the known randomization probability in the target study.
#' @param pA_source the known randomization probability in the source study.
#' @param baseline_cols an optional named vector mapping an outcome to its baseline column.
select_multivariate_lambda <- function(study0, study1, z_cols = NULL,
                                       k_folds = 5,
                                       penalty_grid = lambda_grid,
                                       fallback = 1, eps = 0.01,
                                       pA_target = NULL,
                                       pA_source = NULL,
                                       baseline_cols = NULL) {

  n0 <- nrow(study0)
  n1 <- nrow(study1)

  if (n0 < k_folds || n1 < k_folds) {
    return(list(best = fallback, used_fallback = TRUE,
                losses = NULL, valid_folds = 0L))
  }

  folds0 <- sample(rep(seq_len(k_folds), length.out = n0))
  folds1 <- sample(rep(seq_len(k_folds), length.out = n1))
  fold_fits <- vector("list", k_folds)

  for (k in seq_len(k_folds)) {

    fold_fits[[k]] <- tryCatch({

      train0 <- study0[folds0 != k,,drop = FALSE]
      valid0 <- study0[folds0 == k,,drop = FALSE]
      train1 <- study1[folds1 != k,,drop = FALSE]
      valid1 <- study1[folds1 == k,,drop = FALSE]

      if (nrow(valid0) < 2 || nrow(valid1) < 2 ||
          length(unique(train0$A)) < 2 ||
          length(unique(train1$A)) < 2) {
        NULL
      } else {
        train_base <- fit_multivariate_base(train0, train1, z_cols = z_cols, eps = eps,
                                            pA_target = pA_target, pA_source = pA_source,
                                            baseline_cols = baseline_cols)
        valid_target <- estimate_target_ate(train0, train1, eval0 = valid0, eval1 = valid1,
                                            eps = eps, pA_target = pA_target,
                                            baseline_cols = baseline_cols)
        list(train = train_base, validation = valid_target$psi_hat)
      }

    }, error = function(e) NULL)

  }

  # compare the candidate penalties using the stored fold fits
  loss_rows <- vector("list", length(penalty_grid))

  for (i in seq_along(penalty_grid)) {

    candidate <- penalty_grid[i]

    fold_loss <- vapply(fold_fits, function(ff) {
      if (is.null(ff)) return(NA_real_)
      applied <- apply_multivariate_penalty(ff$train, candidate)
      if (!isTRUE(applied$converged)) return(NA_real_)
      multivariate_validation_loss(ff$train, ff$validation, applied$b)
    }, numeric(1))

    loss_rows[[i]] <- data.frame(lambda = candidate,
                                 mean_loss = if (all(is.na(fold_loss))) NA_real_ else mean(fold_loss, na.rm = TRUE),
                                 valid_folds = sum(!is.na(fold_loss)))

  }

  losses <- do.call(rbind, loss_rows)
  usable <- which(is.finite(losses$mean_loss))

  if (length(usable) == 0) {
    return(list(best = fallback, used_fallback = TRUE, losses = losses,
                valid_folds = sum(!vapply(fold_fits, is.null, logical(1)))))
  }

  # keep the largest lambda on ties
  best_loss <- min(losses$mean_loss[usable])
  best <- max(losses$lambda[usable][losses$mean_loss[usable] <= best_loss + 1e-14])

  out <- list(best = best, used_fallback = FALSE, losses = losses,
              valid_folds = sum(!vapply(fold_fits, is.null, logical(1))))

  return(out)

}

#' Adaptive Control Variate Estimator with K Secondary Outcomes
#'
#' The \code{fit_adaptive_multivariate_ate()} function selects the penalty with
#' \code{select_multivariate_lambda()}, refits \code{fit_multivariate_base()} on all observations, and applies
#' the selected penalty. The function returns three components: the penalty-independent fit (\code{base}),
#' which contains the target-only and fixed control variate estimates; the adaptive control variate fit
#' (\code{adaptive}); and the selection details (\code{selection}).
#'
#' @param study0 the source study (S = 0).
#' @param study1 the target study (S = 1).
#' @param z_cols the names of the shared secondary outcomes.
#' @param k_folds the number of folds used to select the penalty.
#' @param penalty_grid the candidate penalties.
#' @param fallback the penalty used when selection fails.
#' @param eps the truncation level for the estimated probabilities.
#' @param pA_target the known randomization probability in the target study. Estimated when \code{NULL}.
#' @param pA_source the known randomization probability in the source study. Estimated when \code{NULL}.
#' @param baseline_cols an optional named vector mapping an outcome to its baseline column.
#'
#' @references
#'
#' Wang N, Josey KP, Bekelman DB, Barnatchez K. Adaptive Data Fusion with Misaligned Outcomes Using Control
#' Variates. Working paper.
fit_adaptive_multivariate_ate <- function(study0, study1, z_cols = NULL,
                                          k_folds = 5,
                                          penalty_grid = lambda_grid,
                                          fallback = 1, eps = 0.01,
                                          pA_target = NULL,
                                          pA_source = NULL,
                                          baseline_cols = NULL) {

  selected <- select_multivariate_lambda(study0, study1, z_cols = z_cols, k_folds = k_folds,
                                         penalty_grid = penalty_grid, fallback = fallback, eps = eps,
                                         pA_target = pA_target, pA_source = pA_source,
                                         baseline_cols = baseline_cols)

  base <- fit_multivariate_base(study0, study1, z_cols = z_cols, eps = eps,
                                pA_target = pA_target, pA_source = pA_source,
                                baseline_cols = baseline_cols)

  adaptive <- apply_multivariate_penalty(base, selected$best)

  return(list(base = base, adaptive = adaptive, selection = selected))

}
