###############################################################################
# PURPOSE: univariate simulation with the penalty selected by five-fold
#          train-validation MSE (Figure 2 and the gamma3 sensitivity figures)
# BY: Nannan Wang and Keith Barnatchez
###############################################################################

library(dplyr)
library(parallel)

source("Functions/utils.R")
source("Functions/simulate.R")
source("Functions/univariate.R")
set.seed(123)

# usage: Rscript Simulation/sim_tune.R [n_cores]
.args <- commandArgs(trailingOnly = TRUE)

# save output
dir_out = 'Output/'

# fixed parameters
base_params <- list(p_A1 = 0.45, p_A0 = 0.55,
                    beta0 = 1.0, beta1 = 1.0, beta2 = 1.0, beta3 = 1.0,
                    gamma0 = 0.2, gamma1 = 2.0, gamma2 = 0.1,
                    sigmaY = 0.3)

use_known_propensity <- TRUE
alpha0_val <- 0.2
alpha1_val <- 0.5
sigmaZ_val <- 1.5
scaling_factor_val <- 10

# simulation settings
sample_sizes <- c(100, 250, 500, 1000, 2000)
B <- 1000
k_folds <- 5
nominal_level <- 0.95
z_value <- qnorm(1 - (1 - nominal_level)/2)

# scenarios (one seed per gamma3)
delta_grid <- c(0, 0.1, 0.75, 1.25, 2)
gamma3_grid <- c(0.25, 0.5, 1)
gamma3_seeds <- c(2024L, 2025L, 2026L)

# parallelize over delta within each gamma3
detected_cores <- detectCores()
n_cores <- if (is.na(detected_cores)) 1 else max(1, min(length(delta_grid), detected_cores - 2))
if (length(.args) > 0) n_cores <- as.integer(.args[1])
stopifnot(!is.na(n_cores), n_cores >= 1)

RNGkind("L'Ecuyer-CMRG")

### Simulation Function

# run B replicates of one delta and sample size cell
run_cell <- function(params, n, true_psi, pA_target, pA_source) {

  ec <- data.frame(best_lambda = rep(NA_real_, times = B), used_fallback = rep(NA_real_, times = B),
                   b_hat = rep(NA_real_, times = B), n1 = rep(NA_real_, times = B),
                   n0 = rep(NA_real_, times = B),
                   psi_Y = rep(NA_real_, times = B), se_psi_Y = rep(NA_real_, times = B),
                   cv_star = rep(NA_real_, times = B), se_cv_star = rep(NA_real_, times = B),
                   cv = rep(NA_real_, times = B), se_cv = rep(NA_real_, times = B))

  for (b in 1:B) {

    tryCatch({

      dat <- generate_data(N = n, par = params, exchangeable = (params$delta == 0))

      # search 31 log-spaced lambda values from 0.01 to 1000
      sel <- select_best_penalty(dat$study0, dat$study1,
                                 k_folds = k_folds, scaling_factor_val = scaling_factor_val,
                                 penalty_grid = lambda_grid,
                                 pA_target = pA_target, pA_source = pA_source)

      fit <- cv_estimator_new(dat$study0, dat$study1,
                              lambda = sel$best, scaling_factor = scaling_factor_val,
                              pA_target = pA_target, pA_source = pA_source)

      n_tot <- nrow(dat$study0) + nrow(dat$study1)
      se_psi_Y <- sqrt(var(fit$eif_Y)/n_tot)

      ec[b,] <- c(sel$best, as.numeric(sel$used_fallback), fit$b_hat,
                  nrow(dat$study1), nrow(dat$study0),
                  fit$psi_naive, se_psi_Y,
                  fit$cv_star, fit$se_cv_star,
                  fit$psi_cv, fit$se_cv)

    }, error = function(e) {
      warning(sprintf("Error at n=%d, b=%d: %s", n, b, conditionMessage(e)))
    })

  }

  cover <- function(est, se) mean(abs(est - true_psi) <= z_value*se, na.rm = TRUE)
  mcse <- function(x) sd(x, na.rm = TRUE)/sqrt(sum(!is.na(x)))

  out <- data.frame(n = n,
                    # mse
                    mse_psi_Y_nonex = mean((ec$psi_Y - true_psi)^2, na.rm = TRUE),
                    mse_cv_star_nonex = mean((ec$cv_star - true_psi)^2, na.rm = TRUE),
                    mse_cv_nonex = mean((ec$cv - true_psi)^2, na.rm = TRUE),
                    # bias and monte carlo standard errors
                    bias_psi_Y_nonex = mean(ec$psi_Y - true_psi, na.rm = TRUE),
                    bias_cv_star_nonex = mean(ec$cv_star - true_psi, na.rm = TRUE),
                    bias_cv_nonex = mean(ec$cv - true_psi, na.rm = TRUE),
                    mcse_bias_psi_Y_nonex = mcse(ec$psi_Y),
                    mcse_bias_cv_star_nonex = mcse(ec$cv_star),
                    mcse_bias_cv_nonex = mcse(ec$cv),
                    # coverage
                    coverage_psi_Y = cover(ec$psi_Y, ec$se_psi_Y),
                    coverage_cv_star = cover(ec$cv_star, ec$se_cv_star),
                    coverage_cv = cover(ec$cv, ec$se_cv),
                    mean_se_psi_Y = mean(ec$se_psi_Y, na.rm = TRUE),
                    mean_se_cv = mean(ec$se_cv, na.rm = TRUE),
                    mean_se_cv_star = mean(ec$se_cv_star, na.rm = TRUE),
                    # sample split and tuning diagnostics
                    mean_psi_Y = mean(ec$psi_Y, na.rm = TRUE),
                    mean_cv_star = mean(ec$cv_star, na.rm = TRUE),
                    mean_cv = mean(ec$cv, na.rm = TRUE),
                    mean_n1 = mean(ec$n1, na.rm = TRUE),
                    mean_n0 = mean(ec$n0, na.rm = TRUE),
                    median_best_lambda = median(ec$best_lambda, na.rm = TRUE),
                    prop_lambda_at_min = mean(ec$best_lambda <= min(lambda_grid) + 1e-12, na.rm = TRUE),
                    prop_lambda_at_max = mean(ec$best_lambda >= max(lambda_grid) - 1e-12, na.rm = TRUE),
                    prop_b_zero = mean(ec$b_hat == 0, na.rm = TRUE),
                    prop_fallback = mean(ec$used_fallback, na.rm = TRUE),
                    successful_runs = sum(!is.na(ec$cv)))

  return(out)

}

### Run Simulation

for (gamma_index in seq_along(gamma3_grid)) {

  gamma3_val <- gamma3_grid[gamma_index]
  set.seed(gamma3_seeds[gamma_index])

  all_res <- mclapply(delta_grid, function(delta_val) {

    params <- c(base_params, list(alpha0_S = alpha0_val, alpha1_S = alpha1_val,
                                  delta = delta_val, gamma3 = gamma3_val, sigmaZ = sigmaZ_val))
    pA_target <- if (use_known_propensity) params$p_A1 else NULL
    pA_source <- if (use_known_propensity) params$p_A0 else NULL

    true_psi <- compute_true_ate(params, exchangeable = (delta_val == 0))

    out <- do.call(rbind, lapply(sample_sizes, function(n) {
      run_cell(params, n, true_psi, pA_target, pA_source)
    }))
    out$delta <- delta_val
    out$gamma3 <- gamma3_val
    out$true_psi <- true_psi
    out

  }, mc.cores = n_cores, mc.set.seed = TRUE)

  failed <- vapply(all_res, function(x) inherits(x, "try-error") || is.null(x), logical(1))

  if (any(failed))
    stop(sprintf("gamma3=%g delta cells failed: ", gamma3_val), paste(delta_grid[failed], collapse = ", "))

  res <- bind_rows(all_res) %>% arrange(delta, n)
  saveRDS(res, file = paste0(dir_out, "sim_tune_gamma3_", gamma3_val, ".rds"))

  print(paste0("Fit Complete: gamma3 = ", gamma3_val))

}
