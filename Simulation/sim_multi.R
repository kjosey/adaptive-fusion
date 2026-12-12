###############################################################################
# PURPOSE: multivariate simulation with two shared secondary outcomes (Figure S4)
# BY: Keith Barnatchez
###############################################################################

library(dplyr)
library(parallel)

source("Functions/utils.R")
source("Functions/simulate.R")
source("Functions/multivariate.R")

# usage: Rscript Simulation/sim_multi.R [n_cores] [B]
args <- commandArgs(trailingOnly = TRUE)

# save output
dir_out = 'Output/'

# fixed parameters
base_params <- list(p_A1 = 0.45, p_A0 = 0.55,
                    alpha0_S = 0.2, alpha1_S = 0.5,
                    beta0_z = c(1, -1),
                    beta1_z = c(1, 0.5),
                    beta2_z = c(1, -0.5),
                    beta3_z = c(1, 0.5),
                    gamma0 = 0.2, gamma1 = 2, gamma2 = 0.1,
                    sigmaZ = 1.5, sigmaY = 0.3)

n_X <- 5
rho_Z <- 0.4
z_cols <- c("Z1", "Z2")
raw_y_loading <- c(1, 0.5)
base_params$y_loading <- normalize_y_loading(raw_y_loading, equicorrelation_matrix(length(z_cols), rho_Z))

# simulation settings
sample_sizes <- c(100, 250, 500, 1000, 2000)
gamma_grid <- c(0.25, 0.5, 1)
B_default <- 1000
k_folds <- 5
nominal_level <- 0.95

# scenarios (joint violations at every gamma, one violated outcome at gamma = 0.5)
joint_scenarios <- data.frame(scenario_id = c("joint_0", "joint_0.1", "joint_0.75", "joint_1.25", "joint_2"),
                              scenario_label = c("Transportable", "Small violation", "Moderate violation",
                                                 "Large violation", "Severe violation"),
                              delta1 = c(0, 0.1, 0.75, 1.25, 2),
                              delta2 = c(0, 0.1, 0.75, 1.25, 2),
                              stringsAsFactors = FALSE)

mixed_scenarios <- data.frame(scenario_id = c("z1_0.75", "z2_0.75"),
                              scenario_label = c("Z1 violation", "Z2 violation"),
                              delta1 = c(0.75, 0),
                              delta2 = c(0, 0.75),
                              stringsAsFactors = FALSE)

simulation_scenarios <- bind_rows(transform(joint_scenarios, gamma_scope = "all"),
                                  transform(mixed_scenarios, gamma_scope = "default"))

### Simulation Functions

# seed shared across violation patterns
replicate_seed <- function(gamma_index, n_index, rep) {

  return(as.integer(100000 + gamma_index*10000 + n_index*1000 + rep))

}

# placeholder row for one replicate
empty_replication <- function(n, rep, gamma_scale, scenario) {

  out <- data.frame(n = n, rep = rep, gamma_scale = gamma_scale,
                    scenario_id = scenario$scenario_id,
                    scenario_label = scenario$scenario_label,
                    delta1 = scenario$delta1, delta2 = scenario$delta2,
                    true_psi = NA_real_, n1 = NA_real_, n0 = NA_real_,
                    best_lambda = NA_real_, used_fallback = NA_real_, valid_folds = NA_real_,
                    covariance_rank = NA_real_, covariance_condition = NA_real_,
                    solver_converged = NA_real_, kkt_violation = NA_real_,
                    psi_target = NA_real_, se_target = NA_real_,
                    psi_adaptive = NA_real_, se_adaptive = NA_real_,
                    psi_fixed = NA_real_, se_fixed = NA_real_,
                    b1 = NA_real_, b2 = NA_real_, d1 = NA_real_, d2 = NA_real_,
                    successful = FALSE, error = NA_character_,
                    stringsAsFactors = FALSE)

  return(out)

}

# fit the target-only, fixed CV, and adaptive CV estimators to one replicate
run_replication <- function(n, rep, params, true_psi, scenario,
                            gamma_index, n_index) {

  out <- empty_replication(n, rep, params$gamma_scale, scenario)
  out$true_psi <- true_psi

  out <- tryCatch({

    # reuse the same random numbers across violation patterns
    set.seed(replicate_seed(gamma_index, n_index, rep))
    dat <- generate_multivariate_data(n, params, delta_z = c(scenario$delta1, scenario$delta2),
                                      n_X = n_X, rho_Z = rho_Z, z_cols = z_cols)
    fit <- fit_adaptive_multivariate_ate(dat$study0, dat$study1, z_cols = z_cols,
                                         k_folds = k_folds, penalty_grid = lambda_grid,
                                         pA_target = params$p_A1, pA_source = params$p_A0)

    out$n1 <- nrow(dat$study1)
    out$n0 <- nrow(dat$study0)
    out$best_lambda <- fit$selection$best
    out$used_fallback <- as.numeric(fit$selection$used_fallback)
    out$valid_folds <- fit$selection$valid_folds
    out$covariance_rank <- fit$base$covariance_rank
    out$covariance_condition <- fit$base$covariance_condition
    out$solver_converged <- as.numeric(fit$adaptive$converged)
    out$kkt_violation <- fit$adaptive$kkt_violation
    out$psi_target <- fit$base$psi_target
    out$se_target <- fit$base$se_target
    out$psi_adaptive <- fit$adaptive$psi_adaptive
    out$se_adaptive <- fit$adaptive$se_adaptive
    out$psi_fixed <- fit$base$psi_unpenalized
    out$se_fixed <- fit$base$se_unpenalized
    out$b1 <- fit$adaptive$b[1]
    out$b2 <- fit$adaptive$b[2]
    out$d1 <- fit$base$d[1]
    out$d2 <- fit$base$d[2]
    out$successful <- all(is.finite(c(out$psi_target, out$se_target, out$psi_adaptive,
                                      out$se_adaptive, out$psi_fixed, out$se_fixed))) &&
      isTRUE(fit$adaptive$converged)
    out

  }, error = function(e) {
    out$error <- conditionMessage(e)
    out
  })

  return(out)

}

# run B replicates of one gamma, scenario, and sample size cell
run_simulation_cell <- function(n, B, params, true_psi, scenario,
                                gamma_index, n_index) {

  out <- bind_rows(lapply(seq_len(B), function(rep) {
    run_replication(n, rep, params, true_psi, scenario, gamma_index, n_index)
  }))

  return(out)

}

# mse, bias, coverage, and selection summaries by cell
summarize_multivariate_draws <- function(draws) {

  z_value <- qnorm(1 - (1 - nominal_level)/2)

  out <- draws %>%
    group_by(gamma_scale, scenario_id, scenario_label, delta1, delta2, n) %>%
    summarize(true_psi = first(true_psi),
              successful_runs = sum(successful),
              failed_runs = sum(!successful),
              mse_target = mean((psi_target - true_psi)^2, na.rm = TRUE),
              mse_adaptive = mean((psi_adaptive - true_psi)^2, na.rm = TRUE),
              mse_fixed = mean((psi_fixed - true_psi)^2, na.rm = TRUE),
              bias_target = mean(psi_target - true_psi, na.rm = TRUE),
              bias_adaptive = mean(psi_adaptive - true_psi, na.rm = TRUE),
              bias_fixed = mean(psi_fixed - true_psi, na.rm = TRUE),
              mcse_bias_target = sd(psi_target, na.rm = TRUE)/sqrt(sum(is.finite(psi_target))),
              mcse_bias_adaptive = sd(psi_adaptive, na.rm = TRUE)/sqrt(sum(is.finite(psi_adaptive))),
              mcse_bias_fixed = sd(psi_fixed, na.rm = TRUE)/sqrt(sum(is.finite(psi_fixed))),
              coverage_target = mean(abs(psi_target - true_psi) <= z_value*se_target, na.rm = TRUE),
              coverage_adaptive = mean(abs(psi_adaptive - true_psi) <= z_value*se_adaptive, na.rm = TRUE),
              coverage_fixed = mean(abs(psi_fixed - true_psi) <= z_value*se_fixed, na.rm = TRUE),
              mean_se_target = mean(se_target, na.rm = TRUE),
              mean_se_adaptive = mean(se_adaptive, na.rm = TRUE),
              mean_se_fixed = mean(se_fixed, na.rm = TRUE),
              median_best_lambda = median(best_lambda, na.rm = TRUE),
              prop_lambda_at_min = mean(best_lambda <= min(lambda_grid) + 1e-12, na.rm = TRUE),
              prop_lambda_at_max = mean(best_lambda >= max(lambda_grid) - 1e-12, na.rm = TRUE),
              prop_b1_zero = mean(abs(b1) <= 1e-10, na.rm = TRUE),
              prop_b2_zero = mean(abs(b2) <= 1e-10, na.rm = TRUE),
              prop_fallback = mean(used_fallback, na.rm = TRUE),
              min_valid_folds = min(valid_folds, na.rm = TRUE),
              max_kkt_violation = max(kkt_violation, na.rm = TRUE),
              median_condition = median(covariance_condition, na.rm = TRUE),
              .groups = "drop")

  return(out)

}

# run every cell and save the draws, summaries, truths, and settings
run_multivariate_simulation <- function(B = B_default, n_cores = 1,
                                        results_dir = dir_out) {

  stopifnot(B >= 1, n_cores >= 1)
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  RNGkind("L'Ecuyer-CMRG")

  truth <- lapply(seq_along(gamma_grid), function(g) {
    params <- c(base_params, list(gamma_scale = gamma_grid[g]))
    set.seed(8000 + g)
    compute_true_multivariate_ate(params, N = 1e6, n_X = n_X)
  })
  names(truth) <- as.character(gamma_grid)

  cells <- list()
  cell_i <- 0L

  for (g in seq_along(gamma_grid)) {

    scenarios_g <- simulation_scenarios[simulation_scenarios$gamma_scope == "all" |
                                          (simulation_scenarios$gamma_scope == "default" & gamma_grid[g] == 0.5),,
                                        drop = FALSE]

    for (s in seq_len(nrow(scenarios_g))) {
      for (ni in seq_along(sample_sizes)) {
        cell_i <- cell_i + 1L
        cells[[cell_i]] <- list(gamma_index = g, n_index = ni,
                                gamma_scale = gamma_grid[g], n = sample_sizes[ni],
                                scenario = scenarios_g[s,,drop = FALSE])
      }
    }

  }

  run_one_cell <- function(cell) {

    params <- c(base_params, list(gamma_scale = cell$gamma_scale))
    ans <- run_simulation_cell(cell$n, B, params, truth[[as.character(cell$gamma_scale)]],
                               cell$scenario, cell$gamma_index, cell$n_index)
    print(paste0("Fit Complete: gamma = ", cell$gamma_scale, ", ",
                 cell$scenario$scenario_id, ", n = ", cell$n))
    return(ans)

  }

  draws_list <- if (n_cores == 1) {
    lapply(cells, run_one_cell)
  } else {
    mclapply(cells, run_one_cell, mc.cores = n_cores, mc.set.seed = FALSE)
  }

  failed_cells <- vapply(draws_list, inherits, logical(1), what = "try-error")

  if (any(failed_cells))
    stop("simulation cells failed")

  draws <- bind_rows(draws_list) %>% arrange(gamma_scale, scenario_id, n, rep)
  summaries <- summarize_multivariate_draws(draws)

  result <- list(draws = draws,
                 summaries = summaries,
                 truth = unlist(truth),
                 settings = list(B = B, sample_sizes = sample_sizes, gamma_grid = gamma_grid,
                                 k_folds = k_folds, lambda_grid = lambda_grid,
                                 n_X = n_X, rho_Z = rho_Z, z_cols = z_cols,
                                 y_loading = base_params$y_loading,
                                 nominal_level = nominal_level,
                                 scenarios = simulation_scenarios))

  saveRDS(result, file = paste0(results_dir, "sim_multi.rds"))
  return(invisible(result))

}

### Run Simulation

detected <- detectCores()
default_cores <- if (is.na(detected)) 1 else max(1, detected - 2)
n_cores <- if (length(args) >= 1) as.integer(args[1]) else default_cores
B <- if (length(args) >= 2) as.integer(args[2]) else B_default
stopifnot(is.finite(n_cores), n_cores >= 1, is.finite(B), B >= 1)

run_multivariate_simulation(B = B, n_cores = n_cores)
