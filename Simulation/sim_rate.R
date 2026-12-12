###############################################################################
# PURPOSE: univariate simulation over fixed penalty rates lambda = c*n1^nu (Figure S1)
# BY: Nannan Wang and Keith Barnatchez
###############################################################################

library(dplyr)

source("Functions/utils.R")
source("Functions/simulate.R")
source("Functions/univariate.R")
set.seed(2025)

# save output
dir_out = 'Output/'

# fixed parameters
base_params <- list(p_A1 = 0.45, p_A0 = 0.55,
                    beta0 = 1.0, beta1 = 1.0, beta2 = 1.0, beta3 = 1.0,
                    gamma0 = 0.2, gamma1 = 2.0, gamma2 = 0.1,
                    sigmaY = 0.3)

# use the known randomization probabilities from both trials
use_known_propensity <- TRUE

# scenarios (gamma3 = 0.5 gives a partial R-squared of about 86.2% for Z)
scenarios <- expand.grid(delta = c(0, 0.1, 0.75, 1.25, 2), gamma3 = 0.5,
                         alpha0_S = 0.2, alpha1_S = 0.5, sigmaZ = 1.5,
                         scaling_factor = 10)

# rate exponents strictly inside (0, 1/2)
nu_grid <- c(0.1, 0.2, 0.3, 0.4, 0.45)
sample_sizes <- c(100, 250, 500, 1000, 2000)
B <- 1000

# violation label for the source study shift
get_delta_label <- function(delta_val) {

  if (delta_val == 0)
    return("Transportable")

  severity <- c("0.1" = "Small", "0.75" = "Moderate", "1.25" = "Large", "2" = "Severe")
  return(sprintf("%s violation", severity[as.character(delta_val)]))

}

### Run Simulation

# generate each data set once and re-penalize the fitted estimator over nu
results <- vector("list", nrow(scenarios))

for (i in 1:nrow(scenarios)) {

  scenario <- scenarios[i,]
  params <- c(base_params, list(alpha0_S = scenario$alpha0_S,
                                alpha1_S = scenario$alpha1_S,
                                delta = scenario$delta,
                                gamma3 = scenario$gamma3,
                                sigmaZ = scenario$sigmaZ))

  pA_target <- if (use_known_propensity) params$p_A1 else NULL
  pA_source <- if (use_known_propensity) params$p_A0 else NULL

  # true target ATE
  true_psi <- compute_true_ate(params, exchangeable = scenario$delta == 0)

  row_list <- vector("list", length(sample_sizes)*B)
  row_i <- 0

  for (n in sample_sizes) {
    for (b in 1:B) {

      res <- tryCatch({

        dat_nonex <- generate_data(N = n, par = params, exchangeable = FALSE)
        base_nonex <- cv_estimator_new(dat_nonex$study0, dat_nonex$study1,
                                       scaling_factor = scenario$scaling_factor,
                                       pA_target = pA_target, pA_source = pA_source)

        do.call(rbind, lapply(nu_grid, function(nu) {
          pen_nonex <- apply_penalty(base_nonex, nu, scenario$scaling_factor)
          data.frame(n = n, nu = nu, rep = b,
                     n1_nonex = nrow(dat_nonex$study1), n0_nonex = nrow(dat_nonex$study0),
                     value = c(base_nonex$psi_naive, pen_nonex$psi_cv, base_nonex$cv_star),
                     estimator = c("psi_Y_nonex", "cv_nonex", "cv_star_nonex"))
        }))

      }, error = function(e) {
        warning(sprintf("error at n=%d, b=%d: %s", n, b, e$message))
        NULL
      })

      if (!is.null(res)) {
        row_i <- row_i + 1
        row_list[[row_i]] <- res
      }

    }
  }

  results[[i]] <- bind_rows(row_list[seq_len(row_i)]) %>%
    mutate(delta = scenario$delta,
           gamma3 = scenario$gamma3,
           delta_label = get_delta_label(scenario$delta),
           true_psi = true_psi)

  print(paste0("Fit Complete: delta = ", scenario$delta))

}

saveRDS(bind_rows(results), file = paste0(dir_out, "sim_rate.rds"))
