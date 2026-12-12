###############################################################################
# PURPOSE: fit the target only, fixed CV, and adaptive CV estimators to every
#          (direction, ADAPT population) setup, pooling over imputations
# BY: Kevin Josey
###############################################################################

library(mice)

source("Analysis/config.R")
source("Functions/utils.R")
source("Functions/multivariate.R")

# control variates, library covariate names (X1, ..., Xp), and outcome-matched baselines
z_cols <- c("Z1", "Z2")
x_cols <- paste0("X", seq_along(covariates))
baseline_cols <- c(Y = "Y_base", Z1 = "Z1_base", Z2 = "Z2_base")

### Helper Functions

# read one analytic file
load_study <- function(name) read.csv(paste0(dir_data, name, ".csv"))

# multiply impute the covariates (prim adds the primary and its baseline to the target role model)
impute_covariates <- function(df, prim = NULL) {

  aux <- c(covariates, "A", z_cols, paste0(z_cols, "_base"))
  if (!is.null(prim)) aux <- c(aux, prim, paste0(prim, "_base"))

  if (!anyNA(df[aux]))
    return(rep(list(df), times = n_imputations)) # nothing to impute

  imp <- mice(df[aux], m = n_imputations, printFlag = FALSE, seed = impute_seed)
  return(lapply(seq_len(n_imputations), function(i) { df[aux] <- complete(imp, i); df }))

}

# rename the covariates to the names the estimator library expects
to_library <- function(df) {

  names(df)[match(covariates, names(df))] <- x_cols
  return(df)

}

# pooled (Rubin) fit for one direction and ADAPT population
fit_config_mi <- function(direction, pop, imps_target, imps_source) {

  prim <- primary_outcome[[direction]]

  if (direction == "adapt_primary") {
    tgt <- paste0("adapt_", pop)
    src <- "casa"
    tlab <- toupper(sub("_", "-", paste0("ADAPT_", pop)))
    slab <- "CASA"
  } else {
    tgt <- "casa"
    src <- paste0("adapt_", pop)
    tlab <- "CASA"
    slab <- toupper(sub("_", "-", paste0("ADAPT_", pop)))
  }

  set.seed(analysis_seed) # fold assignment in the lambda selection

  per <- lapply(seq_len(n_imputations), function(i) {

    target <- imps_target[[tgt]][[i]]
    source_study <- imps_source[[src]][[i]]
    target$Y <- target[[prim]]
    target$Y_base <- target[[paste0(prim, "_base")]]
    study1 <- to_library(target) # rows missing the primary were dropped before imputation
    study0 <- to_library(source_study)

    f <- fit_adaptive_multivariate_ate(study0, study1, z_cols = z_cols,
                                       k_folds = cv_k_folds, baseline_cols = baseline_cols)

    data.frame(lambda = f$selection$best, n1 = nrow(study1), n0 = nrow(study0),
               psi_Y = f$base$psi_target, se_Y = f$base$se_target,
               psi_cv = f$adaptive$psi_adaptive, se_cv = f$adaptive$se_adaptive,
               psi_cv_star = f$base$psi_unpenalized, se_cv_star = f$base$se_unpenalized)

  })

  M <- do.call(rbind, per)

  # rubin's rules across imputations
  pool <- function(est, se) {

    qbar <- mean(M[[est]])
    ubar <- mean(M[[se]]^2)
    b <- var(M[[est]])
    return(c(est = qbar, se = sqrt(ubar + (1 + 1/n_imputations)*b)))

  }

  out <- list(target = tlab, source = slab,
              outcome = if (prim == "kccq") "KCCQ change" else "FACT-G change",
              n1 = M$n1[1], n0 = M$n0[1], lambda = stats::median(M$lambda),
              psi_Y = pool("psi_Y", "se_Y"), psi_cv = pool("psi_cv", "se_cv"),
              psi_cv_star = pool("psi_cv_star", "se_cv_star"))

  return(out)

}

# one row of the results table
format_config <- function(direction, pop, o) {

  out <- data.frame(direction = direction, pop = pop, target = o$target, source = o$source,
                    n1 = o$n1, n0 = o$n0, lambda = o$lambda,
                    `Target Only Estimate` = o$psi_Y[["est"]], `Target Only SE` = o$psi_Y[["se"]],
                    `Adaptive CV` = o$psi_cv[["est"]], `Adaptive CV SE` = o$psi_cv[["se"]],
                    `Fixed CV` = o$psi_cv_star[["est"]], `Fixed CV SE` = o$psi_cv_star[["se"]],
                    check.names = FALSE)

  return(out)

}

### Multiple Imputation

# impute once per role (the target role drops rows missing the primary and adds the primary to the model)
study_names <- c("casa", paste0("adapt_", adapt_populations))
studies <- setNames(lapply(study_names, load_study), study_names)
prim_key <- ifelse(study_names == "casa", "casa_primary", "adapt_primary")
study_prim <- setNames(primary_outcome[prim_key], study_names)

imps_target <- Map(function(d, prim) impute_covariates(d[!is.na(d[[prim]]),], prim),
                   studies, study_prim)
imps_source <- lapply(studies, impute_covariates)

### Fit Estimators

# ADAPT measured KCCQ only in HF patients, so a KCCQ primary restricts the ADAPT target to the hf population
configs <- expand.grid(direction = directions, pop = adapt_populations,
                       stringsAsFactors = FALSE)
drop <- configs$direction == "adapt_primary" & configs$pop != "hf" &
  primary_outcome[["adapt_primary"]] == "kccq"
configs <- configs[!drop,]

app_fits <- Map(function(d, p) fit_config_mi(d, p, imps_target, imps_source),
                configs$direction, configs$pop)

# results table
results <- do.call(rbind, Map(format_config, configs$direction, configs$pop, app_fits))
num <- vapply(results, is.numeric, FUN.VALUE = logical(1))
results[num] <- lapply(results[num], round, digits = 3)

write.csv(results, paste0(dir_out, "application_results.csv"), row.names = FALSE)
save(app_fits, file = paste0(dir_out, "application.RData"))
