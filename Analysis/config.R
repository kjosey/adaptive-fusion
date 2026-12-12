###############################################################################
# PURPOSE: paths and analytic options for the ADAPT/CASA application
# BY: Kevin Josey
###############################################################################

# load/save data (trial data are not part of the repository)
dir_raw = '~/Documents/Data Fusion/Data/Raw/'
dir_cov = '~/Documents/Data Fusion/Data/Clean/Data/'
dir_data = '~/Documents/Data Fusion/Data/'
dir_out = 'Output/'
dir_fig = 'Figures/'

# raw trial files (the ADAPT covariate extract adds sex and comorbidities for the same 306 patients)
adapt_raw <- paste0(dir_raw, "adapt_analytic.sas7bdat")
adapt_cov <- paste0(dir_cov, "adapt_analytic_all_f_3_20_23.sas7bdat")
casa_raw <- paste0(dir_raw, "casa_merge.dta")

### Analytic Options

# ADAPT populations as sets of enrolling disease groups ("hf" aligns with CASA and "all" keeps every indication)
adapt_groups <- list(hf = c("CHF Only", "COPD and CHF"),
                     all = c("CHF Only", "COPD and CHF", "COPD Only", "ILD"))
adapt_populations <- c("hf", "all")

# directions: ADAPT target with CASA source, and CASA target with ADAPT source
directions <- c("adapt_primary", "casa_primary")

# target primary outcome by direction (FACT-G change in ADAPT, KCCQ-23 overall summary change in CASA)
primary_outcome <- c(adapt_primary = "factg", casa_primary = "kccq")

# harmonized covariates (female and hispanic are too rare in ADAPT-HF to support the outcome models)
covariates <- c("age", "nonwhite", "married", "dep", "smoke", "htn", "dm",
                "mi", "pci", "cabg", "afib", "copd", "bmi")

# prorate questionnaire scores when at least this fraction of items is present
score_min_present <- 0.75

# lambda selection folds (the lambda grid is in Functions/utils.R)
cv_k_folds <- 5
analysis_seed <- 517

# multiple imputation of missing covariates
n_imputations <- 20
impute_seed <- 2024
