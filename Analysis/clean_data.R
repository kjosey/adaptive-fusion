###############################################################################
# PURPOSE: clean the ADAPT (target, S = 1) and CASA (source, S = 0) trials into
#          per-study analytic files with harmonized covariates and change scores
# BY: Kevin Josey
###############################################################################

library(haven)
library(dplyr)
library(tidyr)

source("Analysis/config.R")

### Helper Functions

# set the "unknown/refused" code (99) to NA
na_99 <- function(x) {

  x <- as.numeric(x)
  x[x == 99] <- NA
  return(x)

}

# covariate recoders with identical numeric codings in ADAPT and CASA
female_ind <- function(x) as.integer(na_99(x) == 2) # 1 = female
hispanic_ind <- function(x) as.integer(na_99(x) == 1) # 1 = hispanic
nonwhite_ind <- function(x) as.integer(na_99(x) != 5) # 5 = white; black is too sparse to stand alone

# binary history flags coerced to 0/1
binary_flag <- function(x) {

  x <- na_99(x)
  x[!(x %in% c(0, 1))] <- NA
  return(x)

}

# membership indicator that preserves NA
in_set <- function(x, vals) {

  x <- na_99(x)
  return(ifelse(is.na(x), NA_integer_, as.integer(x %in% vals)))

}

married_ind <- function(x) in_set(x, c(1, 5)) # married or partnered
eversmoke_ind <- function(x) as.integer(na_99(x) != 0) # ever vs never (0 = never)

# sum a 0-3 item battery, prorated to all items when at least min_present of them are answered
score_items <- function(data, items, min_present = 0.75, valid = 0:3) {

  M <- as.matrix(lapply(data[items], as.numeric) |> as.data.frame())
  M[!(M %in% valid)] <- NA
  k <- length(items)
  present <- rowSums(!is.na(M))
  score <- rowSums(M, na.rm = TRUE)*k/present
  score[present < ceiling(min_present*k)] <- NA_real_
  return(score)

}

# change from baseline to 6 months for ids observed at both (long has columns id, period, value)
change_score <- function(long, name) {

  out <- long |>
    filter(period %in% c("bl", "m6")) |>
    pivot_wider(id_cols = id, names_from = period, values_from = value,
                values_fn = first) |>
    filter(!is.na(bl), !is.na(m6)) |>
    transmute(id, !!name := m6 - bl)

  return(out)

}

# baseline level of an outcome, used to adjust that outcome's own regression
baseline_level <- function(long, name) {

  out <- long |>
    filter(period == "bl") |>
    group_by(id) |>
    summarise(!!name := first(value), .groups = "drop")

  return(out)

}

### ADAPT (target study)

## Outcomes

adapt <- read_sas(adapt_raw) |>
  filter(timepoint %in% c("1: Baseline", "3: 6 Month")) |>
  mutate(period = if_else(timepoint == "1: Baseline", "bl", "m6"))

adapt$phq <- score_items(adapt, paste0("phq_", 1:8), score_min_present)
adapt$gad <- score_items(adapt, paste0("gad_", 1:7), score_min_present)
adapt$kccq <- as.numeric(adapt$KCCQ12) # KCCQ-12 overall summary (HF patients only)

# change scores (primary: FACT-G or KCCQ-12; secondary: PHQ-8 and GAD-7)
long <- function(value_col) transmute(adapt, id = study_id, period, value = .data[[value_col]])
dY <- change_score(long("FACTG"), "factg")
dKc <- change_score(long("kccq"), "kccq")
dZ1 <- change_score(long("phq"), "Z1")
dZ2 <- change_score(long("gad"), "Z2")

# baseline levels
bY <- baseline_level(long("FACTG"), "factg_base")
bKc <- baseline_level(long("kccq"), "kccq_base")
bZ1 <- baseline_level(long("phq"), "Z1_base")
bZ2 <- baseline_level(long("gad"), "Z2_base")

## Covariates

base <- adapt |>
  filter(period == "bl") |>
  group_by(id = study_id) |>
  summarise(A = as.integer(first(group) == "Intervention"), # 1 = palliative care
            disease_group = as.character(first(disease_group_calc)),
            age = first(CDW_calc_age),
            nonwhite = nonwhite_ind(first(demo_race)),
            hispanic = hispanic_ind(first(demo_ethnic)),
            .groups = "drop")

# sex, survey demographics, and comorbidities are absent from the raw file
supp <- read_sas(adapt_cov) |>
  filter(timepoint == "1: Baseline") |>
  group_by(id = study_id) |>
  summarise(female = female_ind(first(demo_sex)),
            married = married_ind(first(demo_relstat)),
            dep = binary_flag(first(crf_bl_hx_dep)),
            smoke = eversmoke_ind(first(demo_smk)),
            htn = binary_flag(first(crf_bl_hx_ht)),
            dm = binary_flag(first(crf_bl_hx_dm)),
            mi = binary_flag(first(crf_bl_hx_mi)),
            pci = binary_flag(first(crf_bl_hx_pci)),
            cabg = binary_flag(first(crf_bl_hx_cabg)),
            afib = binary_flag(first(crf_bl_hx_afib)),
            copd = binary_flag(first(crf_bl_hx_copd)),
            bmi = as.numeric(first(crf_bl_bmi)),
            .groups = "drop")

adapt_clean <- base |>
  left_join(supp, by = "id") |>
  left_join(dY, by = "id") |> left_join(bY, by = "id") |>
  left_join(dKc, by = "id") |> left_join(bKc, by = "id") |>
  left_join(dZ1, by = "id") |> left_join(bZ1, by = "id") |>
  left_join(dZ2, by = "id") |> left_join(bZ2, by = "id") |>
  mutate(study = "ADAPT", S = 1L)

write.csv(adapt_clean, paste0(dir_data, "adapt_clean.csv"), row.names = FALSE, na = "")

### CASA (source study)

## Outcomes

# randomized patients, baseline (timept 1) and 6 months (timept 3)
casa <- read_dta(casa_raw) |>
  filter(studyid < 90000, randomized == 1, timept %in% c(1, 3)) |>
  mutate(period = if_else(timept == 1, "bl", "m6"))

casa$phq <- score_items(casa, sprintf("phq%02d", 1:8), score_min_present)
casa$gad <- score_items(casa, sprintf("gad%02d", 1:7), score_min_present)
casa$kccq <- as.numeric(casa$kccqos) # KCCQ-23 overall summary (pre-scored, 0-100)

# change scores (primary: KCCQ; secondary: PHQ-8 and GAD-7)
long <- function(value_col) transmute(casa, id = studyid, period, value = .data[[value_col]])
dY <- change_score(long("kccq"), "kccq")
dZ1 <- change_score(long("phq"), "Z1")
dZ2 <- change_score(long("gad"), "Z2")

# baseline levels
bY <- baseline_level(long("kccq"), "kccq_base")
bZ1 <- baseline_level(long("phq"), "Z1_base")
bZ2 <- baseline_level(long("gad"), "Z2_base")

## Covariates

# one row per patient with a completed baseline comorbidity CRF
covars <- casa |>
  filter(period == "bl", !is.na(crf_chf)) |>
  group_by(id = studyid) |>
  summarise(A = as.integer(first(arm) == 2), # 2 = intervention
            disease_group = "HF (CASA)",
            age = first(dem_age),
            female = female_ind(first(gender)),
            nonwhite = nonwhite_ind(first(race)),
            hispanic = hispanic_ind(first(ethnic)),
            married = married_ind(first(dem_rel)),
            dep = binary_flag(first(crf_dep)),
            smoke = eversmoke_ind(first(dem_smoke)),
            htn = binary_flag(first(crf_htn)),
            dm = binary_flag(first(crf_dm)),
            mi = binary_flag(first(crf_mi)),
            pci = binary_flag(first(crf_pci)),
            cabg = binary_flag(first(crf_cabg)),
            afib = binary_flag(first(crf_afib)),
            copd = binary_flag(first(crf_copd)),
            bmi = as.numeric(first(crf_bmi)),
            .groups = "drop")

casa_clean <- covars |>
  left_join(dY, by = "id") |> left_join(bY, by = "id") |>
  left_join(dZ1, by = "id") |> left_join(bZ1, by = "id") |>
  left_join(dZ2, by = "id") |> left_join(bZ2, by = "id") |>
  mutate(study = "CASA", S = 0L)

write.csv(casa_clean, paste0(dir_data, "casa_clean.csv"), row.names = FALSE, na = "")

### Analytic Files

adapt <- read.csv(paste0(dir_data, "adapt_clean.csv"))
casa <- read.csv(paste0(dir_data, "casa_clean.csv"))

# treatment and control variates must be observed; missing covariates are imputed in fit_application.R
required <- c("A", "Z1", "Z2", "Z1_base", "Z2_base")
keep_cols <- c(covariates, required)
hf_groups <- c("CHF Only", "COPD and CHF")

analytic <- function(df, keep) {

  d <- df[,c(keep_cols, keep)]
  return(d[complete.cases(d[,required]),])

}

# casa.csv carries kccq; adapt_hf.csv and adapt_all.csv carry factg (and kccq for HF patients)
casa_out <- analytic(casa, c("kccq", "kccq_base"))
write.csv(casa_out, paste0(dir_data, "casa.csv"), row.names = FALSE)

for (pop in adapt_populations) {

  d <- if (pop == "hf") adapt[adapt$disease_group %in% hf_groups,] else adapt
  out <- analytic(d, c("factg", "factg_base", "kccq", "kccq_base"))
  write.csv(out, paste0(dir_data, "adapt_", pop, ".csv"), row.names = FALSE)

}

# covariate dictionary for the record
writeLines(c("covariate", covariates), paste0(dir_data, "covariates.txt"))
