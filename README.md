Adaptive Data Fusion with Misaligned Outcomes Using Control Variates
=====================================================================

This repository contains the replication code for the simulation studies and for the application to the ADAPT and CASA trials. The primary outcome `Y` is observed only in the target study (S = 1). A source study (S = 0) shares the covariates `X` and one or more secondary outcomes `Z` with the target study. The target-only estimator is the augmented inverse probability weighted (AIPW) estimator of the average treatment effect (ATE) in the target study. The adaptive control variate estimator corrects the target-only estimate with the discrepancy between the target study estimate of the effect on `Z` and the estimate transported from the source study. A penalized, soft-thresholded coefficient shrinks the correction to zero when the discrepancy indicates a violation of transportability, so the adaptive estimator reverts to the target-only estimator.

Run every script from the repository root (for example, `Rscript Simulation/sim_tune.R 5` or `Rscript Plots/plot_tune.R 0.25`). The scripts use the dplyr, tidyr, ggplot2, and patchwork packages. The application scripts also use the haven and mice packages.

## [`Functions`](Functions)

- [`utils.R`](Functions/utils.R): Defines the helpers shared by both estimator libraries, including the covariate formula builders and the grid of 31 log-spaced candidate penalties (0.01 to 1000).
- [`simulate.R`](Functions/simulate.R): Generates the data with one secondary outcome (`generate_data()`) or with K correlated secondary outcomes (`generate_multivariate_data()`). Computes the true target ATE of each simulation by Monte Carlo.
- [`univariate.R`](Functions/univariate.R): Estimates the ATE with one shared secondary outcome. `cv_estimator_new()` returns the target-only, fixed control variate (`b = v/w`), and adaptive control variate (soft-thresholded `b`) estimates with influence-function standard errors. `select_best_penalty()` selects the penalty by five-fold train-validation mean squared error (MSE).
- [`multivariate.R`](Functions/multivariate.R): Estimates the ATE with K shared secondary outcomes. `fit_multivariate_base()` computes every quantity that does not depend on the penalty (including a pseudoinverse solve for the fixed coefficients), `solve_multivariate_penalty()` runs the weighted coordinate descent with penalty weights `d_k^2/sqrt(V_kk)`, and `fit_adaptive_multivariate_ate()` selects the penalty by five-fold train-validation MSE and refits on all observations. Only the application uses the optional argument `baseline_cols`, which adds the baseline of each outcome to the regression for that outcome.
- [`plot_style.R`](Functions/plot_style.R): Defines the estimator labels, colors, shapes, line types, and violation labels shared by every figure.

## [`Simulation`](Simulation)

- [`sim_rate.R`](Simulation/sim_rate.R): Simulates one secondary outcome with the penalty fixed at `lambda = c*n1^nu` over a grid of rates `nu`. Each data set is generated once and penalized at every value of `nu`. Writes `Output/sim_rate.rds` (Figure S1).
- [`sim_tune.R`](Simulation/sim_tune.R): Simulates one secondary outcome with the penalty selected by five-fold train-validation MSE, for `gamma3` equal to 0.25, 0.5, and 1. Writes one `Output/sim_tune_gamma3_*.rds` per `gamma3` (Figure 1 for `gamma3 = 0.5` and Figures S2 and S3 for 0.25 and 1). The optional argument sets the number of cores.
- [`sim_multi.R`](Simulation/sim_multi.R): Simulates two shared secondary outcomes under joint violations at every `gamma` and under single-outcome violations at `gamma = 0.5`. Writes `Output/sim_multi.rds` (Figure S4). The optional arguments set the number of cores and `B`. The saved results use `B = 100` (`Rscript Simulation/sim_multi.R 5 100`).

## [`Analysis`](Analysis)

- [`config.R`](Analysis/config.R): Sets the paths to the trial data and the analytic options: the directions, the ADAPT populations as sets of enrolling disease groups, the covariates, the scoring rule, the lambda folds, and the imputations.
- [`clean_data.R`](Analysis/clean_data.R): Cleans ADAPT and CASA into one row per patient with harmonized covariates, baseline levels, and 6-month change scores. The primary outcome is the Functional Assessment of Cancer Therapy-General (FACT-G) when ADAPT is the target and the Kansas City Cardiomyopathy Questionnaire (KCCQ) when CASA is the target. The secondary outcomes are the eight-item Patient Health Questionnaire (PHQ-8) and the seven-item Generalized Anxiety Disorder scale (GAD-7). Writes one analytic file per ADAPT population (`adapt_hf.csv` and `adapt_all.csv`) and `casa.csv`.
- [`fit_application.R`](Analysis/fit_application.R): Completes the missing covariates by multiple imputation with chained equations (`mice`, 20 imputations, once per study role), fits the three estimators to every combination of direction and ADAPT population with the multivariate library, and pools the estimates across imputations by Rubin's rules. Writes `Output/application_results.csv` and `Output/application.RData`.

## [`Plots`](Plots)

- [`plot_rate.R`](Plots/plot_rate.R): Plots the MSE by source study shift and penalty rate (Figure S1) and saves the average target and source sample sizes.
- [`plot_tune.R`](Plots/plot_tune.R): Plots the relative MSE, percent bias, coverage, and interval width with the selected penalty (Figure 1). The argument `0.25` or `1` draws Figure S2 or S3.
- [`plot_multi.R`](Plots/plot_multi.R): Plots the performance under joint and mixed violations (Figure S4) and the probability that each coefficient equals zero.
- [`plot_application.R`](Plots/plot_application.R): Plots the application estimates with 95% confidence intervals and the variance reduction relative to the target-only estimator.

Figures are written to `Figures/`.

## [`Output`](Output)

- [`sim_rate.rds`](Output/sim_rate.rds): Contains the results of `sim_rate.R` (1,000 replications per setting).
- [`sim_tune_gamma3_0.25.rds`](Output/sim_tune_gamma3_0.25.rds), [`sim_tune_gamma3_0.5.rds`](Output/sim_tune_gamma3_0.5.rds), [`sim_tune_gamma3_1.rds`](Output/sim_tune_gamma3_1.rds): Contain the results of `sim_tune.R` (1,000 replications per setting).
- [`sim_multi.rds`](Output/sim_multi.rds): Contains the results of `sim_multi.R` (100 replications per setting).

The plotting scripts read these files, so the simulation figures can be redrawn without rerunning the simulations. `fit_application.R` writes the application results to the same folder.

## Data Availability

The ADAPT and CASA trial data are not included in this repository. [`config.R`](Analysis/config.R) sets the paths to local copies under `~/Documents/Data Fusion/Data/`. Adjust those paths to run the application.

Bekelman DB, Feser W, Morgan B, et al. (2024). Nurse and social worker palliative telecare team and quality of life in patients with COPD, heart failure, or interstitial lung disease: the ADAPT randomized clinical trial. *JAMA*.

Bekelman DB, Allen LA, McBryde CF, et al. (2018). Effect of a collaborative care intervention vs usual care on health status of patients with chronic heart failure: the CASA randomized clinical trial. *JAMA Internal Medicine*.

## Authors

Nannan Wang, Kevin P. Josey, David B. Bekelman, and Keith Barnatchez.
