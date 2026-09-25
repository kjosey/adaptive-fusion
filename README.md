Adaptive Data Fusion with Misaligned Outcomes Using Control Variates
=====================================================================

Replication code for the simulation studies and the ADAPT/CASA application. The primary outcome `Y` is observed only in the target study (S = 1), while a source study (S = 0) shares the covariates `X` and one or more secondary outcomes `Z`. The adaptive control variate estimator augments the target-only AIPW estimate of the ATE with the discrepancy between the target study estimate of the effect on `Z` and the estimate transported from the source study. A penalized, soft-thresholded coefficient shrinks the correction to zero when that discrepancy signals a violation of transportability, so the estimator reverts to the target-only estimator.

## [`Functions`](Functions)

- [`utils.R`](Functions/utils.R): Helpers shared by both estimator libraries, including the covariate formula builders and the grid of 31 log-spaced candidate penalties (0.01 to 1000).
- [`simulate.R`](Functions/simulate.R): Data-generating processes for one secondary outcome (`generate_data()`) and for K correlated secondary outcomes (`generate_multivariate_data()`), along with the Monte Carlo target ATEs used as the truth in each simulation.
- [`univariate.R`](Functions/univariate.R): Estimators for one shared secondary outcome. `cv_estimator_new()` returns the target-only, fixed control variate (`b = v/w`), and adaptive control variate (soft-thresholded `b`) estimates with influence-function standard errors. `select_best_penalty()` selects the penalty by five-fold train-validation MSE.
- [`multivariate.R`](Functions/multivariate.R): Estimators for K shared secondary outcomes. `fit_multivariate_base()` computes every penalty-independent quantity (including a pseudoinverse solve for the fixed coefficients), `solve_multivariate_penalty()` runs the weighted coordinate descent from Appendix F with penalty weights `d_k^2/sqrt(V_kk)`, and `fit_adaptive_multivariate_ate()` selects the penalty by five-fold train-validation MSE and refits on all observations. Optional `baseline_cols` add each outcome's own baseline to that outcome's regression (used in the application only).
- [`plot_style.R`](Functions/plot_style.R): Estimator labels, colors, shapes, and violation labels shared by every figure.

## [`Simulation`](Simulation)

- [`sim_rate.R`](Simulation/sim_rate.R): One secondary outcome with the penalty fixed at `lambda = c*n1^nu` over a grid of rates `nu`. Each data set is generated once and re-penalized over `nu`. Writes `Output/sim_rate.rds` (Figure 1).
- [`sim_tune.R`](Simulation/sim_tune.R): One secondary outcome with the penalty selected by five-fold train-validation MSE, for `gamma3 = 0.25, 0.5, 1`. Writes one `Output/sim_tune_gamma3_*.rds` per `gamma3` (Figure 2 and its sensitivity figures). The optional argument sets the number of cores.
- [`sim_multi.R`](Simulation/sim_multi.R): Two shared secondary outcomes under joint violations at every `gamma` and single-outcome violations at `gamma = 0.5`. Writes `Output/sim_multi.rds` (appendix). The optional arguments set the number of cores and `B`.

## [`Analysis`](Analysis)

- [`config.R`](Analysis/config.R): Paths to the trial data and the analytic options (directions, ADAPT populations, covariates, scoring, lambda folds, imputations).
- [`clean_data.R`](Analysis/clean_data.R): Cleans ADAPT and CASA into one row per patient with harmonized covariates, 6-month change scores (primary: FACT-G or KCCQ; secondary: PHQ-8 and GAD-7), and baseline levels. Writes the per-study analytic files `adapt_hf.csv`, `adapt_all.csv`, and `casa.csv`.
- [`fit_application.R`](Analysis/fit_application.R): Imputes missing covariates with `mice` (m = 20, once per study role), fits the three estimators to every setup with the multivariate library, and pools across imputations by Rubin's rules. Writes `Output/application_results.csv` and `Output/application.RData`.

## [`Plots`](Plots)

- [`plot_rate.R`](Plots/plot_rate.R): MSE by source study shift and penalty rate (Figure 1), plus the average target and source sample sizes.
- [`plot_tune.R`](Plots/plot_tune.R): Relative MSE, percent bias, coverage, and interval width with the selected penalty (Figure 2). Pass `0.25` or `1` to draw the `gamma3` sensitivity figures.
- [`plot_multi.R`](Plots/plot_multi.R): Performance under joint and mixed violations, and the probability that each coefficient is shrunk to zero (appendix).
- [`plot_application.R`](Plots/plot_application.R): Application estimates with 95% confidence intervals and the variance reduction relative to the target-only estimator.

## Data Availability

The ADAPT and CASA trial data are not included in this repository. [`config.R`](Analysis/config.R) points to local copies under `~/Documents/Data Fusion/Data/`. Adjust those paths to run the application.

Bekelman DB, Feser W, Morgan B, et al. (2024). Nurse and social worker palliative telecare team and quality of life in patients with COPD, heart failure, or interstitial lung disease: the ADAPT randomized clinical trial. *JAMA*.

Bekelman DB, Allen LA, McBryde CF, et al. (2018). Effect of a collaborative care intervention vs usual care on health status of patients with chronic heart failure: the CASA randomized clinical trial. *JAMA Internal Medicine*.

## Authors

Nannan Wang, Kevin P. Josey, David B. Bekelman, and Keith Barnatchez.
