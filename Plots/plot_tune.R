###############################################################################
# PURPOSE: plot relative MSE, percent bias, coverage, and interval width with
#          the penalty selected by train-validation MSE (Figure 2)
# BY: Nannan Wang and Keith Barnatchez
###############################################################################

library(ggplot2)
library(dplyr)
library(tidyr)

source("Functions/plot_style.R")

# usage: Rscript Plots/plot_tune.R [gamma3] (0.5 is Figure 2, 0.25 and 1 are the sensitivity figures)
.args <- commandArgs(trailingOnly = TRUE)
gamma3_plot <- 0.5
if (length(.args) > 0) gamma3_plot <- as.numeric(.args[1])
stopifnot(gamma3_plot %in% c(0.25, 0.5, 1))

# load/save output
dir_out = 'Output/'
dir_fig = 'Figures/'

results_file <- paste0(dir_out, "sim_tune_gamma3_", gamma3_plot, ".rds")
if (!file.exists(results_file)) stop(sprintf("File not found: %s", results_file))

all_results <- readRDS(results_file)
mse_all <- bias_all <- ci_all <- all_results

nominal_level <- 0.95
selected_deltas <- c(0, 0.1, 0.75, 1.25, 2)
mse_cap <- 2 # relative MSE above the cap is marked with an arrow
mse_metric <- "Relative MSE"
metric_levels <- c(mse_metric, "% Bias", "CI coverage", "CI width")
z_value <- qnorm(1 - (1 - nominal_level)/2)

as_num_delta <- function(x) as.numeric(as.character(x))

### Metrics

# mse relative to the target only estimator
mse_plot_df <- mse_all %>%
  filter(as_num_delta(delta) %in% selected_deltas) %>%
  mutate(delta = factor(as_num_delta(delta), levels = selected_deltas),
         delta_label = recode(as.character(delta), !!!delta_labels),
         rel_cv = mse_cv_nonex/mse_psi_Y_nonex,
         rel_cv_star = mse_cv_star_nonex/mse_psi_Y_nonex,
         rel_psi_Y = 1) %>%
  pivot_longer(cols = c(rel_cv, rel_cv_star, rel_psi_Y),
               names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                            rel_cv = "Adaptive CV",
                            rel_cv_star = "Fixed CV",
                            rel_psi_Y = "Target Only"),
         estimator = factor(estimator, levels = est_levels),
         metric = mse_metric, ymin = NA_real_, ymax = NA_real_,
         offscale = value > mse_cap,
         value = if_else(offscale, mse_cap - 0.08, value))

mse_offscale_df <- mse_plot_df %>%
  filter(offscale) %>%
  mutate(metric = factor(metric, levels = metric_levels),
         delta_label = factor(delta_label, levels = unname(delta_labels)))

# percent bias with monte carlo error bars
bias_plot_df <- bias_all %>%
  filter(as_num_delta(delta) %in% selected_deltas) %>%
  mutate(delta = factor(as_num_delta(delta), levels = selected_deltas),
         delta_label = recode(as.character(delta), !!!delta_labels)) %>%
  pivot_longer(cols = c(bias_cv_nonex, bias_cv_star_nonex, bias_psi_Y_nonex),
               names_to = "estimator", values_to = "value") %>%
  mutate(mcse = case_when(estimator == "bias_cv_nonex" ~ mcse_bias_cv_nonex,
                          estimator == "bias_cv_star_nonex" ~ mcse_bias_cv_star_nonex,
                          estimator == "bias_psi_Y_nonex" ~ mcse_bias_psi_Y_nonex),
         estimator = recode(estimator,
                            bias_cv_nonex = "Adaptive CV",
                            bias_cv_star_nonex = "Fixed CV",
                            bias_psi_Y_nonex = "Target Only"),
         estimator = factor(estimator, levels = est_levels),
         value = 100*value/true_psi,
         mcse = 100*mcse/true_psi,
         metric = "% Bias",
         ymin = value - 1.96*mcse,
         ymax = value + 1.96*mcse) %>%
  select(-mcse)

# coverage
ci_plot_df <- ci_all %>%
  filter(as_num_delta(delta) %in% selected_deltas) %>%
  mutate(delta = factor(as_num_delta(delta), levels = selected_deltas),
         delta_label = recode(as.character(delta), !!!delta_labels)) %>%
  pivot_longer(cols = c(coverage_psi_Y, coverage_cv_star, coverage_cv),
               names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                            coverage_psi_Y = "Target Only",
                            coverage_cv_star = "Fixed CV",
                            coverage_cv = "Adaptive CV"),
         estimator = factor(estimator, levels = est_levels),
         metric = "CI coverage", ymin = NA_real_, ymax = NA_real_)

# mean confidence interval width
width_plot_df <- ci_all %>%
  filter(as_num_delta(delta) %in% selected_deltas) %>%
  mutate(delta = factor(as_num_delta(delta), levels = selected_deltas),
         delta_label = recode(as.character(delta), !!!delta_labels),
         width_psi_Y = 2*z_value*mean_se_psi_Y,
         width_cv_star = 2*z_value*mean_se_cv_star,
         width_cv = 2*z_value*mean_se_cv) %>%
  pivot_longer(cols = c(width_psi_Y, width_cv_star, width_cv),
               names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                            width_psi_Y = "Target Only",
                            width_cv_star = "Fixed CV",
                            width_cv = "Adaptive CV"),
         estimator = factor(estimator, levels = est_levels),
         metric = "CI width", ymin = NA_real_, ymax = NA_real_)

keep <- c("n", "delta", "delta_label", "estimator", "value", "metric", "ymin", "ymax")
plot_df <- bind_rows(mse_plot_df[,keep], bias_plot_df[,keep],
                     ci_plot_df[,keep], width_plot_df[,keep]) %>%
  mutate(metric = factor(metric, levels = metric_levels),
         delta_label = factor(delta_label, levels = unname(delta_labels)))

### Axis Limits and Reference Lines

ci_axis_df <- expand_grid(delta_label = factor(unname(delta_labels), levels = unname(delta_labels)),
                          metric = factor("CI coverage", levels = metric_levels),
                          n = unique(plot_df$n),
                          value = c(0, 1))

mse_axis_df <- expand_grid(delta_label = factor(unname(delta_labels), levels = unname(delta_labels)),
                           metric = factor(mse_metric, levels = metric_levels),
                           n = unique(plot_df$n),
                           value = c(0.5, mse_cap))

ci_hline_df <- data.frame(delta_label = factor(unname(delta_labels), levels = unname(delta_labels)),
                          metric = factor("CI coverage", levels = metric_levels),
                          yintercept = nominal_level)

mse_hline_df <- data.frame(delta_label = factor(unname(delta_labels), levels = unname(delta_labels)),
                           metric = factor(mse_metric, levels = metric_levels),
                           yintercept = 1)

bias_hline_df <- data.frame(delta_label = factor(unname(delta_labels), levels = unname(delta_labels)),
                            metric = factor("% Bias", levels = metric_levels),
                            yintercept = 0)

### Figure

p_combined_facet <- ggplot(plot_df,
                           aes(x = n, y = value, color = estimator, fill = estimator,
                               shape = estimator, linetype = estimator, group = estimator)) +
  geom_blank(data = ci_axis_df, aes(x = n, y = value), inherit.aes = FALSE) +
  geom_blank(data = mse_axis_df, aes(x = n, y = value), inherit.aes = FALSE) +
  geom_hline(data = ci_hline_df, aes(yintercept = yintercept),
             linetype = "dashed", color = "gray40", inherit.aes = FALSE) +
  geom_hline(data = bias_hline_df, aes(yintercept = yintercept),
             linetype = "dashed", color = "gray40", inherit.aes = FALSE) +
  geom_hline(data = mse_hline_df, aes(yintercept = yintercept),
             linetype = "dashed", color = "gray40", inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 60, alpha = 0.6,
                linetype = "solid", na.rm = TRUE) +
  geom_line(linewidth = 1.16, alpha = 0.9) +
  geom_point(size = 4.07, stroke = 0.99, color = "white") + # white borders where curves overlap
  geom_segment(data = mse_offscale_df, # mark mse values above the displayed range
               aes(x = n, xend = n, y = mse_cap - 0.13, yend = mse_cap - 0.02, color = estimator),
               arrow = grid::arrow(length = grid::unit(0.08, "in"), type = "closed"),
               linewidth = 0.9, inherit.aes = FALSE) +
  facet_grid(metric ~ delta_label, scales = "free_y", labeller = label_value) +
  estimator_scales() +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 16),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(0.12, "in"),
        aspect.ratio = 1,
        strip.background = element_rect(fill = "gray92", color = "black", linewidth = 0.6),
        strip.text = element_text(size = 16, face = "bold"),
        legend.position = "bottom",
        legend.key.width = unit(1.1, "cm"),
        legend.title = element_text(size = 20, face = "bold"),
        legend.text = element_text(size = 20))

ggsave(paste0(dir_fig, "combined_facet_grid_gamma3_", gamma3_plot, ".pdf"),
       p_combined_facet, width = 17, height = 14)
