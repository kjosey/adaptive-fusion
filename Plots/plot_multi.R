###############################################################################
# PURPOSE: plot the multivariate simulation performance (Figure S4) and
#          coefficient selection
# BY: Keith Barnatchez
###############################################################################

library(ggplot2)
library(dplyr)
library(tidyr)

source("Functions/plot_style.R")

# load/save output
dir_out = 'Output/'
dir_fig = 'Figures/'

results <- readRDS(paste0(dir_out, "sim_multi.rds"))
summary_data <- results$summaries
nominal_level <- results$settings$nominal_level
z_value <- qnorm(1 - (1 - nominal_level)/2)
mse_cap <- 2
metric_levels <- c("Relative MSE", "% Bias", "CI coverage", "CI width")

# distinguish the estimators by line type in the appendix
mv_lines <- c("Adaptive CV" = "solid", "Fixed CV" = "dashed", "Target Only" = "dotdash")

### Plot Functions

# long data for the four performance metrics
make_metric_data <- function(data, facet_col, facet_levels) {

  mse <- data %>%
    transmute(n, facet = .data[[facet_col]],
              `Adaptive CV` = mse_adaptive/mse_target,
              `Fixed CV` = mse_fixed/mse_target,
              `Target Only` = 1) %>%
    pivot_longer(all_of(est_levels), names_to = "estimator", values_to = "value") %>%
    mutate(metric = "Relative MSE", ymin = NA_real_, ymax = NA_real_,
           offscale = value > mse_cap,
           value = if_else(offscale, mse_cap - 0.08, value))

  bias <- data %>%
    transmute(n, facet = .data[[facet_col]], true_psi,
              `Adaptive CV` = bias_adaptive,
              `Fixed CV` = bias_fixed,
              `Target Only` = bias_target,
              mcse_adaptive = mcse_bias_adaptive,
              mcse_fixed = mcse_bias_fixed,
              mcse_target = mcse_bias_target) %>%
    pivot_longer(all_of(est_levels), names_to = "estimator", values_to = "raw_bias") %>%
    mutate(mcse = case_when(estimator == "Adaptive CV" ~ mcse_adaptive,
                            estimator == "Fixed CV" ~ mcse_fixed,
                            estimator == "Target Only" ~ mcse_target),
           value = 100*raw_bias/true_psi,
           mcse = 100*mcse/true_psi,
           metric = "% Bias", ymin = value - 1.96*mcse,
           ymax = value + 1.96*mcse, offscale = FALSE) %>%
    select(n, facet, estimator, value, metric, ymin, ymax, offscale)

  coverage <- data %>%
    transmute(n, facet = .data[[facet_col]],
              `Adaptive CV` = coverage_adaptive,
              `Fixed CV` = coverage_fixed,
              `Target Only` = coverage_target) %>%
    pivot_longer(all_of(est_levels), names_to = "estimator", values_to = "value") %>%
    mutate(metric = "CI coverage", ymin = NA_real_, ymax = NA_real_, offscale = FALSE)

  width <- data %>%
    transmute(n, facet = .data[[facet_col]],
              `Adaptive CV` = 2*z_value*mean_se_adaptive,
              `Fixed CV` = 2*z_value*mean_se_fixed,
              `Target Only` = 2*z_value*mean_se_target) %>%
    pivot_longer(all_of(est_levels), names_to = "estimator", values_to = "value") %>%
    mutate(metric = "CI width", ymin = NA_real_, ymax = NA_real_, offscale = FALSE)

  out <- bind_rows(mse, bias, coverage, width) %>%
    mutate(estimator = factor(estimator, levels = est_levels),
           metric = factor(metric, levels = metric_levels),
           facet = factor(facet, levels = facet_levels))

  return(out)

}

# metric by facet grid with reference lines and off-scale arrows
draw_metric_grid <- function(plot_data) {

  mse_offscale <- filter(plot_data, offscale)

  axis_data <- expand_grid(facet = levels(plot_data$facet),
                           metric = factor("Relative MSE", levels = metric_levels),
                           n = unique(plot_data$n), value = c(0.5, mse_cap)) %>%
    mutate(facet = factor(facet, levels = levels(plot_data$facet)))

  reference <- expand_grid(facet = factor(levels(plot_data$facet), levels = levels(plot_data$facet)),
                           metric = factor(c("Relative MSE", "% Bias", "CI coverage"),
                                           levels = metric_levels)) %>%
    mutate(yintercept = case_when(metric == "Relative MSE" ~ 1,
                                  metric == "% Bias" ~ 0,
                                  TRUE ~ nominal_level))

  out <- ggplot(plot_data,
                aes(x = n, y = value, color = estimator, fill = estimator,
                    shape = estimator, linetype = estimator, group = estimator)) +
    geom_blank(data = axis_data, aes(x = n, y = value), inherit.aes = FALSE) +
    geom_hline(data = reference, aes(yintercept = yintercept),
               linetype = "dashed", color = "gray40", inherit.aes = FALSE) +
    geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 60, alpha = 0.6,
                  linetype = "solid", na.rm = TRUE) +
    geom_line(linewidth = 1.05, alpha = 0.9) +
    geom_point(size = 3.7, stroke = 0.9, color = "white") +
    geom_segment(data = mse_offscale,
                 aes(x = n, xend = n, y = mse_cap - 0.13, yend = mse_cap - 0.02, color = estimator),
                 arrow = grid::arrow(length = grid::unit(0.075, "in"), type = "closed"),
                 linewidth = 0.85, inherit.aes = FALSE) +
    facet_grid(metric ~ facet, scales = "free_y", labeller = label_value) +
    estimator_scales(lines = mv_lines) +
    labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(text = element_text(size = 17),
          axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
          axis.text.y = element_text(size = 14),
          panel.grid.minor = element_blank(),
          panel.spacing = unit(0.1, "in"),
          aspect.ratio = 1,
          strip.background = element_rect(fill = "gray92", color = "black"),
          strip.text = element_text(size = 14, face = "bold"),
          legend.position = "bottom",
          legend.title = element_text(size = 18, face = "bold"),
          legend.text = element_text(size = 18))

  return(out)

}

### Joint Violations

joint_order <- unname(delta_labels)

for (gamma_value in sort(unique(summary_data$gamma_scale))) {

  joint <- summary_data %>%
    filter(gamma_scale == gamma_value, grepl("^joint_", scenario_id))
  plot_data <- make_metric_data(joint, "scenario_label", joint_order)
  plot <- draw_metric_grid(plot_data)
  ggsave(paste0(dir_fig, "appendix_multivariate_joint_gamma_", gamma_value, ".pdf"),
         plot, width = 17, height = 14)

}

### Mixed Validity

mixed_ids <- c("joint_0", "z1_0.75", "z2_0.75", "joint_0.75")
mixed_order <- c("Transportable", "Z1 violation", "Z2 violation", "Both violations")

mixed <- summary_data %>%
  filter(gamma_scale == 0.5, scenario_id %in% mixed_ids) %>%
  mutate(mixed_label = recode(scenario_id,
                              joint_0 = "Transportable", z1_0.75 = "Z1 violation",
                              z2_0.75 = "Z2 violation", joint_0.75 = "Both violations"))

mixed_plot_data <- make_metric_data(mixed, "mixed_label", mixed_order)
mixed_plot <- draw_metric_grid(mixed_plot_data)
ggsave(paste0(dir_fig, "appendix_multivariate_mixed_validity.pdf"),
       mixed_plot, width = 14, height = 14)

## Coefficient Selection

selection_data <- mixed %>%
  select(n, mixed_label, prop_b1_zero, prop_b2_zero) %>%
  pivot_longer(c(prop_b1_zero, prop_b2_zero),
               names_to = "coefficient", values_to = "probability") %>%
  mutate(coefficient = recode(coefficient, prop_b1_zero = "b1 = 0", prop_b2_zero = "b2 = 0"),
         mixed_label = factor(mixed_label, levels = mixed_order))

selection_plot <- ggplot(selection_data,
                         aes(x = n, y = probability, color = coefficient, shape = coefficient,
                             group = coefficient)) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 3.5) +
  facet_wrap(~ mixed_label, nrow = 1) +
  scale_color_manual(values = c("b1 = 0" = "#CC79A7", "b2 = 0" = "#56B4E9"),
                     name = "Selected coefficient") +
  scale_shape_manual(values = c("b1 = 0" = 16, "b2 = 0" = 17),
                     name = "Selected coefficient") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) +
  labs(x = "Sample size", y = "Probability coefficient equals zero") +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "gray92", color = "black"),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom")

ggsave(paste0(dir_fig, "appendix_multivariate_selection.pdf"),
       selection_plot, width = 18, height = 5)

write.csv(mixed %>%
            select(gamma_scale, scenario_id, mixed_label, n, successful_runs,
                   median_best_lambda, prop_b1_zero, prop_b2_zero,
                   prop_fallback, max_kkt_violation),
          paste0(dir_out, "sim_multi_selection.csv"), row.names = FALSE)
