###############################################################################
# PURPOSE: plot MSE across the source study shift and the penalty rate (Figure S1)
# BY: Nannan Wang and Keith Barnatchez
###############################################################################

library(ggplot2)
library(dplyr)
library(tidyr)

source("Functions/plot_style.R")

# load/save output
dir_out = 'Output/'
dir_fig = 'Figures/'

combined_results_all_delta <- readRDS(paste0(dir_out, "sim_rate.rds"))
nu_grid <- c(0.1, 0.2, 0.3, 0.4, 0.45)
selected_deltas <- c(0, 0.1, 0.75, 1.25, 2)

### MSE by Delta and Nu

mse_plot_df <- combined_results_all_delta %>%
  filter(grepl("nonex$", estimator), delta %in% selected_deltas) %>%
  mutate(est = recode(gsub("_(nonex|ex)$", "", estimator),
                      psi_Y = "Target Only", cv = "Adaptive CV", cv_star = "Fixed CV"),
         est = factor(est, levels = est_levels),
         n = as.numeric(n),
         # larger nu gives a stronger penalty
         nu_label = factor(sprintf("lambda %%prop%% n^%g", nu),
                           levels = sprintf("lambda %%prop%% n^%g", sort(unique(nu_grid)))),
         delta_label = factor(recode(as.character(delta), !!!delta_labels),
                              levels = unname(delta_labels))) %>%
  group_by(delta, delta_label, nu, nu_label, n, est) %>%
  summarize(mse = mean((value - true_psi)^2), .groups = "drop")

p_mse_selected_delta <- ggplot(mse_plot_df,
                               aes(x = n, y = mse, color = est, fill = est, shape = est,
                                   linetype = est, group = est)) +
  geom_line(alpha = 0.9, linewidth = 1.16) +
  geom_point(size = 4.07, stroke = 0.99, color = "white") +
  facet_grid(delta_label ~ nu_label, scales = "free_y",
             labeller = labeller(delta_label = label_value, nu_label = label_parsed)) +
  estimator_scales() +
  labs(x = NULL, y = "MSE", title = NULL) +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.title.y = element_text(size = 20, face = "bold"),
        axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 16),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid.minor = element_blank(),
        panel.spacing = grid::unit(0.12, "in"),
        aspect.ratio = 1,
        strip.background = element_rect(fill = "gray92", color = "black", linewidth = 0.6),
        strip.text = element_text(size = 15.5, face = "bold"),
        legend.position = "bottom",
        legend.key.width = grid::unit(1.1, "cm"),
        legend.title = element_text(size = 20, face = "bold"),
        legend.text = element_text(size = 20))

ggsave(paste0(dir_fig, "mse_comparison_plot_selected_delta_by_nu.pdf"),
       p_mse_selected_delta, width = 16, height = 16)

### Target and Source Sample Sizes

n_split <- combined_results_all_delta %>%
  distinct(n, rep, n1_nonex, n0_nonex) %>%
  group_by(n) %>%
  summarize(mean_n1 = mean(n1_nonex), mean_n0 = mean(n0_nonex), .groups = "drop")

saveRDS(n_split, file = paste0(dir_out, "sim_rate_split.rds"))
