###############################################################################
# PURPOSE: plot the application estimates and variance reductions
# BY: Kevin Josey
###############################################################################

library(ggplot2)
library(patchwork)

source("Analysis/config.R")
source("Functions/plot_style.R")

load(paste0(dir_out, "application.RData"))

# plotting order of the estimators (colors match the simulation figures)
est_cols <- est_colors[c("Target Only", "Adaptive CV", "Fixed CV")]

# pooled estimates and standard errors for one setup
rich_fit <- function(o) {

  out <- list(config = sprintf("%s <- %s", o$target, o$source), outcome = o$outcome,
              n = o$n0 + o$n1,
              est = c(o$psi_Y[["est"]], o$psi_cv[["est"]], o$psi_cv_star[["est"]]),
              se = c(o$psi_Y[["se"]], o$psi_cv[["se"]], o$psi_cv_star[["se"]]))

  return(out)

}

fits <- lapply(app_fits, rich_fit)
ford <- vapply(fits, `[[`, "", "config")

### Panel Data

# estimates with 95% confidence intervals
forest <- do.call(rbind, lapply(fits, function(o) data.frame(config = o$config,
                                                             estimator = names(est_cols),
                                                             m = o$est,
                                                             se = o$se)))

forest$estimator <- factor(forest$estimator, names(est_cols))
forest$config <- factor(forest$config, rev(ford))
forest$lo <- forest$m - 1.96*forest$se
forest$hi <- forest$m + 1.96*forest$se

# variance reduction relative to the target only estimator
vr <- do.call(rbind, lapply(fits, function(o) data.frame(config = o$config,
                                                         estimator = c("Adaptive CV", "Fixed CV"),
                                                         vred = c(1 - (o$se[2]/o$se[1])^2,
                                                                  1 - (o$se[3]/o$se[1])^2))))

vr$estimator <- factor(vr$estimator, names(est_cols))
vr$config <- factor(vr$config, rev(ford))

### Figure

p_forest <- ggplot(forest, aes(m, config, color = estimator)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6), fatten = 2.2) +
  scale_color_manual(values = est_cols, name = NULL) +
  labs(x = "Target ATE (95% CI)", y = NULL, subtitle = "Estimate") +
  theme_minimal(base_size = 12)

# label every bar so an adaptive CV that shrank to b_hat = 0 reads as 0% rather than a missing bar
p_vr <- ggplot(vr, aes(vred, config, fill = estimator)) +
  geom_vline(xintercept = 0, color = "grey60") +
  geom_col(position = position_dodge(width = 0.6), width = 0.6) +
  geom_text(aes(label = paste0(round(100*vred), "%")),
            position = position_dodge(width = 0.6), hjust = -0.15,
            size = 3, color = "grey30") +
  scale_fill_manual(values = est_cols, guide = "none") +
  scale_x_continuous(labels = function(x) paste0(round(100*x), "%"),
                     expand = expansion(mult = c(0.02, 0.20))) +
  labs(x = "Variance reduction vs target only", y = NULL,
       subtitle = "Variance reduction (Adaptive CV = 0% when b-hat shrinks to 0)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_blank())

combined <- (p_forest | p_vr) +
  plot_layout(widths = c(1.5, 1), guides = "collect") &
  theme(legend.position = "top")

ggsave(paste0(dir_fig, "app_estimates_varreduction.png"), combined,
       width = 11, height = 4, dpi = 300)
