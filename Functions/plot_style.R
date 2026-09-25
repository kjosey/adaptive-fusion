# estimator labels, colors, shapes, and line types shared by every figure
est_levels <- c("Adaptive CV", "Fixed CV", "Target Only")

est_colors <- c("Adaptive CV" = "#D55E00", # vermillion, the proposed estimator
                "Fixed CV" = "#0072B2", # blue
                "Target Only" = "#009E73") # bluish green

est_shapes <- c("Adaptive CV" = 21, # circle
                "Fixed CV" = 22, # square
                "Target Only" = 24) # triangle

est_lines <- c("Adaptive CV" = "solid",
               "Fixed CV" = "solid",
               "Target Only" = "solid")

# violation labels for the source study shift delta
delta_labels <- c("0" = "Transportable",
                  "0.1" = "Small violation",
                  "0.75" = "Moderate violation",
                  "1.25" = "Large violation",
                  "2" = "Severe violation")

# manual ggplot2 scales keyed to the estimator labels
estimator_scales <- function(name = "Estimator", lines = est_lines) {

  out <- list(ggplot2::scale_color_manual(values = est_colors, breaks = est_levels, name = name),
              ggplot2::scale_fill_manual(values = est_colors, breaks = est_levels, name = name),
              ggplot2::scale_shape_manual(values = est_shapes, breaks = est_levels, name = name),
              ggplot2::scale_linetype_manual(values = lines, breaks = est_levels, name = name))

  return(out)

}
