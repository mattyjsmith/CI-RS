################################################################################
# Shared plotting function for the simulation figures (Figures 3 and 4 and the cancer-aggressiveness figure in Appendix A):
#  * ABSOLUTE bias (estimate minus truth), with Monte Carlo 95% intervals; RD in percentage points, logRR on its own scale
#  * rows = total effect on disease-related death / on other-cause death; columns = RD / logRR
#  * the y-axis range is the same for both rows of a column, and always includes 0
#  * methods labelled by number, matching the text and Table 2 ("Weighted" = relative survival g-formula)
# d: rsimsum summary rows with stat == "bias" (columns est, lower, upper, estimand, method and the x variable)
################################################################################
plot_bias_grid <- function(d, xvar, xlab, method_labels, dodge = 0.5, angle = 0) {
  d <- d %>%
    dplyr::mutate(
      effect  = factor(ifelse(grepl("^Total", estimand), "Total effect on disease-related death",
                              "Total effect on other-cause death"),
                       levels = c("Total effect on disease-related death", "Total effect on other-cause death")),
      measure = factor(ifelse(grepl("RD$", estimand), "Risk difference (percentage points)", "Log relative risk"),
                       levels = c("Risk difference (percentage points)", "Log relative risk")),
      k   = ifelse(grepl("RD$", estimand), 100, 1),
      y   = k * est, ylo = k * lower, yhi = k * upper,
      method = factor(method, levels = names(method_labels), labels = unname(method_labels)))
  # Same y-range for both rows of each column, always including 0
  lims  <- d %>% dplyr::group_by(measure) %>%
    dplyr::summarise(lo = min(ylo, 0, na.rm = TRUE), hi = max(yhi, 0, na.rm = TRUE), .groups = "drop")
  blank <- tidyr::crossing(lims, effect = levels(d$effect)) %>%
    tidyr::pivot_longer(c(lo, hi), values_to = "y") %>%
    dplyr::mutate(effect = factor(effect, levels = levels(d$effect)))
  blank[[xvar]] <- d[[xvar]][1]
  ggplot(d, aes(x = .data[[xvar]], y = y, colour = method, group = method)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    geom_point(position = position_dodge(dodge)) +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.25, position = position_dodge(dodge)) +
    geom_blank(data = blank, aes(x = .data[[xvar]], y = y), inherit.aes = FALSE) +
    facet_wrap(~ effect + measure, ncol = 2, scales = "free_y",
               labeller = labeller(.multi_line = FALSE)) +
    labs(x = xlab, y = "Bias (estimate minus truth)", colour = "Method") +
    theme_bw() +
    theme(legend.position = "bottom",
          axis.text.x = element_text(angle = angle, hjust = if (angle > 0) 1 else 0.5),
          plot.margin = margin(5, 20, 5, if (angle > 0) 70 else 30)) +   # wider left margin so angled labels are not cut
    guides(colour = guide_legend(nrow = if (length(method_labels) > 2) 2 else 1, byrow = TRUE))
}
