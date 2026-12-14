# R/plotting.R
# The figures the project needs. Both functions RETURN a ggplot.
#
# Assumes: library(tidyverse) has been loaded.
# ------------------------------------------------------------------------------


#' @description Paired dot plot: each patient's primary vs. metastasis score.
#' One panel per group. All panels share ONE y-axis: facet_wrap() keeps the
#' scales fixed by default, and ylims` fixes the range so that every figure for
#' a signature uses the same axis (see shared_ylims()).
#'
#' @param pairs Output of make_pairs().
#' 
#' @param ylab Y-axis label.
#' 
#' @param ylims Length-2 numeric vector with the y-axis limits.
#' 
#' @param title Optional plot title.
#' 
#' @param stats Optional output of test_paired() for the same pairs. If given,
#'   each panel shows its n and adjusted p-value.
#'   
#' @return A ggplot object. Each gray line joins one patient's primary to her
#'   metastasis.

paired_plot <- function(pairs, ylab, ylims, title = NULL, stats = NULL) {
  
  # Reshape from one row per patient to one row per patient per tissue, which is
  # layout ggplot needs to draw a line between the two points
  long <- pairs %>%
    pivot_longer(c(Primary, Metastasis), names_to = "tissue", values_to = "score") %>%
    mutate(tissue = factor(tissue, levels = c("Primary", "Metastasis")))  # left-to-right order
  
  p <- ggplot(long, aes(x = tissue, y = score)) +
    # one line per patient
    geom_line(aes(group = patient), colour = "grey70") +      
    geom_point(aes(colour = tissue), size = 2) +
    # one panel per group
    facet_wrap(~ group, nrow = 1) +  
    # the shared y-axis
    coord_cartesian(ylim = ylims) +                           
    labs(x = NULL, y = ylab, title = title) +
    theme_bw() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1))  # keeps labels from overlapping
  
  # Optional text at the top of each panel: number of patients and adjusted p-value.
  if (!is.null(stats)) {
    panel_labels <- stats %>%
      mutate(label = paste0("n = ", n_pairs, "\n",
                            if_else(is.na(p_adj), "not tested",
                                    paste0("adj. p = ", signif(p_adj, 2)))))
    p <- p + geom_text(data = panel_labels,
                       aes(x = 1.5, y = ylims[2], label = label),
                       inherit.aes = FALSE, vjust = 1, size = 3)
  }
  p
}


#' @description Scatterplot of EMT score vs. stemness score, one point per sample.
#' Shows the raw scores (not the change from primary), colored either by patient
#' or by site. For the site version, samples from the sites in `drop_sites` are
#' left out, because a mixed "Others" category has no single biological meaning
#' and would not show a trend.
#'
#' @param scores Tibble with one row per tumor sample containing columns named by
#'   `x_col` and `y_col`, plus patient, tissue, and site_group.
#'   
#' @param color_by Column used for point color: "patient" or "site_group".
#' 
#' @param x_col,y_col Names of the score columns for the x and y axes.
#' 
#' @param drop_sites Site labels to leave out when color_by = "site_group",
#'   e.g. "Others". Ignored for the patient version, which uses every sample.
#'   
#' @return A ggplot object. Point shape shows primary vs. metastasis. The printed
#'   Spearman correlation is computed on the samples shown and treats them as
#'   independent, even though several come from the same patient, so it is
#'   descriptive only.

scatter_plot <- function(scores, color_by = c("patient", "site_group"),
                         x_col = "EMT", y_col = "Stemness", drop_sites = "Others") {
  color_by <- match.arg(color_by)
  
  if (color_by == "site_group") {
    scores <- scores %>%
      filter(!site_group %in% drop_sites) %>%
      mutate(site_group = droplevels(site_group))     # so the legend lists only what is shown
  }
  
  # Spearman = rank-based correlation, robust to outliers and non-linear trends.
  rho <- cor.test(scores[[x_col]], scores[[y_col]],
                  method = "spearman", exact = FALSE)$estimate
  
  p <- ggplot(scores, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black",
                se = FALSE, linewidth = 0.5) +               # one overall trend line
    geom_point(aes(colour = .data[[color_by]], shape = tissue),
               size = 2.5, alpha = 0.85) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
             label = sprintf("Spearman rho = %.2f", rho)) +
    labs(x = paste(x_col, "score (singscore)"),
         y = paste(y_col, "score (singscore)"),
         colour = if (color_by == "patient") "Patient" else "Site",
         shape = "Tissue") +
    theme_bw()
  
  if (color_by == "patient") {
    p <- p + guides(colour = "none")      # ~50 patients: a legend would be unreadable
  } else {
    p <- p + scale_colour_brewer(palette = "Set1")
  }
  p
}



#' @description Scatterplot of the change in EMT vs. the change in stemness.
#'
#' Each point is one patient (or one patient at one site). Its position shows how
#' much two scores changed from primary to metastasis (metastasis minus
#' primary). Dashed lines mark "no change", so the primary is the reference point
#' of the graph: the upper-left quadrant means EMT went down and stemness went up.
#' The printed correlation asks whether patients with a larger change in one score
#' also had a larger change in the other.
#' 
#' NOTE: this visualization was assisted by chatgpt because the idea for the original
#' scatterplot(the function right before this one), was too scattered to make sense of.
#'
#' @param scores Tibble with one row per tumor sample containing columns named by
#'   `x_col` and `y_col`, plus patient, tissue and (for "site") site_group.
#'   
#' @param grouping "all" = one point per patient (her metastases averaged);
#'   "site" = one point per patient per site of metastasis, colored by site.
#'   
#' @param x_col,y_col Names of the score columns for the x and y axes.
#' 
#' @param drop_sites Site labels to leave out when grouping = "site", e.g.
#'   "Others" (a mixed category with no single biological meaning).
#'   
#' @return A ggplot object. Quadrant counts are shown in the corners.

change_scatter <- function(scores, grouping = c("all", "site"),
                           x_col = "EMT", y_col = "Stemness", drop_sites = "Others") {
  grouping <- match.arg(grouping)
  
  # Each patient's change (metastasis - primary) in each score, from make_pairs().
  x_change <- make_pairs(scores, x_col, grouping) %>%
    mutate(dx = Metastasis - Primary) %>%
    select(patient, group, dx)
  y_change <- make_pairs(scores, y_col, grouping) %>%
    mutate(dy = Metastasis - Primary) %>%
    select(patient, group, dy)
  
  changes <- inner_join(x_change, y_change, by = c("patient", "group")) %>%
    filter(!group %in% drop_sites) %>%
    mutate(group = droplevels(factor(group)))
  
  # How many points fall in each quadrant (rows = x direction, columns = y direction).
  quadrant <- c(upper_left  = sum(changes$dx < 0 & changes$dy > 0),
                upper_right = sum(changes$dx > 0 & changes$dy > 0),
                lower_left  = sum(changes$dx < 0 & changes$dy < 0),
                lower_right = sum(changes$dx > 0 & changes$dy < 0))
  
  # Spearman = rank-based correlation, robust to outliers.
  corr <- cor.test(changes$dx, changes$dy, method = "spearman", exact = FALSE)
  
  p <- ggplot(changes, aes(x = dx, y = dy)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +   
    annotate("text", x = -Inf, y =  Inf, hjust = -0.1, vjust =  1.4, size = 3.5,
             label = sprintf("%s down, %s up\nn = %d", x_col, y_col, 
                             quadrant[["upper_left"]])) +
    annotate("text", x =  Inf, y =  Inf, hjust =  1.1, vjust =  1.4, size = 3.5,
             label = sprintf("%s up, %s up\nn = %d", x_col, y_col, 
                             quadrant[["upper_right"]])) +
    annotate("text", x = -Inf, y = -Inf, hjust = -0.1, vjust = -0.4, size = 3.5,
             label = sprintf("%s down, %s down\nn = %d", x_col, y_col, 
                             quadrant[["lower_left"]])) +
    annotate("text", x =  Inf, y = -Inf, hjust =  1.1, vjust = -0.4, size = 3.5,
             label = sprintf("%s up, %s down\nn = %d", x_col, y_col, 
                             quadrant[["lower_right"]])) +
    scale_x_continuous(expand = expansion(mult = 0.2)) +      # room for the corner labels
    scale_y_continuous(expand = expansion(mult = 0.2)) +
    labs(x = paste("Change in", x_col, "score (metastasis - primary)"),
         y = paste("Change in", y_col, "score (metastasis - primary)"),
         title = if (grouping == "all") "Change from primary to metastasis, one point per patient"
         else "Change from primary to metastasis, one point per patient and site",
         subtitle = sprintf("Spearman rho between the two changes = %.2f (p = %.2f)",
                            corr$estimate, corr$p.value)) +
    theme_bw()
  
  if (grouping == "all") {
    p + geom_point(size = 2.5, colour = "grey30")
  } else {
    p + geom_point(aes(colour = group), size = 2.5) +
      scale_colour_brewer(palette = "Set1", name = "Site")
  }
}


#' @description Plot how the main result changes with the gene-detection cutoff.
#' Each line is one signature. If the lines stay on the same side of the dashed
#' zero line at every cutoff, the direction of the result does not depend on that
#' choice.
#'
#' @param sensitivity Output of run_sensitivity().
#' 
#' @return A ggplot object: median change (metastasis - primary) against cutoff.

sensitivity_plot <- function(sensitivity) {
  ggplot(sensitivity, aes(x = factor(min_detect_frac), y = median_diff,
                          colour = signature, group = signature)) +
    # "no change" reference
    geom_hline(yintercept = 0, linetype = "dashed") +      
    geom_line() +
    geom_point(size = 3) +
    labs(x = "Gene-detection cutoff (fraction of samples)",
         y = "Median change (metastasis - primary)",
         colour = "Signature") +
    theme_bw()
}

#' @description Plot the observed change against the change for random gene sets.
#' The histogram is the spread of median changes for random, expression-matched
#' gene sets; the vertical line is the change for the real signature. A line far
#' outside the histogram indicates the change is specific to the signature.
#'
#' @param null_result Output of run_null_gene_sets() (a list with `null` and
#'   `observed`).
#'
#' @return A ggplot object with one panel per signature.

null_plot <- function(null_result) {
  ggplot(null_result$null, aes(x = median_diff)) +
    geom_histogram(bins = 30, fill = "grey75", colour = "white") +
    geom_vline(data = null_result$observed, aes(xintercept = median_diff),
               colour = "#D7191C", linewidth = 1) +
    facet_wrap(~ signature, scales = "free", nrow = 1) +
    labs(x = "Median change (metastasis - primary)", y = "Random gene sets",
         title = "Real signature (red line) vs. random gene sets (gray)") +
    theme_bw()
}
