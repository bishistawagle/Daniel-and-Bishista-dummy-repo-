# R/tables.R
# ------------------------------------------------------------------------------
# Turns result tables into presentation-ready tables with gt packages.
#
# Assumes: library(tidyverse) has been loaded.
# ------------------------------------------------------------------------------


#' @description Format a results table with gt and save it as an HTML file.
#' Works for every results table in this project (paired tests, the two-bin
#' comparison, the sensitivity analysis, the correlation) because it only formats
#' the columns it recognizes and leaves any others alone.
#'
#' @param tbl A results tibble, e.g. from test_paired() or run_sensitivity()
#' 
#' @param title Title shown above the table.
#' 
#' @param path Where to save the table; the file ending decides the format
#'   (.html works with no extra packages).
#'   
#' @return The gt table, invisibly. As a side effect, writes the file `path`.
#'   Display only: p-values below 0.001 read "<0.001", skipped tests read
#'   "not tested", and median changes show 3 decimals.

save_results_table <- function(tbl, title, path) {

  # column name -> readable label (only the columns present are used)
  labels <- c(group = "Group", 
              signature = "Signature",
              n_pairs = "Patients (pairs)", 
              median_diff = "Median change",
              n_up = "Patients with increase",
              p_value = "p-value", 
              p_adj = "Adjusted p-value",
              min_detect_frac = "Gene-detection cutoff", 
              n_genes_kept = "Genes kept",
              group_1 = "Group 1", 
              group_2 = "Group 2",
              median_diff_1 = "Median change, group 1",
              median_diff_2 = "Median change, group 2",
              n_samples = "Samples", 
              spearman_rho = "Spearman rho",
              n = "n", 
              comparison = "Comparison",
              n_observations = "Observations",
              n_sites = "Sites",
              chi_sq = "Chi-squared", 
              df = "df",
              observed_median_diff = "Observed median change",
              null_mean = "Random sets, mean", 
              null_sd = "Random sets, SD",
              empirical_p = "Empirical p",
              n_random = "Random sets")


  gt_tbl <- gt::gt(tbl) %>%
    gt::tab_header(title = title) %>%
    gt::cols_label(.list = as.list(labels[names(labels) %in% names(tbl)]))

  # p-values: "<0.001", two significant digits, or "not tested" when skipped.
  p_cols <- intersect(c("p_value", "p_adj","empirical_p"), names(tbl))
  if (length(p_cols) > 0) {
    gt_tbl <- gt::fmt(gt_tbl, columns = all_of(p_cols),
                      fns = function(x) ifelse(is.na(x), "not tested",
                                               ifelse(x < 0.001, "<0.001",
                                                      as.character(signif(x, 2)))))
  }

  # score differences and correlations: 3 decimals.
  num_cols <- intersect(c("median_diff", "median_diff_1", "median_diff_2",
                          "spearman_rho", "chi_sq", "observed_median_diff",
                          "null_mean", "null_sd"), names(tbl))
  if (length(num_cols) > 0) {
    gt_tbl <- gt::fmt_number(gt_tbl, columns = all_of(num_cols), decimals = 3)
  }

  gt::gtsave(gt_tbl, path)
  invisible(gt_tbl)
}


#' @description Describe the cohort: which patients have which samples
#' Counts patients (not samples) by what RNA-seq data they have, and by how many
#' metastases were sampled. This shows readers how many patients each analysis can
#' actually use.
#'
#' @param meta Sample table from build_metadata().
#' 
#' @return A gtsummary table.

cohort_table <- function(meta) {

  # One row per patient.
  patients <- meta %>%
    group_by(patient) %>%
    summarize(has_primary = any(tissue == "Primary"),
              # same value on every row of a patient
              n_mets = first(n_mets),            
              .groups = "drop") %>%
    mutate(samples = case_when(has_primary & n_mets > 0 ~ "Primary and metastasis (paired)",
                               has_primary              ~ "Primary only",
                               TRUE                     ~ "Metastasis only"),
           n_mets = factor(n_mets))

  patients %>%
    select(samples, n_mets) %>%
    gtsummary::tbl_summary(label = list(samples ~ "Samples with RNA-seq",
                                        n_mets  ~ "Metastases sampled"))
}
