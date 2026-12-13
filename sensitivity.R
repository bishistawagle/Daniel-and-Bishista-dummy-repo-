# R/sensitivity.R
# ------------------------------------------------------------------------------
# Sensitivity analysis: does the main result depend on an arbitrary choice?
#
# Our scores depend on one judgment call: how rarely detected a gene may be before
# we discard it (min_detect_frac). Here we repeat the main all-metastases
# comparison at several cutoffs. If the conclusions barely change, they do not
# depend on that choice; if they do change, that is important to know.
#
# Assumes: library(tidyverse) has been loaded and R/scoring.R, R/pairing.R have
# been sourced.
# ------------------------------------------------------------------------------


#' @description Repeat the primary-vs-metastasis comparison at several gene-detection cutoffs.
#'
#' For each cutoff: re-filter the genes, re-score every sample, then compare each
#' signature between primaries and (all) metastases with the paired test.
#'
#' @param expr Numeric matrix, genes x samples (tumor samples only).
#' 
#' @param gene_sets Named list of gene signatures (see score_signatures()).
#' 
#' @param meta Sample table from build_metadata().
#' 
#' @param fracs Numeric vector of cutoffs to try (each between 0 and 1).
#' 
#' @param min_pairs Minimum number of patient pairs required to run the test.
#' 
#' @return Tibble with one row per signature per cutoff: signature,
#'   min_detect_frac, n_genes_kept, n_pairs, median_diff, n_up, p_value.

run_sensitivity <- function(expr, gene_sets, meta,
                            fracs = c(0.5, 0.7, 0.9), min_pairs = 6) {

  # Outer loop: one pass per cutoff.
  results <- lapply(fracs, function(frac) {
    scores <- score_signatures(expr, gene_sets, min_detect_frac = frac) %>%
      left_join(meta, by = "sample_id")
    n_genes_kept <- sum(rowMeans(expr > 0) >= frac)

    # Inner loop: one pass per signature.
    lapply(names(gene_sets), function(sig_name) {
      pairs <- make_pairs(scores, sig_name, "all")
      test_paired(pairs, min_pairs) %>%
        mutate(signature = sig_name, min_detect_frac = frac, n_genes_kept = n_genes_kept)
    }) %>% bind_rows()
  })

  bind_rows(results) %>%
    select(signature, min_detect_frac, n_genes_kept, n_pairs, median_diff, n_up, p_value)
}
