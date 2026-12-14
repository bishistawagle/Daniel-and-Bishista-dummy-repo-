# R/sensitivity.R
# ------------------------------------------------------------------------------
# # Checks on the main result:
#   run_sensitivity()      does it depend on the gene-detection cutoff?
#   run_null_gene_sets()   is a change this size unusual for random gene sets?
#
# Our scores depend on one judgment call: how rarely detected a gene may be before
# we discard it (min_detect_frac). Here we repeat the main all-metastases
# comparison at several cutoffs. If the conclusions barely change, they do not
# depend on that choice; if they do change, that is important to know.
#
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

#' @description  Random gene-set comparison. We want to answer whether the observed 
#' EMT and stemness changes unusual relative to randomly selected genes with similar expression levels?Compare the observed change with the change for random gene sets.
#' Tests whether the primary-to-metastasis change observed for each biological
#' signature is unusual relative to changes observed in randomly generated gene
#' sets of the same size. 
#' #' For each signature, the function:
#'   1. Filters genes using the specified detection cutoff.
#'   2. Groups eligible genes into bins based on average expression.
#'   3. Generates random gene sets by sampling genes from the same expression
#'      bins as the original signature genes.
#'   4. Calculates the median patient-matched primary-to-metastasis score change
#'      for each random gene set.
#'   5. Compares the observed signature change with the resulting null
#'      distribution to estimate an empirical p-value.
#' 
#' NOTE: This is a ROUGH draft. I know it kind of uses things defined in other functions
#' but did not know a better way to do it.
#'
#' @param expr Numeric matrix, genes x samples (tumor samples, same order as `meta`).
#' 
#' @param gene_sets Named list of gene signatures.
#' 
#' @param meta Sample table from build_metadata() (rows in the same order as the
#'   columns of `expr`).
#'   
#' @param n_random Number of random gene sets per signature.
#' 
#' @param min_detect_frac Gene-detection cutoff, as in score_signatures().
#' 
#' @param n_bins Number of average-expression bins used to match random genes.
#' 
#' @param seed Random seed, so the result is reproducible.
#' 
#' @return A list with three tibbles: `null` (signature, median_diff for every
#'   random set), `observed` (signature, median_diff for the real signature) and
#'   `summary` (signature, observed_median_diff, null_mean, null_sd, empirical_p,
#'   n_random). empirical_p is the share of random sets whose change is at least
#'   as large (in absolute value) as the observed change.

run_null_gene_sets <- function(expr, gene_sets, meta, n_random = 500,
                               min_detect_frac = 0.7, n_bins = 20, seed = 1) {
  set.seed(seed)
  
  #filters genes by detection rate
  expr_filtered <- expr[rowMeans(expr > 0) >= min_detect_frac, , drop = FALSE]
  stopifnot("expr and meta must have the same samples in the same order" =
              identical(colnames(expr_filtered), meta$sample_id))
  
  ranked   <- singscore::rankGenes(expr_filtered) 
  
  # calculates average expression of every gene across all samples and divides
  # them into approximately equally sized groups as determined by n_bins
  gene_bin <- dplyr::ntile(rowMeans(expr_filtered), n_bins)  
  
  #assigns gene names to bin assignments
  names(gene_bin) <- rownames(expr_filtered)                 
  
  # Median primary-to-metastasis change in the score of a list of genes
  median_change <- function(genes) {
    scored <- meta %>%
      mutate(score = singscore::simpleScore(ranked, upSet = GSEABase::GeneSet(genes, setName = "x"))$TotalScore)
    pairs <- make_pairs(scored, "score", "all")
    median(pairs$Metastasis - pairs$Primary)
  }
  
  
  results <- lapply(names(gene_sets), function(sig_name) {
    # what genes actually remain in filtered expression matrix
    genes      <- intersect(gene_sets[[sig_name]], rownames(expr_filtered))
    
    # creates pool of genes excluding those already in the tested signature
    candidates <- setdiff(rownames(expr_filtered), genes)  
    
    # divides candidate genes into respective expression bins defined above
    pool       <- split(candidates, gene_bin[candidates])    
    
    # repeats random gene-set generation, each iteration generates one random geneset
    # and calculates its median change
    random <- vapply(seq_len(n_random), function(i) {
      # For each signature gene, draw one random gene from the same expression bin
      picked <- vapply(as.character(gene_bin[genes]),
                       function(b) sample(pool[[b]], 1), character(1))
      
      #removes duplicate genes from random set
      median_change(unique(picked))
    }, numeric(1))
    
    list(null     = tibble(signature = sig_name, median_diff = random),
         observed = tibble(signature = sig_name, median_diff = median_change(genes)))
  })
  
  null     <- bind_rows(lapply(results, `[[`, "null"))
  observed <- bind_rows(lapply(results, `[[`, "observed"))
  
  summary_table <- null %>%
    group_by(signature) %>%
    summarise(null_mean = mean(median_diff), null_sd = sd(median_diff),
              n_random = n(), .groups = "drop") %>%
    left_join(rename(observed, observed_median_diff = median_diff), by = "signature") %>%
    rowwise() %>%
    
    # Empirical two-sided p-value: proportion of random gene sets with an absolute median 
    # change at least as large as the observed change; assumes the null distribution is approximately centered at zero
    mutate(empirical_p = (1 + sum(abs(null$median_diff[null$signature == signature]) >=
                                    abs(observed_median_diff))) / (n_random + 1)) %>%
    ungroup() %>%
    select(signature, observed_median_diff, null_mean, null_sd, empirical_p, n_random)
  
  list(null = null, observed = observed, summary = summary_table)
}
