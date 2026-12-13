# R/scoring.R
# ------------------------------------------------------------------------------
# Turns the expression matrix into ONE score per sample per gene signature,
# using the Bioconductor package singscore (Foroutan et al., 2018).
#
# How singscore works(for each sample separately):
#   1. rank every gene from lowest to highest expression
#   2. average the ranks of the signature's genes
#   3. rescale that average to run from -0.5 (all signature genes at the very
#      bottom) to +0.5 (all at the very top); 0 means "scattered at random"
# Because each sample is scored on its own, a sample's score does not change if
# other samples are added or removed.
#
# Note: scores reflect the relative expression ranks of signature genes within
# each sample, not their absolute expression levels. Therefore DIFFERENCES between
# samples are what's meaningful, not the absolute value.
# ------------------------------------------------------------------------------


#' @description Score every sample against every gene signature.
#'
#' @param expr Numeric matrix, genes (rows) x samples (columns), row names = gene
#'   symbols, column names = sample IDs.
#'   
#' @param gene_sets Named list of character vectors (gene symbols), e.g.
#' 
#'   list(EMT = c("gene1", "gene2", ...), Stemness = c("gene1", "gene2", ...)). 
#'   In our case, signatures are treated as "expected to be higher when the program is active".
#'   
#' @param min_detect_frac Genes are kept only if their expression is above 0 in at
#'   least this fraction of samples (0 to 1). Genes that are zero in most samples
#'   have mostly tied ranks, which adds noise to the scores. Default value of 0.7
#'   means a gene must be detcetd in at least 70% of samples to be retained for scoring.
#'   
#' @return Tibble with one row per sample: sample_id, then one column per
#'   signature holding that sample's score.
#'   Warns if more than 10% of a signature's genes are missing after filtering;
#'   stops if none are found.

score_signatures <- function(expr, gene_sets, min_detect_frac = 0.7) {
  stopifnot("min_detect_frac must be between 0 and 1" =
              min_detect_frac >= 0 && min_detect_frac <= 1)

  # Step 1: remove genes that are rarely detected.
  keep <- rowMeans(expr > 0) >= min_detect_frac 
  expr_filtered <- expr[keep, , drop = FALSE]
  message("Kept ", nrow(expr_filtered), " of ", nrow(expr),
          " genes (detected in at least ", 100 * min_detect_frac, "% of samples)")

  # Step 2: rank genes within each sample (each column is ranked independently).
  ranked <- singscore::rankGenes(expr_filtered)

  # Step 3: score each signature. The loop runs once per signature, so adding a
  # third signature later needs no new code, just one more entry in gene_sets.
  scores <- tibble::tibble(sample_id = colnames(expr_filtered))

  for (set_name in names(gene_sets)) {
    genes   <- gene_sets[[set_name]]
    
    #identifies genes from current signature that are actually present in filtered expression matrix
    present <- intersect(genes, rownames(expr_filtered))

    #identifies genes absent from the matrix, or removed by the filter
    not_scored <- setdiff(genes, present)   
    if (length(not_scored) > 0) {
      message(set_name, ": ", length(not_scored), " gene(s) not scored: ",
              paste(not_scored, collapse = ", "))
    }

    if (length(present) == 0) {
      stop("None of the genes in '", set_name, "' were found in the expression matrix.")
    }
    
    # flags user if very few original signature genes are available after filtering
    if (length(present) < 0.9 * length(genes)) {
      warning(set_name, ": only ", length(present), " of ", length(genes),
              " genes found after filtering. Check gene symbols or whether this is correct
              signature to be screening.")
    }

    gene_set <- GSEABase::GeneSet(present, setName = set_name)
    
    # Note upSet = gene_set tells singscore that these genes are expected to be upregulated
    # can be modified if does not apply to certain gene_set
    result   <- singscore::simpleScore(ranked, upSet = gene_set)  

    # checks that the number of score rows returned by singscore matches numbers of samples 
    # filtered in expression matrix
    stopifnot(nrow(result) == ncol(expr_filtered))
    scores[[set_name]] <- result$TotalScore
  }

  scores
}
