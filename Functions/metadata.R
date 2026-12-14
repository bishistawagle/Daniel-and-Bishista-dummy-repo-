# R/metadata.R
# ------------------------------------------------------------------------------
# Functions that turn the sample IDs (column names of the expression matrix) into
# a table describing each sample: which patient, primary or metastasis, how many
# metastases that patient has, and where each metastasis is.
#
# Assumes: library(tidyverse) has been loaded.
# ------------------------------------------------------------------------------


#' @description Parse AURORA sample IDs into design variables.
#' An ID looks like "AUR-AFEA-TTM4-A-1-1-R-A742-41":
#'  AFEA = patient code
#'  TTM  = tissue type (TTP primary tumor, TTM metastasis, NT normal tissue)
#'  4    = sample number within that tissue type
#' The remaining pieces are lab/batch codes that we do not use.
#'
#' @param ids Character vector of sample IDs.
#' 
#' @return Tibble with columns: sample_id, patient, tissue (factor with levels
#'   Primary, Metastasis, Normal), replicate (integer).
#'   Stops with an error if any ID does not match the expected pattern.
#'   
parse_sample_ids <- function(ids) {
  # Regular expression, read left to right:
  #   ^AUR-          the ID starts with "AUR-"
  #   ([A-Z0-9]+)    group 1: patient code (letters/digits)
  #   -(TTP|TTM|NT)  group 2: tissue type code
  #   (\\d+)-        group 3: sample number, followed by a dash
  
  pattern <- "^AUR-([A-Z0-9]+)-(TTP|TTM|NT)(\\d+)-"
  
  #  matches each ID in ids against the pattern
  # column 1 = entire matched string match, 2-4 = groups
  match <- str_match(ids, pattern)

  # Checks if any sample IDs failed to match the pattern
  if (anyNA(match[, 1])) {
    no_match <- ids[is.na(match[, 1])]
    stop("Unrecognized sample ID (showing first 3 of ",length(no_match), "): ",
         paste(head(no_match, 3), collapse = ", "))
  }

  tissue_names <- c(TTP = "Primary", TTM = "Metastasis", NT = "Normal")

  tibble(
    sample_id = ids,
    patient   = match[, 2],
    tissue    = factor(unname(tissue_names[match[, 3]]),
                       levels = c("Primary", "Metastasis", "Normal")),
    replicate = as.integer(match[, 4])
  )
}

#' @description Build the sample metadata table used by the whole analysis.
#'
#' Steps: parse IDs -> keep tumors only -> count metastases per patient and bin
#' the counts -> attach the site of each metastasis.
#'
#' @param sample_ids Character vector of sample IDs (the matrix column names).
#' 
#' @param site_table Tibble from read_site_table(): columns short_barcode, site.
#' 
#' @param bin_breaks Cut points for the "number of metastases" bins. The default
#'   c(0, 1, Inf) gives two bins: 1 metastasis vs. 2 or more. (For our data, only 
#'   3 patients have 4+ metastases, so finer bins would be too small to test in our data.)
#'   
#' @param min_site_n Sites with fewer samples than this are merged into "Other".
#'   The default 0 merges nothing.
#'
#' @return Tibble: one row per TUMOR sample with columns sample_id, patient,
#'   tissue, replicate, n_mets, n_mets_bin, short_barcode, site, site_group.
#'   n_mets counts only metastases that have RNA-seq data, not every metastasis
#'   the patient had. Primary samples get site "Primary".

build_metadata <- function(sample_ids, site_table,
                           min_site_n = 0) {

  meta <- parse_sample_ids(sample_ids) %>%
    # our question is about tumors so normal not needed
    filter(tissue != "Normal") %>%                      
    mutate(tissue = droplevels(tissue)) %>%
    group_by(patient) %>%
    # metastases sampled per patient
    mutate(n_mets = sum(tissue == "Metastasis")) %>%    
    ungroup() %>%
    # mutate and case_when() to create n_mets_bin. A patient with 0 metastases 
    # gets NA, which is fine because the bin is only ever used on metastasis 
    # samples. NOTE: change this code for increased binning!
    mutate(n_mets_bin = factor(case_when(
        n_mets == 1 ~ "1 metastasis",
        n_mets >= 2 ~ "2+ metastases"), levels = c("1 metastasis", "2+ metastases")), 
      short_barcode = str_extract(sample_id,
                                     "^AUR-[A-Z0-9]+-(TTP|TTM)\\d+")) %>%
    left_join(site_table, by = "short_barcode") %>%
    
    # all primary tumors classified as primary for site because comparison is
    # between primary and metastasis
    mutate(site = if_else(tissue == "Primary", "Primary", site))

  # checks for tumors with missing sites
  no_site <- meta$sample_id[is.na(meta$site)]
  if (length(no_site) > 0) {
    stop(length(no_site), " sample(s) have no site, e.g. ",
         paste(head(no_site, 3), collapse = ", "),
         ". Check that the barcodes in the site file match the sample IDs.")
  }

  # Make site a factor with "Primary" first, so plots list it first.
  meta$site_group <- factor(meta$site)
  if (min_site_n > 0) {
    meta$site_group <- fct_lump_min(meta$site_group, min = min_site_n,
                                             other_level = "Other")
  }
  meta$site_group <- fct_relevel(meta$site_group, "Primary")

  # The join must not have duplicated or lost any sample.
  stopifnot(!anyDuplicated(meta$sample_id))
  meta
}
