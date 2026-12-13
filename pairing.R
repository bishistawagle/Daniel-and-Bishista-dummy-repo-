# R/pairing.R
# ------------------------------------------------------------------------------
# Turns per-sample scores into PAIRED data (one primary value and one metastasis
# value per patient) and tests whether metastases differ from primaries.
#
# Why one value per patient? A patient can have several metastases. If each
# counted separately, patients with many samples would dominate and the samples
# would not be independent. Averaging gives each patient equal weight.
#
# Assumes: library(tidyverse) has been loaded.
# ------------------------------------------------------------------------------


#' @description Build the paired table for one signature.
#'
#' @param scores Tibble with one row per tumor sample. Must contain: patient,
#'   tissue ("Primary"/"Metastasis"), a column named by `signature`, and, for the
#'   grouped versions, n_mets_bin and site_group.
#'   
#' @param signature Name of the score column to use (e.g. "EMT" or "Stemness").
#' 
#' @param grouping How to split the metastases:
#'   "all"  = treat all metastases as one group
#'   "bin"  = group metastases according to metastatic burden (n_mets_bin)
#'   "site" = group metastases according to metastatic site (site_group)

#' @return Tibble with one row per patient per group: patient, group, Primary
#'   (that patient's mean primary score), Metastasis (her mean score over the
#'   metastases in that group). Only patients with BOTH a primary and at least
#'   one metastasis in the group are kept. A patient with metastases at several
#'   sites appears once in each site's group.

make_pairs <- function(scores, signature, grouping = c("all", "bin", "site")) {
  # error if grouping not one of the three options
  grouping <- match.arg(grouping)  
  
  #checks if requested signature exists as a column in scores
  stopifnot(signature %in% names(scores))

  #extract the selected siganture scores into a common column called score
  selected_scores <- scores %>% mutate(score = .data[[signature]])

  #extract primary tumor measurements
  primary <- selected_scores %>%
    filter(tissue == "Primary") %>%
    group_by(patient) %>%
    summarize(Primary = mean(score))

  # One metastasis value per patient per group.
  metastases <- selected_scores %>%
    filter(tissue == "Metastasis") %>%
    # define metastatic groups according to selected grouping strategy
    mutate(group = switch(grouping,
                          all  = "All metastases",
                          bin  = droplevels(n_mets_bin),
                          site = droplevels(site_group))) %>%
    filter(!is.na(group)) %>%
    group_by(patient, group) %>%
    summarize(Metastasis = mean(score), .groups = "drop")

  pairs <- inner_join(primary, metastases, by = "patient")

  # Safety check: each patient appears at most once per group.
  stopifnot(!anyDuplicated(pairs[c("patient", "group")]))
  pairs
}


#' @description Paired Wilcoxon signed-rank test within each group to assess
#' whether signature scores differ between primary tumors and metastases. 
#'
#' @param pairs Output of make_pairs().
#' 
#' @param min_pairs Groups with fewer pairs than this are NOT tested (p = NA).
#'   With only 5 pairs, the smallest possible two-sided exact p-value is 0.0625,
#'   so a test could never reach significance.
#'   
#' @return Tibble, one row per group: group, n_pairs, median_diff (median of
#'   metastasis minus primary), n_up (patients whose score went up), p_value, and
#'   p_adj (Benjamini-Hochberg correction across the groups in this table; for a
#'   single group it equals p_value).

test_paired <- function(pairs, min_pairs = 6) {
  pairs %>%
    group_by(group) %>%
    summarize(
      n_pairs     = n(),
      median_diff = median(Metastasis - Primary),
      n_up        = sum(Metastasis > Primary),
      p_value     = if (n() < min_pairs) {
        NA_real_                                   # too few pairs: skip the test
      } else {
        # tryCatch returns NA instead of crashing if the test cannot be computed
        tryCatch(wilcox.test(Metastasis, Primary, paired = TRUE)$p.value,
                 error = function(e) NA_real_)
      },
      .groups = "drop"
    ) %>%
    # adjust p-value for false discovery when many statistical tests
    mutate(p_adj = p.adjust(p_value, method = "BH"))
}


#' @description Test whether the primary-to-metastasis change differs between TWO groups.
#'
#' test_paired() asks "did the score change within this group?". This function
#' asks the different question "is the change bigger in one group than the other?"
#' using a Wilcoxon rank-sum test on each patient's change (metastasis - primary).
#' A patient who appears in both groups counts in both, so treat the result as
#' exploratory.
#'
#' @param pairs Output of make_pairs() containing exactly two groups.
#' 
#' @return One-row tibble: group_1, group_2, median_diff_1, median_diff_2,
#'   p_value. Stops with an error unless there are exactly two groups.

test_group_difference <- function(pairs) {
  individual_patient_difference <- pairs %>% mutate(diff = Metastasis - Primary)

  groups <- levels(factor(individual_patient_difference$group))
  stopifnot("This comparison needs exactly two groups" = length(groups) == 2)

  tibble::tibble(
    group_1       = groups[1],
    group_2       = groups[2],
    #calculates median primary to metastasis change in groups
    median_diff_1 = median(individual_patient_difference$diff[individual_patient_difference$group == groups[1]]),
    median_diff_2 = median(individual_patient_difference$diff[individual_patient_difference$group == groups[2]]),
    p_value       = wilcox.test(diff ~ group, data = individual_patient_difference)$p.value
  )
}


#' @description Compute ONE y-axis range for all figures of a signature.
#'
#' Using the same range for the "all", "bin" and "site" figures means a change in
#' one figure can be compared by eye with a change in another.
#'
#' @param scores Tibble of sample scores (as for make_pairs()).
#' 
#' @param signature Name of the score column.
#' 
#'
#' @param groupings Which groupings will be plotted, e.g. c("all", "bin", "site").
#' 
#' @param pad Extra room added at the bottom and top.
#' 
#' @param label_room Extra room added at the top for the n / p-value text.
#' 
#' @return Length-2 numeric vector: lower and upper y limit.

shared_ylims <- function(scores, signature, groupings, pad = 0.01, label_room = 0.03) {
  all_pairs <- bind_rows(lapply(groupings, function(g) make_pairs(scores, signature, g)))
  range(c(all_pairs$Primary, all_pairs$Metastasis)) + c(-pad, pad + label_room)
}
