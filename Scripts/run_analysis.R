# scripts/run_analysis.R
# ==============================================================================
# MAIN SCRIPT: runs the whole project from raw data to figures and tables.
#
# Question: do EMT (mesenchymal) and stemness program scores change from a
# patient's primary breast tumor to her metastases in the AURORA cohort, and does
# the change depend on the site of metastasis or the number of metastases sampled?
#
# How to run: open the RStudio Project, Session > Restart R, then Source this file.
# Every step calls a function defined in the R/ folder; this script only decides
# WHAT to do and in what order. All settings are in the block just below.
#
# Outputs (created automatically):
#   results/scores.csv                      one row per tumor sample, all scores
#   results/tables/*.html                   result tables (formatted with gt)
#   results/figures/*.png                   all figures
# ==============================================================================


# ---- 0. Setup ----------------------------------------------------------------

library(tidyverse)

# Define every function in R/ (this only defines them; nothing runs yet).
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

#folder holding the input files (relative to the project root)
data_dir <- "data"  

#list of all analysis choices
config <- list(
  # Input files. The expression and site files are found by name pattern.
  expression_file = list.files(data_dir, pattern = "GSE209998", full.names = TRUE),
  site_file       = list.files(data_dir, pattern = "\\.xlsx$", full.names = TRUE),
  site_sheet      = "2.AURORA study",          # sheet of the supplement listing the samples
  site_column     = "Anatomic Site Groups",  # or "Anatomic Site Simplified" (more categories)
  min_site_n      = 0,                       # sites with fewer samples become "Other" (0 = none)

  # Gene sets. The NAMES (EMT, Stemness) become the signature names everywhere.
  gene_set_files = c(EMT      = file.path(data_dir, "EMT_mesenchymal_geneset.txt"),
                     Stemness = file.path(data_dir, "EMT_stemnes_geneset.txt")),

  # Newer symbols in the signature files -> symbols used in the matrix. Applied
  # only when the matrix lacks the first name and has the second.
  gene_rename_map = c(CCN1 = "CYR61", CCN2 = "CTGF", EPRS1 = "EPRS", MARS1 = "MARS"),

  # Analysis choices
  min_detect_frac   = 0.7,                      # keep genes detected in >= 70% of samples
  sensitivity_fracs = c(0.5, 0.7, 0.9),         # cutoffs tried in the sensitivity analysis
  min_pairs         = 6,                        # test a group only if it has >= 6 patients
  groupings         = c("all", "bin", "site"),  # which splits of the metastases to plot
  exclude_sites = "Others",                     # sites left out of the by-site scatterplot and site test
  n_random_sets     = 500                       # random gene sets for the null comparison (0 = skip)
)

# Stop if an input file is missing or ambiguous.
stopifnot("Expected exactly one expression file in the data folder" =
            length(config$expression_file) == 1,
          "Expected exactly one .xlsx site file in the data folder" =
            length(config$site_file) == 1)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)


# ---- 1. Load data and build the sample table ---------------------------------

expr       <- read_expression(config$expression_file)
site_table <- read_site_table(config$site_file, config$site_sheet, config$site_column)

meta <- build_metadata(colnames(expr), site_table,
                       min_site_n = config$min_site_n)
expr <- expr[, meta$sample_id]                           

gene_sets <- load_gene_sets(config$gene_set_files, rownames(expr), config$gene_rename_map)

message(nrow(meta), " tumor samples from ", n_distinct(meta$patient), " patients (",
        sum(meta$tissue == "Primary"), " primary, ",
        sum(meta$tissue == "Metastasis"), " metastases)")

# Table 1: who is in the study (counts of patients, not samples).
cohort_table(meta) %>%
  gtsummary::as_gt() %>%
  gt::gtsave("results/tables/cohort_summary.html")


# ---- 2. Score each sample for each signature ---------------------------------

scores <- score_signatures(expr, gene_sets, config$min_detect_frac) %>%
  # attach patient, tissue, site, etc.
  left_join(meta, by = "sample_id")        

# raw per-sample data
write_csv(scores, "results/scores.csv")    


# ---- 3. Paired primary-vs-metastasis figures and tables ----------------------

# titles for each way of splitting the metastases.
grouping_titles <- c(all  = "All metastases",
                     bin  = "By number of metastases sampled",
                     site = "By site of metastasis")

# will collect the whether bins differ results
group_differences <- list()   

# The same code runs for every signature and every grouping
for (sig_name in names(gene_sets)) {

  # One y-axis range per signature, shared by all of its figures
  ylims <- shared_ylims(scores, sig_name, config$groupings)

  for (grouping in config$groupings) {
    pairs <- make_pairs(scores, sig_name, grouping)
    stats <- test_paired(pairs, config$min_pairs)
    message(sig_name, " / ", grouping, ": ", n_distinct(pairs$patient),
            " patients with a primary and a metastasis")

    save_results_table(stats,
                       title = paste(sig_name, "-", grouping_titles[[grouping]]),
                       path  = paste0("results/tables/", sig_name, "_paired_", grouping, ".html"))

    figure <- paired_plot(pairs,
                          ylab  = paste(sig_name, "score (singscore)"),
                          ylims = ylims,
                          title = paste(sig_name, "-", grouping_titles[[grouping]]),
                          stats = stats)

    # Make the figure wider when there are more panels.
    ggsave(str_glue("results/figures/{sig_name}_paired_{grouping}.png"), figure,
           width = 2 + 2.5 * n_distinct(pairs$group), height = 5, dpi = 300)

    # With exactly two bins we can also ask whether the change differs between them.
    if (grouping == "bin" && n_distinct(pairs$group) == 2) {
      group_differences[[sig_name]] <- test_group_difference(pairs) %>%
        mutate(signature = sig_name, .before = 1)
    }
  }
}

if (length(group_differences) > 0) {
  save_results_table(bind_rows(group_differences),
                     title = "Does the change differ between 1 and 2+ metastases?",
                     path  = "results/tables/bin_group_difference.html")
}


# ---- 4. EMT vs. stemness: change-vs-change scatterplots -----------------------

# (a) Raw scores, one point per sample, colored by patient and by site.
ggsave("results/figures/scatter_by_patient.png",
       scatter_plot(scores, "patient"), width = 6.5, height = 5.5, dpi = 300)

ggsave("results/figures/scatter_by_site.png",
       scatter_plot(scores, "site_group", drop_sites = config$exclude_sites),
       width = 7.5, height = 5.5, dpi = 300)

# (b) Change from primary to metastasis.

ggsave("results/figures/change_scatter_all.png",
       change_scatter(scores, "all"), width = 7, height = 6, dpi = 300)

ggsave("results/figures/change_scatter_by_site.png",
       change_scatter(scores, "site", drop_sites = config$exclude_sites),
       width = 7.5, height = 6, dpi = 300)

# Do the two programs move together? The correlation is computed four ways: in all
# samples, in primaries, in metastases, and between patients' changes.
save_results_table(correlate_programs(scores),
                   title = "Correlation between the EMT and stemness scores",
                   path  = "results/tables/emt_stemness_correlation.html")


# ---- 5. Sensitivity analysis: does the gene-detection cutoff matter? ---------

sensitivity <- run_sensitivity(expr, gene_sets, meta,
                               fracs = config$sensitivity_fracs,
                               min_pairs = config$min_pairs)

save_results_table(sensitivity,
                   title = "Main result at different gene-detection cutoffs",
                   path  = "results/tables/sensitivity_detect_frac.html")
ggsave("results/figures/sensitivity_detect_frac.png", sensitivity_plot(sensitivity),
       width = 6.5, height = 4.5, dpi = 300)
print(sensitivity)


# ---- 6. Is the change larger than for random gene sets? ----------------------

# Random gene sets of the same size and average expression show how much a score
# can shift for reasons unrelated to the signature
if (config$n_random_sets > 0) {
  null_result <- run_null_gene_sets(expr, gene_sets, meta,
                                    n_random = config$n_random_sets,
                                    min_detect_frac = config$min_detect_frac)
  save_results_table(null_result$summary,
                     title = "Observed change vs. random gene sets",
                     path  = "results/tables/random_gene_sets.html")
  ggsave("results/figures/random_gene_sets.png", null_plot(null_result),
         width = 9, height = 4, dpi = 300)
}


# ---- 7. Does the change differ between sites? ---------------------------------

site_heterogeneity <- bind_rows(lapply(names(gene_sets), function(sig_name) {
  make_pairs(scores, sig_name, "site") %>%
    test_site_heterogeneity(drop_sites = config$exclude_sites) %>%
    mutate(signature = sig_name, .before = 1)
}))
save_results_table(site_heterogeneity,
                   title = "Is the primary-to-metastasis change the same at every site?",
                   path  = "results/tables/site_heterogeneity.html")


message("Done. See the results folder.")
