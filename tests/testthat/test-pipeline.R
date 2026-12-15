# tests/testthat/test-pipeline.R
# ------------------------------------------------------------------------------
# Checks functions for various failures.
#
# Run from the project root with:  testthat::test_dir("tests/testthat")
# ------------------------------------------------------------------------------

library(testthat)
library(tidyverse)

# testthat runs from inside tests/testthat/, so the R/ folder is two levels up.
source("../../R/io.R")
source("../../R/metadata.R")
source("../../R/scoring.R")
source("../../R/pairing.R")
source("../../R/sensitivity.R")
source("../../R/tables.R")
source("../../R/plotting.R")


# ---- metadata ----------------------------------------------------------------

test_that("parse_sample_ids recovers patient, tissue and replicate", {
  ids <- c("AUR-AFEA-TTP1-A-1-0-R-A741-41",
           "AUR-AFEA-TTM4-A-1-1-R-A742-41",
           "AUR-AFE5-NT1-A-1-1-R-A742-41")
  out <- parse_sample_ids(ids)
  expect_equal(out$patient, c("AFEA", "AFEA", "AFE5"))
  expect_equal(as.character(out$tissue), c("Primary", "Metastasis", "Normal"))
  expect_equal(out$replicate, c(1L, 4L, 1L))
})

test_that("parse_sample_ids stops on a malformed ID", {
  expect_error(parse_sample_ids("not-a-valid-id"))
})

test_that("build_metadata drops normals, counts metastases and attaches sites", {
  ids <- c("AUR-P1-TTP1-x", "AUR-P1-TTM1-x", "AUR-P1-TTM2-x",
           "AUR-P2-TTP1-x", "AUR-P2-TTM1-x", "AUR-P2-NT1-x")
  sites <- tibble(short_barcode = c("AUR-P1-TTM1", "AUR-P1-TTM2", "AUR-P2-TTM1"),
                  site          = c("Liver", "Brain", "Liver"))
  meta <- build_metadata(ids, sites)

  # the NT sample is gone
  expect_equal(nrow(meta), 5)                                   
  expect_equal(unique(meta$n_mets[meta$patient == "P1"]), 2)
  expect_equal(unique(meta$n_mets[meta$patient == "P2"]), 1)
  expect_equal(as.character(meta$n_mets_bin[meta$patient == "P1"][1]), "2+ metastases")
  expect_equal(levels(meta$n_mets_bin), c("1 metastasis", "2+ metastases"))
  expect_equal(as.character(meta$site_group[meta$tissue == "Primary"]), c("Primary", "Primary"))
  # Primary listed first
  expect_equal(levels(meta$site_group)[1], "Primary")           
})

test_that("build_metadata stops when a metastasis has no site", {
  ids   <- c("AUR-P1-TTP1-x", "AUR-P1-TTM1-x")
  # does not match
  sites <- tibble(short_barcode = "AUR-P9-TTM1", site = "Liver")  
  expect_error(build_metadata(ids, sites), "no site")
})


# ---- gene sets ---------------------------------------------------------------

test_that("load_gene_sets renames old symbols, removes blanks and duplicates", {
  f <- tempfile(fileext = ".txt")
  # blank line + duplicate with a space
  writeLines(c("CCN2", "FN1", "", "FN1 "), f)   
  # this matrix uses the OLD symbol
  matrix_genes <- c("CTGF", "FN1")                 
  out <- load_gene_sets(c(EMT = f), matrix_genes, rename_map = c(CCN2 = "CTGF"))
  expect_equal(out$EMT, c("CTGF", "FN1"))
})

test_that("load_gene_sets leaves symbols alone when the matrix already has them", {
  f <- tempfile(fileext = ".txt")
  writeLines(c("CCN2", "FN1"), f)
  # this matrix uses the NEW symbol
  matrix_genes <- c("CCN2", "FN1")                  
  out <- load_gene_sets(c(EMT = f), matrix_genes, rename_map = c(CCN2 = "CTGF"))
  # not renamed
  expect_equal(out$EMT, c("CCN2", "FN1"))           
})


# ---- scoring -----------------------------------------------------------------

test_that("top and bottom ranked signatures hit the score limits", {
  # One sample whose gene g1 has the lowest value and g200 the highest.
  m  <- matrix(1:200, ncol = 1, dimnames = list(paste0("g", 1:200), "s1"))
  hi <- score_signatures(m, list(sig = paste0("g", 181:200)))   # the 20 highest genes
  lo <- score_signatures(m, list(sig = paste0("g", 1:20)))      # the 20 lowest genes
  expect_equal(hi$sig,  0.5)
  expect_equal(lo$sig, -0.5)
})

# ---- pairing and testing -----------------------------------------------------

test_that("make_pairs gives one row per patient and averages metastases", {
  scores <- tibble(
    patient = c("A", "A", "A", "B", "B"),
    tissue  = factor(c("Primary", "Metastasis", "Metastasis", "Primary", "Metastasis"),
                     levels = c("Primary", "Metastasis")),
    EMT     = c(1, 2, 4, 5, 6)
  )
  pairs <- make_pairs(scores, "EMT", "all")
  # patients A and B
  expect_equal(nrow(pairs), 2)                                  
  expect_equal(pairs$Primary[pairs$patient == "A"], 1)
  # mean of 2 and 4
  expect_equal(pairs$Metastasis[pairs$patient == "A"], 3)       
})

test_that("make_pairs drops patients that lack a primary or a metastasis", {
  scores <- tibble(
    patient = c("A", "A", "B", "C"),
    tissue  = factor(c("Primary", "Metastasis", "Primary", "Metastasis"),
                     levels = c("Primary", "Metastasis")),
    EMT     = c(1, 2, 3, 4)
  )
  # B has no metastasis, C no primary
  expect_equal(make_pairs(scores, "EMT", "all")$patient, "A")   
})


# ---- random gene sets --------------------------------------------------------

test_that("run_null_gene_sets returns one random value per set and a summary", {
  set.seed(3)
  n <- 8
  samples <- c(paste0("p", 1:n), paste0("m", 1:n))
  expr <- matrix(rexp(200 * 2 * n), nrow = 200,
                 dimnames = list(paste0("g", 1:200), samples))
  meta <- tibble(sample_id = samples,
                 patient   = rep(paste0("pt", 1:n), 2),
                 tissue    = factor(rep(c("Primary", "Metastasis"), each = n),
                                    levels = c("Primary", "Metastasis")))
  out <- run_null_gene_sets(expr, list(A = paste0("g", 1:10)), meta,
                            n_random = 20, n_bins = 5)
  expect_equal(nrow(out$null), 20)
  expect_equal(nrow(out$summary), 1)
  expect_true(out$summary$empirical_p > 0 && out$summary$empirical_p <= 1)
  expect_s3_class(null_plot(out), "ggplot")
})


# ---- program correlation ------------------------------

test_that("correlate_programs gives rho = 1 when the two scores always move together", {
  n <- 8
  scores <- tibble(patient  = rep(paste0("p", 1:n), 2),
                   tissue   = factor(rep(c("Primary", "Metastasis"), each = n),
                                     levels = c("Primary", "Metastasis")),
                   EMT      = c(1:n, 2 * (1:n)),
                   Stemness = c(1:n, 2 * (1:n)))
  out <- correlate_programs(scores)
  expect_equal(nrow(out), 4)
  expect_equal(out$spearman_rho, rep(1, 4))
})

