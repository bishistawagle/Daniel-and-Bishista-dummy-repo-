# R/read_data.R
# ------------------------------------------------------------------------------
# Functions that READ files from disk and return clean R objects.
#
# Assumes: library(tidyverse) has been loaded (scripts/run_analysis.R does this).
# ------------------------------------------------------------------------------


#' @description Read the AURORA expression matrix.
#'
#' The AURORA file is a table with one row per gene and one column per sample. 
#' The first column holds gene symbols; every other column holds 
#' upper-quartile-normalized (UQN) expression values for one sample.
#'
#' @param path Path to the expression file (.txt, or compressed .gz).
#' 
#' @return Numeric matrix: genes (rows) x samples (columns), with gene symbols as
#'   row names and sample IDs as column names.

read_expression <- function(path) {
  # check.names = FALSE keeps sample IDs exactly as written (R would otherwise
  # rewrite the dashes in "AUR-AFEA-TTM4-..." into dots).
  
  raw <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  
  #Header cell above the gene-name column is blank in AURORA file, so rename
  
  colnames(raw)[1] <- "gene"
  
  # Remove any gene names that occur more than once. In this dataset, observed
  # duplicates were ("1-Mar", "2-Mar") which likely arose from erroneous 
  # spreadsheet conversion of dates.
  
  # NOTE: THIS DROPS EVERY COPY OF DUPLICATED GENE. For this data it is fine, 
  # because these are not real genes and are also not in our gene signatures
  # used later on. If applying to other data, sets change accordingly.
  
  duplicated_genes <- raw$gene[duplicated(raw$gene)]
  if (length(duplicated_genes) > 0) {
    message("Removing duplicated gene names: ",
            paste(unique(duplicated_genes), collapse = ", "))
    raw <- raw[!raw$gene %in% duplicated_genes, ]
  }
  
  # Convert from a data frame to a matrix: singscore needs a matrix with
  # rows = genes, columns = samples, with matrix values being expression levels.

  expr <- as.matrix(raw[, -1])
  rownames(expr) <- raw$gene
  expr
}


#' @description Read one or more gene set files into a named list.
#' Each file is a plain text file with one gene symbol per line.
#'
#' @param files Named character vector of file paths. The NAMES become the
#'   signature names, e.g. c(EMT = "path/a.txt", Stemness = "path/b.txt").
#'   
#' @param rename_map Optional named character vector of symbol updates, written
#'   c(symbol_in_file = "symbol_in_matrix"). Needed because sometimes the 
#'   signature files use newer gene symbols than the expression matrix or vice versa
#'   (e.g. in our dataset CCN2 is called CTGF in the matrix).
#'   
#' @return Named list: one character vector of unique gene symbols per signature.

load_gene_sets <- function(files, rename_map = NULL) {
  lapply(files, function(file) {
    # trimws removes stray spaces
    genes <- trimws(readLines(file, warn = FALSE))  
    
    # drop blank lines
    genes <- genes[genes != ""]                     
    
    if (!is.null(rename_map)) {
      replacement  <- unname(rename_map[genes]) 
      # keeps only genes that have replacement, whose current name not found
      # in expression matrix and whose replacement name IS found in expression matrix
      needs_rename <- !is.na(replacement) &
        !genes %in% available_genes &               
        replacement %in% available_genes
      
      if (any(needs_rename)) {
        message("Renamed gene symbols: ",
                paste(genes[needs_rename], "->", replacement[needs_rename], collapse = ", "))
        genes[needs_rename] <- replacement[needs_rename]
      }
    }
    unique(genes)
  })
}

#' @description Read the site of each tumor sample from the AURORA supplementary 
#' Excel file. Supplementary Table 2 of the AURORA paper lists every sample with its
#' anatomic site. This function keeps only the samples that have RNA-seq data and
#' returns a small lookup table. It is the one place that knows the supplement's
#' column names, so if the layout changes, only this function needs editing.
#'
#' @param path Path to the supplementary .xlsx file.
#' 
#' @param sheet Name of the sheet that holds the AURORA samples.
#' 
#' @param site_column Which column to use for site, e.g. "Anatomic Site Groups"
#'   (fewer, broader categories) or "Anatomic Site Simplified" (more categories).
#' @return Tibble with columns short_barcode (e.g. "AUR-AFEA-TTM4") and site.
#'   Stops with an error if any barcode appears twice.

read_site_table <- function(path, sheet = "2.AURORA study",
                            site_column = "Anatomic Site Groups") {
  raw <- readxl::read_excel(path, sheet = sheet)
  
  needed  <- c("Short barcode", "RNA Seq FreezeSet 123", site_column)
  missing <- setdiff(needed, names(raw))
  if (length(missing) > 0) {
    stop("Column(s) not found in sheet '", sheet, "': ",
         paste(missing, collapse = ", "))
  }
  
  lookup <- raw %>%
    # samples that have RNA-seq
    filter(`RNA Seq FreezeSet 123` == "Sequenced") %>%   
    
    select(short_barcode = `Short barcode`, site = all_of(site_column)) %>%
    # exact repeated rows are harmless
    distinct()                                          
  
  # If the same barcode still appears twice, it has two different sites so stop
  if (anyDuplicated(lookup$short_barcode) > 0) {
    stop("Some barcodes appear more than once with different sites.")
  }
  lookup
}