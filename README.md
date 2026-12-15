# EMT and Stemness Programs in Primary vs. Metastatic Breast Tumors (AURORA)

This project asks whether two transcriptional programs, a mesenchymal ("EMT") program and a stemness program, change when a breast tumor spreads, using RNA-seq from the AURORA US Metastasis Project, where primary tumors and metastases come from the same patients.

## Project overview

**Background:**

Breast cancer is the most common malignancy in women worldwide accounting for 25% of cancer cases and 15% of cancer deaths. Although breast cancer is highly treatable when detected early, metastatic disease remains responsible for the vast majority of breast-cancer related deaths. Epithelial-to-mesenchymal transition (EMT) is thought to be a major contributor to metastasis by promoting tumor cell invasion and dissemination to distant sites. Earlier work showed that EMT can also confer stem-like properties potentially enhancing tumor initiation, therapeutic resistance, and disease recurrence, so researchers often treated “EMT” and “stemness” as one package.

Den Hollander et al. showed that these two programs can actually be uncoupled: the mesenchymal program can switch on without cell division, while the stemness program requires cell division and downregulation of a gene called ESRP1. Importantly, only the stemness signature, not the mesenchymal signature, predicted poor survival. These findings challenge the assumption that EMT and stemness are necessarily linked and raise an important question: how do these distinct programs behave as breast cancer progresses from a primary tumor to distant metastases?

The AURORA US Metastasis project, provides a unique opportunity to examine both programs in matched primary tumors and metastases from the same patients. By applying the two signatures identified by Den Hollander et al. to these samples, this project aims to investigate whether the mesenchymal and stemness programs change during metastatic progression, and to what extent.

**Research Question:** In patients, how do the EMT and stemness scores of a metastasis compare with the same patient's primary tumor? Does the answer depend on the site of metastasis or the number of metastases sampled? Do the two programs change together or independently?

**Approach:**

1.  Score every tumor sample for each gene signature with `singscore` (a rank-based, single-sample method).
2.  Pair each patient's primary tumor with their metastases (one value per patient, so heavily sampled patients do not dominate), and test the change with a paired Wilcoxon test.
3.  Split the comparison by site of metastasis and by number of metastases sampled.
4.  Check how robust the findings are (different gene-detection cutoffs, and random gene sets of the same size).
5.  Test whether the change differs between sites, and whether the two programs are correlated.

## Key terms

| Term | Meaning |
|------------------------------------|------------------------------------|
| Primary tumor / metastasis | The original breast tumor / a tumor grown from spread cells in another organ |
| Gene signature | A list of genes that tend to rise and fall together when a biological process is active |
| Score | One number per sample summarizing how strongly it expresses a signature (here, singscore) |
| Paired data | Two measurements from the same patient (primary and metastasis), compared within each patient |
| Sensitivity analysis | Repeating the analysis with a different setting to see whether the conclusions depend on it |

## Required packages

``` r
install.packages(c("tidyverse", "readxl", "gt", "gtsummary", "lme4", "testthat"))

# singscore and GSEABase come from Bioconductor:
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("singscore", "GSEABase"))
```

## Data

The data are **not** stored in this repository. Put the following files in `data/`:

| File | Source |
|------------------------------------|------------------------------------|
| `GSE209998_AUR_129_UQN...` (.txt or .gz) | GEO accession GSE209998: upper-quartile-normalized RNA-seq, about 58,000 genes by 129 samples |
| `EMT_mesenchymal_geneset.txt`, `EMT_stemnes_geneset.txt` | Gene lists from den Hollander et al. (2026) |
| Supplementary Table 2 (.xlsx) | Supplementary information of Garcia-Recio et al., Nature Cancer 2023. It must be the **only** .xlsx in `data/`. |

**Sample IDs** encode the design, e.g. `AUR-AFEA-TTM4-A-1-1-R-A742-41`: patient `AFEA`, tissue `TTM` (`TTP` = primary, `TTM` = metastasis, `NT` = normal tissue), sample number 4. Normal tissue samples are removed.

**Columns used from the sheet "2.AURORA study" of Supplementary Table 2:**

| Column                  | Used for                                  |
|-------------------------|-------------------------------------------|
| `Short barcode`         | Joining annotations to samples            |
| `RNA Seq FreezeSet 123` | Keeping only the 123 samples with RNA-seq |
| `Anatomic Site Groups`  | Site of metastasis                        |

## Repository structure

| File | Its job | Does it run anything? |
|------------------------|------------------------|------------------------|
| `R/read_data.R` | Reads the expression matrix, gene lists and supplement | No |
| `R/metadata.R` | Builds the sample table (patient, tissue, metastasis count, site) | No |
| `R/scoring.R` | Scores each sample against each signature | No |
| `R/pairing.R` | Builds paired data and runs the statistical tests | No |
| `R/sensitivity.R` | Checks on the main result: gene-detection cutoffs and random gene sets | No |
| `R/tables.R` | Formats and saves result tables | No |
| `R/plotting.R` | Draws every figure | No |
| `scripts/run_analysis.R` | Holds all settings and calls the functions in order | Yes |
| `tests/testthat/test-pipeline.R` | Checks the functions on tiny examples with known answers | Yes (tests only) |

``` text
aurora-project/
├── README.md
├── .gitignore               <- keeps data/ off GitHub
├── Functions/               <- function DEFINITIONS only
│   ├── read_data.R  metadata.R  scoring.R  pairing.R
│   ├── sensitivity.R  tables.R  plotting.R
├── scripts/
│   └── run_analysis.R       <- settings + the full analysis
├── tests/testthat/
│   └── test-pipeline.R
├── data/                    <- NOT uploaded (see "Data" above)
└── results/                 <- written by run_analysis.R
    ├── figures/   tables/   scores.csv
```

**Function list:**

| File | Functions |
|------------------------------------|------------------------------------|
| `read_data.R` | `read_expression()`, `load_gene_sets()`, `read_site_table()` |
| `metadata.R` | `parse_sample_ids()`, `build_metadata()` |
| `scoring.R` | `score_signatures()` |
| `pairing.R` | `make_pairs()`, `test_paired()`, `test_group_difference()`, `test_site_heterogeneity()`, `correlate_programs()`, `shared_ylims()` |
| `sensitivity.R` | `run_sensitivity()`, `run_null_gene_sets()` |
| `tables.R` | `save_results_table()`, `cohort_table()` |
| `plotting.R` | `paired_plot()`, `scatter_plot()`, `change_scatter()`, `sensitivity_plot()`, `null_plot()` |

## Running the analysis

1.  Open the RStudio Project and put the data in `data/`.
2.  Session \> Restart R.
3.  Source `scripts/run_analysis.R`. The random-gene-set step takes a few minutes; set `n_random_sets = 0` to skip it.'

## Output files

`run_analysis.R` writes these to `results/`:

| File | Contents |
|------------------------------------|------------------------------------|
| `scores.csv` | One row per tumor sample: both scores plus all annotation (raw data) |
| `figures/EMT_paired_{all,bin,site}.png`, `figures/Stemness_paired_{all,bin,site}.png` | Paired dot plots (one line per patient), each signature on one shared y-axis |
| `figures/scatter_by_patient.png`, `figures/scatter_by_site.png` | EMT vs. stemness score, one point per sample |
| `figures/change_scatter_all.png`, `figures/change_scatter_by_site.png` | Each patient's change in EMT vs. change in stemness |
| `figures/sensitivity_detect_frac.png` | Main result at each gene-detection cutoff |
| `figures/random_gene_sets.png` | Real signature vs. random gene sets |
| `tables/*.html` | One formatted table per analysis (paired tests, bin comparison, correlations, sensitivity, random gene sets, site heterogeneity, cohort summary) |

## Running the tests

From the project's main folder:

``` r
testthat::test_dir("tests/testthat")
```

Each test runs a function on a tiny example whose answer can be worked out by hand. They check that:

- `parse_sample_ids()` recovers patient, tissue and sample number, and stops on a malformed ID
- `build_metadata()` drops normal samples, counts metastases per patient, attaches sites, and stops if a metastasis has no site
- `load_gene_sets()` renames outdated symbols only when the matrix needs it, and removes blanks and duplicates
- `score_signatures()` returns exactly +0.5 and -0.5 for the highest- and lowest-ranked genes, and a sample's score does not change when other samples are added
- `make_pairs()` gives one row per patient, averages several metastases, and drops patients lacking a primary or a metastasis
- `test_paired()` skips groups below `min_pairs` and detects a consistent increase; `test_group_difference()` needs exactly two groups
- `correlate_programs()` returns 1 when the scores move together exactly

## Methods and modeling decisions

- **Scoring.** `singscore` ranks all genes within a sample, averages the ranks of the signature genes, and rescales between -0.5 (all signature genes lowest) and +0.5 (all highest). Each sample is scored on its own, so a score does not depend on the other samples. Genes detected (above 0) in fewer than 70% of samples are removed first, because mostly-zero genes have tied ranks and add noise.
- **Scores are relative.** Signature genes are mostly active genes, so scores in these tumors are positive (about 0.14 to 0.42). Only differences between samples are meaningful.
- **One value per patient.** A patient's primary samples are averaged (two patients have two), and so are their metastases within each group. This gives every patient equal weight and avoids treating samples from one patient as independent.
- **Paired test.** Wilcoxon signed-rank test of metastasis minus primary, which assumes no particular distribution. Groups with fewer than 6 pairs are shown but not tested. P-values are Benjamini-Hochberg adjusted across the groups in each figure.
- **Number of metastases.** Patients are sorted into two bins, 1 vs. 2 or more. Only 3 patients have 4 or more, so finer bins would be too small to test. The count includes only metastases with RNA-seq data.
- **Shared y-axis.** All figures for one signature use one y-axis range computed from the paired values.
- **"Others" site.** The supplement's "Others" category mixes many organs, so it is left out of the by-site scatterplots and the site comparison test.
- **No randomness** in the main analysis. The random-gene-set check uses a fixed seed for reproducibility.

## Gene symbol handling

Gene symbols are renamed over time by the HGNC (the official naming committee), so files made at different times can use different names for the same gene. Two things happen in this project:

- **Duplicated gene names are removed** from the expression matrix. Two names ("1-Mar", "2-Mar") appear twice, almost certainly because a spreadsheet turned gene symbols like MARCH1 into dates. We cannot tell which row is which gene, so neither is kept. Neither is in a signature.
- **Renamed genes.** The signature files use newer symbols than the matrix (CCN1, CCN2, EPRS1 and MARS1 are called CYR61, CTGF, EPRS and MARS in the matrix). `load_gene_sets()` renames a symbol only if the matrix lacks it and has the replacement, so the map does nothing on data that already uses the newer names.

**How to check your own data.** The pipeline checks automatically: every signature gene that cannot be scored is listed in the console ("EMT: 2 gene(s) not scored: ..."). If genes are listed, find out why:

1.  Is the gene in the matrix under an old name? Look it up on genenames.org (search the symbol, read "previous symbols"), or use the optional `HGNChelper` package, which compares symbols with the current HGNC list:

    ``` r
    # install.packages("HGNChelper")
    not_found <- setdiff(unlist(gene_sets), rownames(expr))      # signature genes missing from the matrix
    check     <- HGNChelper::checkGeneSymbols(rownames(expr))    # slow: checks every matrix symbol
    check[check$Suggested.Symbol %in% not_found, ]               # matrix symbols that are now called one of them
    ```

    (Check `?checkGeneSymbols` for the exact column names in your version.)

2.  If so, add `c(new_symbol = "symbol_in_matrix")` to `gene_rename_map` in the settings. The renames are listed by hand on purpose: each one is visible and reviewable, and nothing is changed silently.

The most robust fix is to match genes by a stable identifier (Ensembl ID) instead of by symbol; this matrix only contains symbols.

## Results

Cohort: 123 tumor samples (44 primary, 79 metastases) from 53 patients; 39 patients have both a primary and at least one metastasis and form the paired analysis. Genes kept after filtering: 31,441.

**EMT scores are lower in metastases** (median change in score, metastasis minus primary; adjusted p-values):

| Comparison     | Patients | Median change | Increased | Adj. p  |
|----------------|----------|---------------|-----------|---------|
| All metastases | 39       | -0.033        | 8         | 7.5e-06 |
| 1 metastasis   | 29       | -0.033        | 6         | 0.0007  |
| 2+ metastases  | 10       | -0.032        | 2         | 0.0098  |
| Brain          | 8        | -0.049        | 0         | 0.023   |
| Liver          | 12       | -0.063        | 2         | 0.023   |
| Lung           | 6        | -0.010        | 3         | 0.56    |
| Lymph node     | 7        | -0.011        | 2         | 0.47    |

**Stemness scores are higher in metastases:**

| Comparison     | Patients | Median change | Increased | Adj. p |
|----------------|----------|---------------|-----------|--------|
| All metastases | 39       | +0.033        | 29        | 0.0012 |
| 1 metastasis   | 29       | +0.045        | 24        | 0.0008 |
| 2+ metastases  | 10       | +0.003        | 5         | 0.92   |
| Brain          | 8        | +0.038        | 8         | 0.039  |
| Liver          | 12       | +0.042        | 10        | 0.13   |
| Lung           | 6        | +0.019        | 5         | 0.55   |
| Lymph node     | 7        | +0.021        | 4         | 1.0    |

(The all-metastases rows are the single primary test for each signature and are not adjusted; other rows are adjusted within their figure. "Others", 21 patients, is in the results tables but not interpreted.)

- The stemness change differs between patients with 1 and with 2+ metastases (p = 0.040, exploratory).
- Across all samples the two scores are weakly negatively correlated (Spearman rho = -0.11, p = 0.23).
- **Sensitivity to the gene-detection cutoff:** at 50%, 70% and 90% the median change stays negative for EMT (-0.029, -0.033, -0.039) and positive for stemness (+0.029, +0.033, +0.040), with the same 8 of 39 and 29 of 39 patients increasing and p-values unchanged in magnitude.

**The change is specific to the signatures:** For each signature, 500 random gene sets of the same size and average expression were scored the same way. The random sets center on zero (EMT mean -0.002, SD 0.005; stemness mean -0.001, SD 0.004), while the real signatures changed by -0.033 and +0.033. None of the 500 random sets reached either change (empirical p \< 0.002, the smallest value 500 sets can give). So the change is unlikely to be cause by chance.

**Does the change differ between sites?** A mixed model with a random intercept per patient, compared with a model without site (likelihood-ratio test; brain, liver, lung and lymph node, 33 patient-site observations):

| Signature | Chi-squared (df 3) | p-value |
|-----------|--------------------|---------|
| EMT       | 10.77              | 0.013   |
| Stemness  | 5.98               | 0.11    |

The size of the EMT decrease differs between sites (largest in brain and liver, smallest in lung and lymph node). The test does not say which sites differ. For stemness there is no clear evidence that the size of the increase differs between sites, but the test has little power with these sample sizes, and all four site changes were positive.

**Do the two programs move together?** Spearman correlation between the EMT and stemness scores:

| View                                   | n   | rho    | p-value |
|----------------------------------------|-----|--------|---------|
| All tumor samples                      | 123 | -0.108 | 0.23    |
| Primary tumors                         | 44  | 0.102  | 0.51    |
| Metastases                             | 79  | -0.087 | 0.44    |
| Patient changes (metastasis - primary) | 39  | -0.018 | 0.91    |

There is no detectable relationship in any view. Patients whose EMT score fell more did not have a larger rise in stemness. With 39 patients, a correlation of about 0.3 in either direction could have gone undetected.

## Interpretation and limitations

- The random-gene-set check shows the changes are specific to the signatures, but it cannot separate a change in tissue composition from a change inside the tumor cells. Its random genes are also independent of each other, whereas signature genes are co-regulated, so the random sets give a narrower null than a set of coherent gene modules would.
- Subgroups are small (6 to 12 patients for a single site), site-level tests are exploratory, and the lung result sits at the 6-pair cutoff.
- The group with 2 or more metastases is mostly autopsy cases, so it is confounded with late-stage disease and tissue handling.
- The study is retrospective and observational, so it shows association, not cause.

## References and credit

- den Hollander P, et al. EMT-induced stem cell and mesenchymal programs can be decoupled via cell division and ESRP1-dependent mechanisms. iScience 29:114284 (2026).
- Garcia-Recio S, et al. Multiomics in primary and metastatic breast tumors from the AURORA US network finds microenvironment and epigenetic drivers of metastasis. Nature Cancer 4:128-147 (2023).
- Foroutan M, et al. Single sample scoring of molecular phenotypes. BMC Bioinformatics 19:404 (2018).

**Acknolwedegments:** Special thanks to Patrick Schupp, Ph.D. for his guidance and support in developing this project idea. Thank you to Professor Alice Paul for her feedback and for creating such a welcoming and supportive learning environment.
