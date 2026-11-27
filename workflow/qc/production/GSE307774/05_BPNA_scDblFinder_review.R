# Recovered GSE307774 scDblFinder producer, with configurable working directory.
release_args <- commandArgs(trailingOnly = TRUE)
if (length(release_args) == 1L && release_args[[1L]] %in% c("--help", "-h")) {
    cat("Usage: Rscript 05_BPNA_scDblFinder_review.R WORKING_ROOT", "", "\n", sep = "")
    quit(save = "no", status = 0L)
}
if (length(release_args) < 1L || length(release_args) > 1L) {
    stop("Supply a working root in the original dataset layout; see --help")
}
suppressPackageStartupMessages({
  library(zellkonverter)
  library(scDblFinder)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(BiocParallel)
})

base <- normalizePath(release_args[[1L]], mustWork = TRUE)

input_dir <- file.path(
  base, "output/numeric_qc_h5ad"
)

output_dir <- file.path(
  base, "output/scDblFinder_review"
)

meta_dir <- file.path(base, "metadata")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

expected <- c(
  GSM9231183 = 8871,
  GSM9231184 = 10568,
  GSM9231185 = 1019,
  GSM9231186 = 1707,
  GSM9231187 = 775,
  GSM9231188 = 875
)

stopifnot(sum(expected) == 23815)

summary_list <- list()

for (gsm in names(expected)) {

  cat("\n==========", gsm, "==========\n")
  flush.console()

  input_file <- file.path(
    input_dir,
    paste0(gsm, "_numericQC.h5ad")
  )

  stopifnot(file.exists(input_file))

  sce <- zellkonverter::readH5AD(
    input_file,
    reader = "R",
    use_hdf5 = FALSE
  )

  stopifnot(ncol(sce) == expected[[gsm]])
  stopifnot(nrow(sce) == 31053)

  # Ensure scDblFinder uses original count data.
  assay_names <- assayNames(sce)

  if (!("counts" %in% assay_names)) {
    stopifnot("X" %in% assay_names)
    assay_names[assay_names == "X"] <- "counts"
    assayNames(sce) <- assay_names
  }

  stopifnot("cell_uid" %in% colnames(colData(sce)))

  cell_ids <- as.character(sce$cell_uid)

  stopifnot(!anyNA(cell_ids))
  stopifnot(!anyDuplicated(cell_ids))

  stopifnot(
    all(as.character(sce$sample_uid) == gsm)
  )

  # Heuristic doublet rate based on post-QC cells.
  # Actual 10x loading is not verified.
  dbr <- 0.008 * ncol(sce) / 1000

  cat("Cells:", ncol(sce), "\n")
  cat("Heuristic dbr:", round(dbr, 5), "\n")

  set.seed(42)

  sce <- scDblFinder::scDblFinder(
    sce,
    clusters = FALSE,
    dbr = dbr,
    BPPARAM = BiocParallel::SerialParam()
  )

  scores <- as.numeric(sce$scDblFinder.score)
  labels <- as.character(sce$scDblFinder.class)

  stopifnot(length(scores) == expected[[gsm]])
  stopifnot(all(is.finite(scores)))
  stopifnot(all(labels %in% c("singlet", "doublet")))

  result <- data.frame(
    cell_uid = cell_ids,
    sample_uid = gsm,
    scDblFinder_score = scores,
    scDblFinder_class = labels
  )

  outfile <- file.path(
    output_dir,
    paste0(gsm, "_scDblFinder_scores.tsv")
  )

  write.table(
    result,
    file = outfile,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  n_doublets <- sum(labels == "doublet")

  summary_list[[gsm]] <- data.frame(
    sample_uid = gsm,
    n_cells = ncol(sce),
    n_doublets = n_doublets,
    doublet_pct = round(
      100 * n_doublets / ncol(sce), 2
    ),
    heuristic_dbr = dbr
  )

  cat("Predicted doublets:", n_doublets, "\n")
  cat("Saved:", outfile, "\n")

  rm(sce, result)
  gc(verbose = FALSE)
}

summary <- do.call(rbind, summary_list)
rownames(summary) <- NULL

stopifnot(nrow(summary) == 6)
stopifnot(sum(summary$n_cells) == 23815)

summary_file <- file.path(
  meta_dir,
  "GSE307774_BPNA_scDblFinder_summary.tsv"
)

write.table(
  summary,
  summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\n===== BPNA scDblFinder SUMMARY =====\n")
print(summary, row.names = FALSE)

cat("\n===== FINAL CHECK =====\n")
cat("Samples:", nrow(summary), "/6\n")
cat("Cells scored:", sum(summary$n_cells), "\n")
cat("Predicted doublets:", sum(summary$n_doublets), "\n")
cat("No cells removed.\n")
cat("scDblFinder REVIEW: PASS\n")
