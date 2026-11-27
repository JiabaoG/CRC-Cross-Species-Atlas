# Recovered GSE249625 scDblFinder producer, with configurable working directory.
release_args <- commandArgs(trailingOnly = TRUE)
if (length(release_args) == 1L && release_args[[1L]] %in% c("--help", "-h")) {
    cat("Usage: Rscript 04_scDblFinder_review.R WORKING_ROOT", "", "\n", sep = "")
    quit(save = "no", status = 0L)
}
if (length(release_args) < 1L || length(release_args) > 1L) {
    stop("Supply a working root in the original dataset layout; see --help")
}
suppressPackageStartupMessages({
  library(zellkonverter)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
})

base <- normalizePath(release_args[[1L]], mustWork = TRUE)
src <- file.path(base, "output/numeric_qc_h5ad")
dst <- file.path(base, "output/scDblFinder_review")
meta <- file.path(base, "metadata")

dir.create(dst, recursive=TRUE, showWarnings=FALSE)

expected <- c(
  GSM7951957=11007L,
  GSM7951958=10941L,
  GSM7951959=6577L,
  GSM7951960=8557L
)

files <- sort(list.files(
  src,
  pattern="^GSM[0-9]+_numericQC\\.h5ad$",
  full.names=TRUE
))

stopifnot(length(files) == 4L)

cat("scDblFinder:", as.character(packageVersion("scDblFinder")), "\n")
cat("zellkonverter:", as.character(packageVersion("zellkonverter")), "\n")

for (file in files) {

  gsm <- sub("_numericQC\\.h5ad$", "", basename(file))
  stopifnot(gsm %in% names(expected))

  outfile <- file.path(
    dst, paste0(gsm, "_scDblFinder_scores.tsv")
  )

  if (file.exists(outfile)) {
    cat("\nSKIP completed:", gsm, "\n")
    next
  }

  cat("\n==========", gsm, "==========\n")

  # Read existing numeric-QC H5AD; no QC recalculation.
  sce <- zellkonverter::readH5AD(
    file,
    reader="R",
    use_hdf5=FALSE
  )

  # Native R reader can import AnnData.X as assay "X".
  if (!("counts" %in% assayNames(sce))) {
    if ("X" %in% assayNames(sce)) {
      assayNames(sce)[
        match("X", assayNames(sce))
      ] <- "counts"
    } else {
      stop("Cannot identify counts assay: ",
           paste(assayNames(sce), collapse=", "))
    }
  }

  stopifnot(
    "counts" %in% assayNames(sce),
    nrow(sce) == 32285L,
    ncol(sce) == expected[[gsm]],
    !anyDuplicated(colnames(sce)),
    all(startsWith(colnames(sce), paste0(gsm, "_")))
  )

  n <- ncol(sce)

  # Same empirical rate specification as GSE213567.
  # Estimated from post-numeric-QC cell count, not measured loading.
  expected_dbr <- 0.008 * (n / 1000)

  cat("Cells:", n, "\n")
  cat("Genes:", nrow(sce), "\n")
  cat("Assays:", paste(assayNames(sce), collapse=", "), "\n")
  cat("Expected dbr:", round(expected_dbr, 4), "\n")

  set.seed(42)

  sce <- scDblFinder::scDblFinder(
    sce,
    clusters=FALSE,
    dbr=expected_dbr,
    BPPARAM=BiocParallel::SerialParam()
  )

  scores <- as.numeric(sce$scDblFinder.score)
  calls <- as.character(sce$scDblFinder.class)

  stopifnot(
    length(scores) == n,
    !anyNA(scores),
    all(is.finite(scores)),
    all(calls %in% c("singlet", "doublet"))
  )

  result <- data.frame(
    cell_uid=colnames(sce),
    sample_uid=gsm,
    scDblFinder_score=scores,
    scDblFinder_class=calls,
    stringsAsFactors=FALSE
  )

  tmp <- paste0(outfile, ".tmp")

  write.table(
    result,
    tmp,
    sep="\t",
    quote=FALSE,
    row.names=FALSE
  )

  stopifnot(file.rename(tmp, outfile))

  n_doublet <- sum(calls == "doublet")

  cat(
    "Doublets:", n_doublet,
    "| Percentage:", round(100*n_doublet/n, 2), "%\n"
  )

  rm(sce, result, scores, calls)
  gc()
}

# Build summary from existing per-cell results.
rows <- lapply(names(expected), function(gsm) {

  p <- file.path(
    dst, paste0(gsm, "_scDblFinder_scores.tsv")
  )

  if (!file.exists(p)) return(NULL)

  d <- read.delim(p, check.names=FALSE)

  stopifnot(
    nrow(d) == expected[[gsm]],
    !anyDuplicated(d$cell_uid),
    all(d$sample_uid == gsm)
  )

  n_doublets <- sum(d$scDblFinder_class == "doublet")

  data.frame(
    sample_uid=gsm,
    n_cells=nrow(d),
    expected_dbr=round(0.008*nrow(d)/1000, 4),
    n_doublets=n_doublets,
    doublet_pct=round(100*n_doublets/nrow(d), 2),
    median_score=median(d$scDblFinder_score),
    max_score=max(d$scDblFinder_score)
  )
})

summary <- do.call(rbind, rows)

write.table(
  summary,
  file.path(meta, "GSE249625_scDblFinder_summary.tsv"),
  sep="\t",
  quote=FALSE,
  row.names=FALSE
)

cat("\n===== scDblFinder REVIEW SUMMARY =====\n")
print(summary, row.names=FALSE)

cat("\nSamples completed:", nrow(summary), "/4\n")
cat("Cells scored:", sum(summary$n_cells), "\n")
cat("Predicted doublets:", sum(summary$n_doublets), "\n")
cat("No cells removed.\n")
