# Recovered GSE213567 scDblFinder producer, with configurable working directory.
release_args <- commandArgs(trailingOnly = TRUE)
if (length(release_args) == 1L && release_args[[1L]] %in% c("--help", "-h")) {
    cat("Usage: Rscript 04_scDblFinder_review.R WORKING_ROOT", " [GSM]", "\n", sep = "")
    quit(save = "no", status = 0L)
}
if (length(release_args) < 1L || length(release_args) > 2L) {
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
fig <- file.path(dst, "diagnostics")

dir.create(dst, recursive=TRUE, showWarnings=FALSE)
dir.create(fig, recursive=TRUE, showWarnings=FALSE)

args <- release_args[-1L]

files <- sort(list.files(
  src,
  pattern="^GSM[0-9]+_numericQC\\.h5ad$",
  full.names=TRUE
))

stopifnot(length(files) == 15)

# 支持先测试一个 GSM，之后批量运行全部
if (length(args) > 0) {
  files <- files[
    basename(files) == paste0(args[1], "_numericQC.h5ad")
  ]
  stopifnot(length(files) == 1)
}

cat("scDblFinder version:",
    as.character(packageVersion("scDblFinder")), "\n")
cat("zellkonverter version:",
    as.character(packageVersion("zellkonverter")), "\n")

for (file in files) {

  gsm <- sub("_numericQC.h5ad", "", basename(file), fixed=TRUE)

  outfile <- file.path(
    dst, paste0(gsm, "_scDblFinder_scores.tsv")
  )

  if (file.exists(outfile)) {
    cat("SKIP existing:", gsm, "\n")
    next
  }

  cat("\n==========", gsm, "==========\n")

  # 使用 R 原生 H5AD reader，避免启动额外 Python 环境
  sce <- zellkonverter::readH5AD(
    file,
    X_name="counts",
    reader="R",
    use_hdf5=FALSE
  )

  # Check imported assay names
  cat("Imported assays:", paste(assayNames(sce), collapse=", "), "\n")

  # Native R reader may ignore X_name="counts"
  if (!("counts" %in% assayNames(sce))) {
    if (identical(assayNames(sce), "X")) {
      assayNames(sce) <- "counts"
    } else {
      stop(
        "Unexpected assay names: ",
        paste(assayNames(sce), collapse=", ")
      )
    }
  }

  cat("Final assays:", paste(assayNames(sce), collapse=", "), "\n")


  stopifnot(
    "counts" %in% assayNames(sce),
    nrow(sce) == 32285,
    !anyNA(colnames(sce)),
    !anyDuplicated(colnames(sce)),
    all(startsWith(colnames(sce), paste0(gsm, "_")))
  )

  cat("Cells:", ncol(sce), "\n")
  cat("Genes:", nrow(sce), "\n")

  set.seed(42)

  sce <- scDblFinder::scDblFinder(
    sce,
    clusters=FALSE,
    dbr=0.008 * (ncol(sce) / 1000),
    BPPARAM=BiocParallel::SerialParam()
  )

  scores <- as.numeric(sce$scDblFinder.score)
  classes <- as.character(sce$scDblFinder.class)

  stopifnot(
    length(scores) == ncol(sce),
    all(is.finite(scores)),
    all(classes %in% c("singlet", "doublet"))
  )

  result <- data.frame(
    cell_uid=colnames(sce),
    sample_uid=gsm,
    scDblFinder_score=scores,
    scDblFinder_class=classes,
    stringsAsFactors=FALSE
  )

  write.table(
    result,
    file=outfile,
    sep="\t",
    quote=FALSE,
    row.names=FALSE
  )

  n_doublet <- sum(classes == "doublet")
  doublet_pct <- 100 * n_doublet / ncol(sce)

  png(
    file.path(fig, paste0(gsm, "_scDblFinder.png")),
    width=1100,
    height=750,
    res=140
  )

  hist(
    scores,
    breaks=50,
    main=paste0(
      gsm, " | Doublets: ",
      n_doublet, " (", round(doublet_pct, 2), "%)"
    ),
    xlab="scDblFinder score"
  )

  dev.off()

  cat(
    "Doublets:", n_doublet,
    "| Percentage:", round(doublet_pct, 2), "%\n"
  )

  rm(sce, result, scores, classes)
  gc()
}

# 汇总所有已完成样本
score_files <- sort(list.files(
  dst,
  pattern="^GSM[0-9]+_scDblFinder_scores\\.tsv$",
  full.names=TRUE
))

summary <- do.call(rbind, lapply(score_files, function(f) {
  x <- read.delim(f, stringsAsFactors=FALSE)

  n <- nrow(x)
  d <- sum(x$scDblFinder_class == "doublet")

  data.frame(
    sample_uid=unique(x$sample_uid),
    n_cells=n,
    n_doublets=d,
    doublet_pct=round(100*d/n, 2),
    median_score=median(x$scDblFinder_score),
    max_score=max(x$scDblFinder_score)
  )
}))

write.table(
  summary,
  file=file.path(
    base, "metadata/scDblFinder_review_summary.tsv"
  ),
  sep="\t",
  quote=FALSE,
  row.names=FALSE
)

cat("\n===== scDblFinder REVIEW SUMMARY =====\n")
print(summary, row.names=FALSE)

cat("\nSamples completed:", nrow(summary), "/15\n")
cat("Cells scored:", sum(summary$n_cells), "\n")
cat("Predicted doublets:", sum(summary$n_doublets), "\n")
cat("No cells removed.\n")

writeLines(
  capture.output(sessionInfo()),
  file.path(dst, "R_sessionInfo.txt")
)
