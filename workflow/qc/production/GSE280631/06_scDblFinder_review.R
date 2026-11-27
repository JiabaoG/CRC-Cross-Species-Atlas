# Recovered GSE280631 scDblFinder producer, with configurable working directory.
release_args <- commandArgs(trailingOnly = TRUE)
if (length(release_args) == 1L && release_args[[1L]] %in% c("--help", "-h")) {
    cat("Usage: Rscript 06_scDblFinder_review.R WORKING_ROOT", "", "\n", sep = "")
    quit(save = "no", status = 0L)
}
if (length(release_args) < 1L || length(release_args) > 1L) {
    stop("Supply a working root in the original dataset layout; see --help")
}
suppressPackageStartupMessages({
    library(zellkonverter)
    library(SingleCellExperiment)
    library(SummarizedExperiment)
    library(scDblFinder)
    library(BiocParallel)
})

# ============================================================
# GSE280631 Stage 06
# scDblFinder doublet prediction
#
# Input:
#   output/numeric_qc_h5ad/GSM*_numericQC.h5ad
#
# Output:
#   output/scDblFinder_review/GSM*_scDblFinder_scores.tsv
#   metadata/GSE280631_scDblFinder_summary.tsv
#
# No cells removed.
# ============================================================

base <- normalizePath(release_args[[1L]], mustWork = TRUE)

input_dir <- file.path(
    base, "output", "numeric_qc_h5ad"
)

output_dir <- file.path(
    base, "output", "scDblFinder_review"
)

metadata_dir <- file.path(
    base, "metadata"
)

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

expected <- c(
    GSM8602617 = 3847L,
    GSM8602618 = 6643L,
    GSM8602619 = 3006L,
    GSM8602620 = 5260L,
    GSM8602621 = 6337L,
    GSM8602622 = 6293L,
    GSM8602623 = 4964L,
    GSM8602633 = 3081L,
    GSM8602634 = 3772L,
    GSM8602635 = 3662L
)

stopifnot(sum(expected) == 46865L)
stopifnot(length(expected) == 10L)

results <- list()

for (gsm in names(expected)) {

    cat(
        "\n==========", gsm, "==========\n"
    )

    infile <- file.path(
        input_dir,
        paste0(gsm, "_numericQC.h5ad")
    )

    outfile <- file.path(
        output_dir,
        paste0(gsm, "_scDblFinder_scores.tsv")
    )

    stopifnot(file.exists(infile))

    expected_n <- unname(expected[[gsm]])

    # --------------------------------------------------------
    # Estimated expected doublet rate
    # 0.008 per 1,000 retained cells
    # --------------------------------------------------------

    dbr_value <- 0.008 * expected_n / 1000

    # --------------------------------------------------------
    # Reuse completed results if available and valid
    # --------------------------------------------------------

    if (file.exists(outfile)) {

        tab <- read.delim(
            outfile,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )

        required <- c(
            "cell_uid",
            "sample_uid",
            "scDblFinder_score",
            "scDblFinder_class"
        )

        stopifnot(
            all(required %in% colnames(tab)),
            nrow(tab) == expected_n,
            !anyDuplicated(tab$cell_uid),
            all(tab$sample_uid == gsm),
            all(tab$scDblFinder_class %in%
                c("singlet", "doublet"))
        )

        cat("Validated existing scores: SKIP\n")

    } else {

        # ----------------------------------------------------
        # Read H5AD into SingleCellExperiment
        # ----------------------------------------------------

        sce <- zellkonverter::readH5AD(
            infile,
            reader = "R",
            use_hdf5 = FALSE
        )

        stopifnot(
            ncol(sce) == expected_n,
            nrow(sce) == 31053L,
            !anyDuplicated(colnames(sce))
        )

        stopifnot(
            all(startsWith(colnames(sce), paste0(gsm, "_")))
        )

        # ----------------------------------------------------
        # zellkonverter may import AnnData.X as assay "X".
        # scDblFinder requires an assay named "counts".
        # ----------------------------------------------------

        current_assays <- assayNames(sce)

        if (!("counts" %in% current_assays)) {

            stopifnot("X" %in% current_assays)

            current_assays[
                current_assays == "X"
            ] <- "counts"

            assayNames(sce) <- current_assays
        }

        stopifnot(
            "counts" %in% assayNames(sce)
        )

        cat(
            "Cells:", ncol(sce),
            "| Genes:", nrow(sce),
            "| Expected dbr:",
            round(dbr_value, 4),
            "\n"
        )

        # ----------------------------------------------------
        # Run scDblFinder
        # ----------------------------------------------------

        set.seed(42)

        sce <- scDblFinder::scDblFinder(
            sce,
            clusters = FALSE,
            dbr = dbr_value,
            BPPARAM = BiocParallel::SerialParam()
        )

        # ----------------------------------------------------
        # Extract predictions
        # ----------------------------------------------------

        scores <- as.numeric(
            colData(sce)[["scDblFinder.score"]]
        )

        classes <- as.character(
            colData(sce)[["scDblFinder.class"]]
        )

        stopifnot(
            length(scores) == expected_n,
            length(classes) == expected_n,
            all(is.finite(scores)),
            all(classes %in% c("singlet", "doublet"))
        )

        tab <- data.frame(
            cell_uid = colnames(sce),
            sample_uid = rep(gsm, expected_n),
            scDblFinder_score = scores,
            scDblFinder_class = classes,
            stringsAsFactors = FALSE
        )

        # Write transactionally.
        tmpfile <- paste0(outfile, ".tmp")

        write.table(
            tab,
            file = tmpfile,
            sep = "\t",
            quote = FALSE,
            row.names = FALSE
        )

        stopifnot(file.rename(tmpfile, outfile))

        cat("Saved:", outfile, "\n")

        rm(sce)
        invisible(gc())
    }

    # --------------------------------------------------------
    # Summarize sample
    # --------------------------------------------------------

    ndoublet <- sum(
        tab$scDblFinder_class == "doublet"
    )

    results[[gsm]] <- data.frame(
        sample_uid = gsm,
        n_cells = expected_n,
        expected_dbr = round(dbr_value, 4),
        n_doublets = ndoublet,
        doublet_pct = round(
            100 * ndoublet / expected_n, 2
        ),
        median_score = median(tab$scDblFinder_score),
        max_score = max(tab$scDblFinder_score),
        stringsAsFactors = FALSE
    )

    cat(
        "Predicted doublets:", ndoublet,
        "| Percentage:",
        round(100 * ndoublet / expected_n, 2),
        "%\n"
    )

    rm(tab)
    invisible(gc())
}

# ============================================================
# Final report
# ============================================================

summary <- do.call(
    rbind,
    results
)

rownames(summary) <- NULL

stopifnot(
    nrow(summary) == 10L,
    sum(summary$n_cells) == 46865L
)

summary_file <- file.path(
    metadata_dir,
    "GSE280631_scDblFinder_summary.tsv"
)

write.table(
    summary,
    file = summary_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n===== scDblFinder REVIEW SUMMARY =====\n")

print(
    summary,
    row.names = FALSE
)

cat(
    "\nSamples completed:",
    nrow(summary), "/10\n"
)

cat(
    "Cells scored:",
    sum(summary$n_cells), "\n"
)

cat(
    "Predicted doublets:",
    sum(summary$n_doublets), "\n"
)

cat("No cells removed.\n")

cat("scDblFinder REVIEW: PASS\n")
