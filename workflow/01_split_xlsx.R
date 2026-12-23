#!/usr/bin/env Rscript

# Step 1: split every workbook in xlsx/ into separate CSV tables.
#
# Usage: Rscript workflow/01_split_xlsx.R [xlsx_dir] [csv_dir]
#
# Workbook layout (identical for all files):
#
#              | feature annotation ... | label | unit block 1 | IS | unit block 2
#   rows 1-9   |        (empty)         |  key  | sample annot.|    | sample annot.
#   row 10     |            column names        | sample names | *  | sample names
#   rows 11+   |        feature annotation      |  abundances  |    |  abundances
#
#   * "Lipid IS" or "standard class": lipid class of the internal standard
#     used to normalize the feature. It describes features, not samples.
#
# Output, in <csv_dir>/<workbook name>/:
#
#   sample_metadata.csv   one row per abundance column (of either block)
#   feature_metadata.csv  one row per feature (observation)
#   quant_<unit>.csv      abundances only, one file per unit
#
# Keys: `feature_id` links feature_metadata and quant tables (the workbooks'
# "Alignment ID" is not unique within a file). `quant_table` + `sample_name`
# link sample_metadata to the columns of the quant tables.

source(file.path(Sys.getenv("WORKFLOW_DIR", "workflow"), "utils.R"))
use_utf8()

args <- commandArgs(trailingOnly = TRUE)
xlsx_dir <- if (length(args) >= 1) args[[1]] else "xlsx"
csv_dir <- if (length(args) >= 2) args[[2]] else "csv"

N_ANNOTATION_ROWS <- 9L
SAMPLE_KEYS <- c(
    "Public/Private" = "public_private",
    "Category" = "category",
    "Tissue/Species" = "tissue_species",
    "Genotype/Background" = "genotype_background",
    "Perturbation" = "perturbation",
    "Diet/Culture" = "diet_culture",
    "Biological replicate" = "biological_replicate",
    "Technical replicate" = "technical_replicate",
    "Unit" = "unit")

# readxl returns numbers read as text with 17 digits ("1.5640000000000001").
# Rewrite numeric cells with the 15 significant digits that Excel uses.
clean_numbers <- function(x) {
    i <- grep("^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?$", x)
    x[i] <- sprintf("%.15g", as.numeric(x[i]))
    x
}

excel_column <- function(i) {
    vapply(i, function(n) {
        s <- ""
        while (n > 0) {
            s <- paste0(LETTERS[(n - 1) %% 26 + 1], s)
            n <- (n - 1) %/% 26
        }
        s
    }, "")
}

split_workbook <- function(path) {
    cells <- as.matrix(suppressMessages(readxl::read_excel(
        path, sheet = 1L, col_names = FALSE, col_types = "text",
        trim_ws = FALSE, .name_repair = "minimal")))
    dimnames(cells) <- NULL
    annotation <- cells[seq_len(N_ANNOTATION_ROWS), , drop = FALSE]
    header <- cells[N_ANNOTATION_ROWS + 1L, ]
    body <- cells[-seq_len(N_ANNOTATION_ROWS + 1L), , drop = FALSE]

    ## Locate the blocks and check the expected layout.
    label_col <- which(colSums(!is.na(annotation)) > 0)[1L]
    stopifnot(identical(annotation[, label_col], names(SAMPLE_KEYS)))
    is_sample <- colSums(is.na(annotation)) == 0
    is_sample[seq_len(label_col)] <- FALSE
    gap <- setdiff(seq(label_col + 1L, ncol(cells)), which(is_sample))
    stopifnot(length(gap) == 1L, all(is.na(annotation[, gap])),
              header[gap] %in% c("Lipid IS", "standard class"))
    blocks <- list(seq(label_col + 1L, gap - 1L), seq(gap + 1L, ncol(cells)))
    stopifnot(length(blocks[[1L]]) == length(blocks[[2L]]), !anyNA(header))

    ## The unit of a block. Some blank samples have the unit "Blank".
    units <- vapply(blocks, function(b) {
        unit <- setdiff(unique(annotation[N_ANNOTATION_ROWS, b]), "Blank")
        stopifnot(length(unit) == 1L)
        unit
    }, "")
    stopifnot(!anyDuplicated(units))
    quant_table <- paste0("quant_", unit_slug(units))

    out <- file.path(csv_dir, sub("\\.xlsx$", "", basename(path)))
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    unlink(list.files(out, "^quant_.*\\.csv$", full.names = TRUE))

    ## 1. Sample metadata
    samples <- do.call(rbind, lapply(seq_along(blocks), function(i) {
        b <- blocks[[i]]
        ann <- t(annotation[, b, drop = FALSE])
        ann[] <- clean_numbers(ann)
        colnames(ann) <- SAMPLE_KEYS
        data.frame(quant_table = quant_table[i], quant_unit = units[i],
                   position = seq_along(b), xlsx_column = excel_column(b),
                   sample_name = header[b], ann)
    }))
    write_table(samples, file.path(out, "sample_metadata.csv"))

    ## 2. Quantitative data, one table per unit
    feature_id <- seq_len(nrow(body))
    for (i in seq_along(blocks)) {
        b <- blocks[[i]]
        stopifnot(!anyDuplicated(header[b]))
        values <- body[, b, drop = FALSE]
        values[values %in% c("NA", "#N/A")] <- NA
        numbers <- values
        suppressWarnings(storage.mode(numbers) <- "double")
        stopifnot(identical(is.na(numbers), is.na(values)))
        colnames(numbers) <- header[b]
        write_table(data.frame(feature_id, numbers, check.names = FALSE),
                    file.path(out, paste0(quant_table[i], ".csv")))
    }

    ## 3. Feature metadata
    f <- c(seq_len(label_col), gap)
    stopifnot(!anyDuplicated(header[f]))
    features <- body[, f, drop = FALSE]
    features[] <- clean_numbers(features)
    colnames(features) <- header[f]
    write_table(data.frame(feature_id, features, check.names = FALSE),
                file.path(out, "feature_metadata.csv"))
    out
}

xlsx_files <- list.files(xlsx_dir, "^[^~].*\\.xlsx$", full.names = TRUE)
if (!length(xlsx_files)) stop("No .xlsx files in ", xlsx_dir)
invisible(run_parallel(xlsx_files, split_workbook))
message("Split ", length(xlsx_files), " workbooks into ", csv_dir, "/")
