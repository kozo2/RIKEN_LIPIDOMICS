#!/usr/bin/env Rscript

# Step 2: create mzTab-M files (MTD and SML sections) from the CSV tables.
#
# Usage: Rscript workflow/02_build_mztabm.R [csv_dir] [mztab_dir] [pattern]
#
# Only the CSV files from step 1 and workflow/species_taxonomy.csv are read.
# One file is written per quantitative table, because an mzTab-M file can
# declare only one small_molecule-quantification_unit. No SMF or SME sections
# are created. RmzTabM validates every file with the jmzTab-M validator;
# set WORKFLOW_VALIDATE=false to skip that.

workflow_dir <- Sys.getenv("WORKFLOW_DIR", "workflow")
source(file.path(workflow_dir, "utils.R"))
use_utf8()
suppressPackageStartupMessages(library(RmzTabM))

args <- commandArgs(trailingOnly = TRUE)
csv_dir <- if (length(args) >= 1) args[[1]] else "csv"
mztab_dir <- if (length(args) >= 2) args[[2]] else "mztab"
pattern <- if (length(args) >= 3) args[[3]] else "."
validate <- !identical(tolower(Sys.getenv("WORKFLOW_VALIDATE")), "false")

SOURCE_URI <- "https://metabography.riken.jp/menta.cgi/lipidomics/download_data_set"
taxonomy <- read_table(file.path(workflow_dir, "species_taxonomy.csv"))

# Feature metadata columns that are stored in standard SML columns, or that are
# left out of the mzTab-M file (they remain available in feature_metadata.csv).
STANDARD_COLUMNS <- c("feature_id", "Metabolite name", "Adduct type", "Formula",
                      "INCHIKEY", "SMILES", "Annotation tag (VS1.0)",
                      "Total score")
OMITTED_COLUMNS <- c("MS1 isotopic spectrum", "MS/MS spectrum",
                     "Isotope tracking parent ID",
                     "Isotope tracking weight number")

## ---------------------------------------------------------------- helpers ----

# A parameter without CV term. "," separates the elements of a parameter.
user_param <- function(name, value = "") {
    clean <- function(x) gsub("\\s*,\\s*", "; ", x)
    sprintf("[, , %s, %s]", clean(name), clean(value))
}

# "NA" (not applicable) and "null" are used for missing values in the workbooks.
to_missing <- function(x) {
    x[x %in% c("NA", "null", "")] <- NA
    x
}

# mzTab-M requires the number of charges: "[M+H]+" -> "[M+H]1+"
format_adduct <- function(x) sub("\\]([+-])$", "]1\\1", x)

# "Average Rt(min)" -> "average_rt_min"
opt_name <- function(x) {
    x <- gsub("m/z", "mz", x, fixed = TRUE)
    x <- gsub("MS/MS", "msms", x, fixed = TRUE)
    x <- gsub("S/N", "sn", x, fixed = TRUE)
    x <- gsub("%", "percent", x, fixed = TRUE)
    x[x == "standard class"] <- "Lipid IS"
    gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))
}

# Split "Category" and "Tissue/Species" into species, tissue and cell type.
# Plants and algae use "<species>", "<species>/<tissue>" or
# "<tissue>/<species>/<family>".
parse_organism <- function(category, value) {
    res <- list(species = NULL, tissue = NULL, cell_type = NULL)
    if (category %in% c("Blank", "QC")) return(res)
    if (category %in% c("Plant", "Algae")) {
        parts <- trimws(strsplit(value, "/", fixed = TRUE)[[1L]])
        species <- if (length(parts) == 3L) parts[2L] else parts[1L]
        tissue <- switch(length(parts), NULL, parts[2L], parts[1L])
    } else {
        species <- sub(" cultured cell", "", category, fixed = TRUE)
        tissue <- value
    }
    i <- match(species, taxonomy$workbook_name)
    if (is.na(i)) stop("Species not in species_taxonomy.csv: ", species)
    res$species <- sprintf("[NCBITaxon, %s, %s, ]", taxonomy$taxon_id[i],
                           taxonomy$ncbi_name[i])
    if (length(tissue)) {
        is_cell <- grepl("cultured cell", category) || tissue == "PEC-Macrophage"
        res[[if (is_cell) "cell_type" else "tissue"]] <- user_param(tissue)
    }
    res
}

# Sort indices numerically (1, 2, ..., 10) within each kind of MTD entry.
sort_indices <- function(mtd) {
    kind <- sub("\\[.*", "", mtd[, 1L])
    index <- suppressWarnings(
        as.integer(sub("^[^[]*\\[([0-9]+)\\].*", "\\1", mtd[, 1L])))
    index[is.na(index)] <- 0L
    mtd[order(match(kind, unique(kind)), index), , drop = FALSE]
}

## -------------------------------------------------------------------- MTD ----

build_mtd <- function(dataset, samples, polarities) {
    unit <- user_param(samples$quant_unit[1L])
    n <- nrow(samples)
    mtd <- mtdSkeleton(
        id = gsub("[^A-Za-z0-9._-]+", "_", paste0(
            dataset, "_", sub("^quant_", "", samples$quant_table[1L]))),
        ## The annotation columns of the workbooks are those of MS-DIAL.
        software = "[MS, MS:1003082, MS-DIAL, ]",
        cv_label = c("MS", "PRIDE", "STATO", "NCBITaxon"),
        cv_full_name = c(
            "PSI-MS controlled vocabulary",
            "PRIDE PRoteomics IDEntifications (PRIDE) database controlled vocabulary",
            "General purpose STATistics Ontology",
            "NCBI organismal classification"),
        cv_version = c("4.2.24", "2026-11-27", "2026-04-20", "2026-11-09"),
        cv_uri = paste0("https://www.ebi.ac.uk/ols4/ontologies/",
                        c("ms", "pride", "stato", "ncbitaxon")),
        ## Lipids without InChIKey (mostly labelled standards) are identified
        ## by their MS-DIAL name, see build_sml().
        database = c("[, , InChIKey, ]", "[MS, MS:1003082, MS-DIAL, ]"),
        database_prefix = c("inchikey", "msdial"),
        database_version = c("Unknown", "Unknown"),
        database_uri = c("https://identifiers.org/inchikey", SOURCE_URI),
        small_molecule_quantification_unit = unit,
        ## "Annotation tag (VS1.0)" is reported in the SML reliability column
        small_molecule_identification_reliability =
            "[MS, MS:1003032, compound identification confidence code in MS-DIAL, ]",
        mztab_profile = "M+S")
    ## There is no SMF section that this field could apply to.
    mtd <- mtd[mtd[, 1L] != "small_molecule_feature-quantification_unit", ]
    mtd <- rbind(
        mtd,
        c("software[2]", user_param("RmzTabM", packageVersion("RmzTabM"))),
        c("title", paste0(dataset, " (", samples$quant_unit[1L], ")")),
        c("description", paste0(
            "RIKEN LIPIDOMICS workbook ", dataset, ".xlsx, quantitative values ",
            "in the unit '", samples$quant_unit[1L], "'.")),
        c("uri[1]", SOURCE_URI),
        c("id_confidence_measure[1]", user_param("MS-DIAL total score")))

    organism <- Map(parse_organism, samples$category, samples$tissue_species)
    get <- function(name) unname(lapply(organism, `[[`, name))
    details <- samples[c("public_private", "category", "genotype_background",
                         "perturbation", "diet_culture",
                         "biological_replicate", "technical_replicate")]
    details[] <- lapply(details, function(x) gsub("\\s*,\\s*", "; ", x))
    mtd_sample <- do.call(mtdSample, c(
        list(sample = samples$sample_name, species = get("species"),
             tissue = get("tissue"), cell_type = get("cell_type")),
        as.list(details)))

    ## Each abundance column merges features measured in positive and in
    ## negative mode. The jmzTab-M parser accepts only one ms_run per assay, so
    ## this is reported as one ms_run with two polarities. mtdMsRun() supports
    ## one polarity; further ones are added as scan_polarity[2].
    runs <- lapply(seq_along(polarities), function(i) {
        x <- mtdMsRun(location = rep("null", n), scan_polarity = polarities[i])
        x[, 1L] <- sub("scan_polarity[1]", sprintf("scan_polarity[%d]", i),
                       x[, 1L], fixed = TRUE)
        if (i == 1L) x else x[grepl("scan_polarity", x[, 1L]), , drop = FALSE]
    })
    mtd_run <- do.call(rbind, runs)
    ## The workbooks give the run name (without path or extension) as column
    ## name. It is set here because mtdMsRun() of RmzTabM 1.1.4 adds a second
    ## "file://" to locations that already are file URIs.
    is_location <- grepl("-location$", mtd_run[, 1L])
    mtd_run[is_location, 2L] <- paste0("file:///", vapply(
        samples$sample_name, utils::URLencode, "", reserved = TRUE))
    mtd_assay <- mtdAssay(assay = samples$sample_name,
                          sample_ref = paste0("sample[", seq_len(n), "]"),
                          ms_run_ref = paste0("ms_run[", seq_len(n), "]"))

    ## Study variables: the category, and each factor that differs between the
    ## biological samples (blanks and QCs excluded).
    factors <- c("tissue_species", "genotype_background", "perturbation",
                 "diet_culture")
    biological <- !samples$category %in% c("Blank", "QC")
    varies <- vapply(samples[biological, factors],
                     function(x) length(unique(x)) > 1L, NA)
    groups <- c("category", factors[varies])
    design <- samples[groups]
    design[] <- lapply(design, function(x)
        ifelse(is.na(to_missing(x)), "not applicable", x))
    mtd_variable <- mtdStudyVariables(design, groups = groups)

    sort_indices(mtdSort(
        rbind(mtd, mtd_sample, mtd_run, mtd_assay, mtd_variable)))
}

## -------------------------------------------------------------------- SML ----

build_sml <- function(features, quant, mtd) {
    ## Newer MS-DIAL versions report "<sum composition>|<molecular species>",
    ## two names for one molecule, whereas "|" separates molecules in mzTab-M.
    name <- features[["Metabolite name"]]
    has_both <- grepl("|", name, fixed = TRUE)
    sum_composition <- ifelse(has_both, sub("\\|.*", "", name), NA)
    name <- sub("^.*\\|", "", name)
    inchikey <- to_missing(features[["INCHIKEY"]])
    score <- to_missing(features[["Total score"]])

    opt <- features[setdiff(names(features),
                            c(STANDARD_COLUMNS, OMITTED_COLUMNS))]
    names(opt) <- opt_name(names(opt))
    stopifnot(!anyDuplicated(names(opt)))
    opt[] <- lapply(opt, to_missing)
    if (any(has_both))
        opt$sum_composition <- sum_composition

    sml <- do.call(smlCreate, c(
        list(x = quant,
             ## mzTab-M requires an identifier for each chemical name.
             database_identifier = ifelse(is.na(inchikey),
                                          paste0("msdial:", name),
                                          paste0("inchikey:", inchikey)),
             chemical_formula = to_missing(features[["Formula"]]),
             smiles = to_missing(features[["SMILES"]]),
             chemical_name = name,
             adduct_ions = format_adduct(features[["Adduct type"]]),
             reliability = features[["Annotation tag (VS1.0)"]],
             best_id_confidence_measure =
                 ifelse(is.na(score), NA, user_param("MS-DIAL total score")),
             best_id_confidence_value = score),
        as.list(opt)))
    smlAddStudyVariableColumns(sml, mtd)
}

## ------------------------------------------------------------------- main ----

build_file <- function(quant_path) {
    dir <- dirname(quant_path)
    dataset <- basename(dir)
    table_name <- sub("\\.csv$", "", basename(quant_path))

    all_samples <- read_table(file.path(dir, "sample_metadata.csv"))
    samples <- all_samples[all_samples$quant_table == table_name, ]
    features <- read_table(file.path(dir, "feature_metadata.csv"))
    quant <- read_table(quant_path)
    stopifnot(identical(quant$feature_id, features$feature_id),
              identical(names(quant)[-1L], samples$sample_name))
    quant <- as.data.frame(lapply(quant[-1L], as.numeric), check.names = FALSE)

    charge <- sub(".*([+-])$", "\\1", features[["Adduct type"]])
    stopifnot(charge %in% c("+", "-"))
    polarities <- c("positive", "negative")[c("+", "-") %in% charge]

    mtd <- build_mtd(dataset, samples, polarities)
    sml <- build_sml(features, quant, mtd)

    comments <- c(
        paste0("Created with RmzTabM from csv/", dataset, "/", table_name,
               ".csv, sample_metadata.csv and feature_metadata.csv."),
        "Source: RIKEN LIPIDOMICS, CC BY-NC 4.0.",
        paste("Each assay combines features detected in",
              paste(polarities, collapse = " and "), "mode. The workbook gives",
              "one run name per assay, which is reported as ms_run location."))
    other <- all_samples[all_samples$quant_table != table_name, ]
    differs <- samples$sample_name != other$sample_name
    if (any(differs))
        comments <- c(comments, paste0(
            "Sample names are as in the workbook, where ", sum(differs), " of ",
            nrow(samples), " differ from those of the same assays in ",
            other$quant_table[1L], ".csv (see sample_metadata.csv)."))

    out <- file.path(mztab_dir, paste0(
        dataset, "__", sub("^quant_", "", table_name), ".mzTab"))
    ## Written and validated under a temporary name: RmzTabM 0.99.4 cannot
    ## validate files with spaces or parentheses in their path.
    tmp <- tempfile("mztab_", fileext = ".mzTab")
    on.exit(unlink(tmp))
    result <- suppressMessages(withCallingHandlers(
        writeMzTabM(list(MTD = mtd, SML = sml), path = tmp,
                    comments = comments, validate = validate),
        warning = function(w) if (grepl("^mzTab validation", conditionMessage(w)))
            invokeRestart("muffleWarning")))
    ## RmzTabM (up to at least 1.1.4) also reports success if the validator
    ## crashed while parsing the file; the message count is then missing.
    if (validate && is.na(result$total_messages))
        stop("the mzTab-M validator crashed")
    if (!file.copy(tmp, out, overwrite = TRUE)) stop("cannot write ", out)
    messages <- if (validate) result$messages
    if (!is.null(messages) && nrow(messages)) messages$file <- basename(out)
    list(path = out, messages = messages)
}

quant_files <- list.files(csv_dir, "^quant_.*\\.csv$", recursive = TRUE,
                          full.names = TRUE)
quant_files <- quant_files[grepl(pattern, quant_files)]
if (!length(quant_files)) stop("No quant_*.csv files in ", csv_dir)
dir.create(mztab_dir, recursive = TRUE, showWarnings = FALSE)
res <- run_parallel(quant_files, build_file)
message("Wrote ", length(res), " mzTab-M files to ", mztab_dir, "/")

if (validate) {
    messages <- do.call(rbind, lapply(res, `[[`, "messages"))
    message("Validator: 0 errors, ", NROW(messages), " other message(s)")
    if (NROW(messages)) {
        summary <- aggregate(file ~ level + code, messages,
                             function(f) length(unique(f)))
        names(summary)[3L] <- "n_files"
        summary$example <- messages$text[match(summary$code, messages$code)]
        print(summary, right = FALSE)
    }
}
