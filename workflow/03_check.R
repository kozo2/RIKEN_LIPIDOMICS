#!/usr/bin/env Rscript

# Step 3: compare the mzTab-M files with the original workbooks.
#
# Usage: Rscript workflow/03_check.R [xlsx_dir] [mztab_dir]
#
# The CSV files are deliberately not used. The files are parsed as plain text,
# independently of the code that wrote them. Checked for every workbook:
#   - there are two mzTab-M files with only MTD and SML sections, and each
#     declares the unit found in the workbook
#   - assay names and order, all abundances, and the lipid names, adducts,
#     InChIKeys, m/z and retention times are those of the workbook
#   - all sample annotation, and the assays of each study variable
#   - study variable averages are the means of the referenced assays

source(file.path(Sys.getenv("WORKFLOW_DIR", "workflow"), "utils.R"))
use_utf8()

args <- commandArgs(trailingOnly = TRUE)
xlsx_dir <- if (length(args) >= 1) args[[1]] else "xlsx"
mztab_dir <- if (length(args) >= 2) args[[2]] else "mztab"

read_mztab <- function(path) {
    lines <- readLines(path, encoding = "UTF-8")
    fields <- strsplit(lines, "\t", fixed = TRUE)
    prefix <- vapply(fields, function(x) c(x, "")[1L], "")
    stopifnot(prefix %in% c("MTD", "COM", "", "SMH", "SML"),
              sum(prefix == "SMH") == 1L)
    mtd <- do.call(rbind, fields[prefix == "MTD"])
    sml <- do.call(rbind, fields[prefix == "SML"])
    colnames(sml) <- fields[[which(prefix == "SMH")]]
    list(mtd = setNames(mtd[, 3L], mtd[, 2L]), sml = sml)
}

number <- function(x) {
    x[x %in% c("NA", "null", "#N/A")] <- NA
    as.numeric(x)
}
same <- function(a, b) {
    identical(is.na(a), is.na(b)) &&
        all(abs(a - b) <= 1e-13 * pmax(abs(a), abs(b)), na.rm = TRUE)
}

taxonomy <- read_table(file.path(Sys.getenv("WORKFLOW_DIR", "workflow"),
                                 "species_taxonomy.csv"))
taxa <- setNames(taxonomy$ncbi_name, taxonomy$workbook_name)

check_workbook <- function(path) {
    x <- as.matrix(suppressMessages(readxl::read_excel(
        path, col_names = FALSE, col_types = "text", trim_ws = FALSE,
        .name_repair = "minimal")))
    dimnames(x) <- NULL
    header <- x[10L, ]
    body <- x[-(1:10), ]
    unit <- x[9L, ]
    first <- which(unit == "Unit") + 1L
    gap <- which(header %in% c("Lipid IS", "standard class"))
    blocks <- list(first:(gap - 1L), (gap + 1L):ncol(x))

    dataset <- sub("\\.xlsx$", "", basename(path))
    files <- list.files(mztab_dir, "\\.mzTab$", full.names = TRUE)
    files <- files[startsWith(basename(files), paste0(dataset, "__"))]
    stopifnot(length(files) == 2L)
    tabs <- lapply(files, read_mztab)
    declared <- vapply(tabs, function(tab)
        tab$mtd[["small_molecule-quantification_unit"]], "")

    cells <- 0
    for (b in blocks) {
        u <- setdiff(unit[b], "Blank")
        tab <- tabs[[which(declared == sprintf("[, , %s, ]", u))]]
        mtd <- tab$mtd
        sml <- tab$sml
        assays <- paste0("assay[", seq_along(b), "]")
        n_assays <- sum(grepl("^assay\\[[0-9]+\\]$", names(mtd)))
        abundance <- sml[, paste0("abundance_", assays), drop = FALSE]
        abundance <- matrix(number(abundance), nrow(sml))
        col <- function(name) body[, which(header == name)]
        stopifnot(
            "assays" = n_assays == length(b) &&
                identical(unname(mtd[assays]), header[b]),
            "row count" = nrow(sml) == nrow(body),
            "abundances" = same(as.vector(abundance), number(body[, b])),
            "names" = identical(unname(sml[, "chemical_name"]),
                                sub(".*[|]", "", col("Metabolite name"))),
            "adducts" = identical(sub("]1", "]", sml[, "adduct_ions"],
                                      fixed = TRUE), col("Adduct type")),
            "InChIKeys" = identical(
                sub("^msdial:.*", "null", sub("^inchikey:", "",
                                              sml[, "database_identifier"])),
                ifelse(is.na(col("INCHIKEY")), "null", col("INCHIKEY"))),
            "m/z" = same(number(sml[, "opt_global_average_mz"]),
                         number(col("Average Mz"))),
            "RT" = same(number(sml[, "opt_global_average_rt_min"]),
                        number(col("Average Rt(min)"))))
        ## Sample annotation: every workbook value is in the custom fields, and
        ## species, tissue and cell type together give "Tissue/Species" again.
        clean <- function(v) gsub("\\s*,\\s*", "; ", v)
        keys <- c("public_private", "category", NA, "genotype_background",
                  "perturbation", "diet_culture", "biological_replicate",
                  "technical_replicate")
        for (i in seq_along(b)) {
            s <- mtd[startsWith(names(mtd), paste0("sample[", i, "]-"))]
            expected <- sprintf("[,,%s, %s]", keys, clean(x[1:8, b[i]]))[-3L]
            stopifnot("sample custom fields" = setequal(
                s[grepl("custom", names(s))], expected))
            name <- function(field)
                sub(".*, ([^,]+), \\]$", "\\1", s[grepl(field, names(s))])
            category <- x[2L, b[i]]
            value <- clean(x[3L, b[i]])
            organ <- c(name("-tissue"), name("-cell_type"))
            species <- names(taxa)[match(name("-species"), taxa)]
            stopifnot("species/tissue" =
                if (category %in% c("Blank", "QC")) length(c(organ, species)) == 0
                else if (category %in% c("Plant", "Algae"))
                    sub("\\s*/[^/]*aceae$", "", value) %in% c(
                        species, paste0(species, "/", organ),
                        paste0(organ, "/", species))
                else identical(unname(organ), value) &&
                    startsWith(category, species))
        }
        annotation <- c(category = 2L, tissue_species = 3L,
                        genotype_background = 4L, perturbation = 5L,
                        diet_culture = 6L)
        variables <- grep("^study_variable\\[[0-9]+\\]$", names(mtd), value = TRUE)
        for (v in variables) {
            refs <- strsplit(mtd[[paste0(v, "-assay_refs")]], "|", fixed = TRUE)[[1L]]
            key <- sub("^Variable (\\S+), value .*", "\\1",
                       mtd[[paste0(v, "-description")]])
            level <- x[annotation[[key]], b]
            level[level == "NA"] <- "not applicable"
            stopifnot("assay_refs" = identical(refs, assays[level == mtd[[v]]]))
            stopifnot("study variables" = isTRUE(all.equal(
                number(sml[, paste0("abundance_", v)]),
                rowMeans(abundance[, match(refs, assays), drop = FALSE]),
                tolerance = 1e-12)))
        }
        cells <- cells + length(abundance)
    }
    cells
}

xlsx_files <- list.files(xlsx_dir, "^[^~].*\\.xlsx$", full.names = TRUE)
cells <- run_parallel(xlsx_files, check_workbook)
message("OK: ", length(xlsx_files), " workbooks, ",
        format(sum(unlist(cells)), big.mark = ","),
        " abundance values equal (15 significant digits), sample annotation equal")
