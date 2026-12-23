#!/usr/bin/env Rscript

# Step 4: write mzTab-M files as interactive, self-contained HTML reports with
# the jmzTab-M command line tool (development build "dev-latest").
#
# Usage: Rscript workflow/04_export_html.R [mztab_dir] [html_dir] [pattern]
#
# `pattern` is a regular expression for the file names; the default selects the
# files with normalized values ("*_per*.mzTab": pmol per amount of sample, or
# height per internal standard or phosphorus), not those with peak heights.
#
# An index.html that lists the reports is written too, for GitHub Pages.
#
# The tool is downloaded once into the user's R cache folder. Set JMZTABM_CLI
# to the path of a `jmztabm-validator` binary to use that one instead.
# JMZTABM_PLOTLY sets how reports get Plotly.js: inline (default, works
# offline), cdn (smaller files, needs a network connection) or none (no plots).

workflow_dir <- Sys.getenv("WORKFLOW_DIR", "workflow")
source(file.path(workflow_dir, "utils.R"))
use_utf8()

args <- commandArgs(trailingOnly = TRUE)
mztab_dir <- if (length(args) >= 1L) args[1L] else "mztab"
html_dir <- if (length(args) >= 2L) args[2L] else "html"
pattern <- if (length(args) >= 3L) args[3L] else "_per.*\\.mzTab$"
plotly <- match.arg(Sys.getenv("JMZTABM_PLOTLY", "inline"),
                    c("inline", "cdn", "none"))

release <- "https://github.com/lifs-tools/jmzTab-m/releases/download/dev-latest"

get_tool <- function() {
    tool <- Sys.getenv("JMZTABM_CLI")
    if (nzchar(tool)) {
        if (!file.exists(tool)) stop("JMZTABM_CLI does not exist: ", tool)
        return(normalizePath(tool))
    }
    platform <- paste(Sys.info()[["sysname"]], Sys.info()[["machine"]])
    asset <- switch(platform,
        "Darwin arm64" = "jmztabm-validator-aarch64-macos",
        "Linux x86_64" = "jmztabm-validator-amd64-linux",
        "Windows x86-64" = "jmztabm-validator-amd64-windows.exe",
        stop("The release has no binary for ", platform, "; set JMZTABM_CLI."))
    cache <- tools::R_user_dir("RIKEN_LIPIDOMICS", "cache")
    tool <- file.path(cache, asset)
    if (!file.exists(tool)) {
        message("Downloading ", asset, " to ", cache)
        dir.create(cache, recursive = TRUE, showWarnings = FALSE)
        part <- paste0(tool, ".part")
        on.exit(unlink(part))
        options(timeout = max(600, getOption("timeout")))
        if (download.file(file.path(release, asset), part, mode = "wb",
                          quiet = TRUE) != 0L) stop("download failed")
        Sys.chmod(part, "755")
        if (!file.rename(part, tool)) stop("cannot write ", tool)
    }
    tool
}

export_html <- function(path) {
    out <- file.path(html_dir, sub("\\.mzTab$", ".html", basename(path)))
    unlink(out)
    ## The tool exits with status 1 for warnings too, and writes a report even
    ## for invalid files, so its messages decide whether the export worked.
    log <- suppressWarnings(system2(
        tool, c("-c", shQuote(path), "--toHtml", shQuote(out),
                "--htmlPlotly", plotly), stdout = TRUE, stderr = TRUE))
    errors <- grep("^\\[Error-", log, value = TRUE)
    if (length(errors)) stop(paste(errors, collapse = "\n"))
    if (!any(grepl("^Wrote HTML report", log)) || !file.exists(out))
        stop(paste(tail(log, 5L), collapse = "\n"))
    list(path = out,
         build = trimws(grep("^\\s*(version|commit):", log, value = TRUE)),
         messages = sub("^\\[(.*?)\\].*", "\\1",
                        grep("^\\[(Warn|Info)-", log, value = TRUE),
                        perl = TRUE))
}

escape_html <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub('"', "&quot;", gsub(">", "&gt;", x, fixed = TRUE), fixed = TRUE)
}

# One table row of the index: link, unit, and the number of lipids, of assays and
# of study variable groups.
index_row <- function(path) {
    lines <- readLines(path, encoding = "UTF-8")
    unit <- sub("^MTD\ttitle\t.* \\((.*)\\)$", "\\1",
                grep("^MTD\ttitle\t", lines, value = TRUE))
    name <- sub("\\.mzTab$", "", basename(path))
    sprintf(paste0("<tr><td><a href=\"%s\">%s</a></td><td>%s</td>",
                   "<td class=\"n\">%d</td><td class=\"n\">%d</td>",
                   "<td class=\"n\">%d</td></tr>"),
            escape_html(utils::URLencode(paste0(name, ".html"),
                                         reserved = TRUE)),
            escape_html(sub("__.*$", "", name)), escape_html(unit),
            sum(startsWith(lines, "SML\t")),
            sum(grepl("^MTD\tassay\\[[0-9]+\\]\t", lines)),
            sum(grepl("^MTD\tstudy_variable_group\\[[0-9]+\\]\t", lines)))
}

write_index <- function(files) {
    number <- as.integer(sub("^([0-9]+)_.*$", "\\1", basename(files)))
    rows <- unlist(run_parallel(files[order(number, basename(files))],
                                index_row))
    writeLines(enc2utf8(c(
        "<!DOCTYPE html>", "<html lang=\"en\">", "<head>",
        "<meta charset=\"utf-8\">",
        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">",
        "<title>RIKEN LIPIDOMICS mzTab-M reports</title>", "<style>",
        ":root { color-scheme: light dark; }",
        "body { font: 16px/1.5 system-ui, sans-serif; max-width: 60rem;",
        "       margin: 2rem auto; padding: 0 1rem; }",
        "input { font: inherit; width: 100%; box-sizing: border-box;",
        "        padding: .5rem; margin: .5rem 0 1rem; }",
        ".wrap { overflow-x: auto; }",
        "table { border-collapse: collapse; width: 100%; }",
        "th, td { text-align: left; padding: .35rem .75rem .35rem 0;",
        "         border-bottom: 1px solid #8886; }",
        ".n { text-align: right; font-variant-numeric: tabular-nums; }",
        "</style>", "</head>", "<body>",
        "<h1>RIKEN LIPIDOMICS mzTab-M reports</h1>",
        paste0("<p>", length(files), " interactive reports of the normalized ",
               "lipid abundances. Each is 2 to 8 MB and may take a moment to ",
               "open.</p>"),
        "<label for=\"q\">Filter by dataset or unit</label>",
        "<input id=\"q\" type=\"search\" placeholder=\"e.g. liver\">",
        "<div class=\"wrap\"><table>",
        paste0("<thead><tr><th>Dataset</th><th>Unit</th><th class=\"n\">",
               "Lipid entries</th><th class=\"n\">Assays</th>",
               "<th class=\"n\">Study variable groups</th></tr></thead>"),
        "<tbody>", rows, "</tbody>", "</table></div>",
        paste0("<p>Data: <a href=\"https://metabography.riken.jp/menta.cgi/",
               "lipidomics/download_data_set\">RIKEN LIPIDOMICS</a>, ",
               "<a href=\"https://creativecommons.org/licenses/by-nc/4.0/\">",
               "CC BY-NC 4.0</a>, converted to mzTab-M. Files and workflow: ",
               "<a href=\"https://github.com/kozo2/RIKEN_LIPIDOMICS\">",
               "kozo2/RIKEN_LIPIDOMICS</a>. Reports made with ",
               "<a href=\"https://github.com/lifs-tools/jmzTab-m\">jmzTab-M",
               "</a>.</p>"),
        "<script>",
        "const q = document.getElementById('q');",
        "const rows = [...document.querySelectorAll('tbody tr')];",
        "const filter = () => {",
        "  const words = q.value.toLowerCase().split(/\\s+/);",
        "  for (const r of rows) {",
        "    const text = r.textContent.toLowerCase();",
        "    r.hidden = !words.every(w => text.includes(w));",
        "  }",
        "};",
        "q.addEventListener('input', filter);",
        "filter();",
        "</script>", "</body>", "</html>")),
        file.path(html_dir, "index.html"), useBytes = TRUE)
}

files <- list.files(mztab_dir, pattern, full.names = TRUE)
if (!length(files)) stop("No files matching '", pattern, "' in ", mztab_dir)
dir.create(html_dir, recursive = TRUE, showWarnings = FALSE)
tool <- get_tool()
res <- run_parallel(files, export_html)
write_index(files)

message("jmzTab-M ", paste(res[[1L]]$build, collapse = ", "))
message("Wrote ", length(res), " HTML reports to ", html_dir, "/ (",
        round(sum(file.size(vapply(res, `[[`, "", "path"))) / 1e6), " MB)")
counts <- table(unlist(lapply(res, `[[`, "messages")))
message("Validator: 0 errors; ",
        paste0(names(counts), " x", counts, collapse = ", "))
