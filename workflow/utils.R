# Helpers shared by the workflow steps.

# The workbooks contain non-ASCII text (e.g. "38<degree C>"), which R mangles
# when it runs in the C locale (the default for Rscript on some systems).
options(warning.length = 8170L)

use_utf8 <- function() {
    if (l10n_info()[["UTF-8"]]) return(invisible(TRUE))
    for (loc in c("en_US.UTF-8", "C.UTF-8", "UTF-8")) {
        if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc))))
            return(invisible(TRUE))
    }
    stop("A UTF-8 locale is required.")
}

# All CSV files are UTF-8 with missing cells left empty. The literal strings
# "NA" and "null" used in the workbooks are therefore preserved.
write_table <- function(x, path) {
    con <- file(path, "w", encoding = "UTF-8")
    on.exit(close(con))
    write.csv(x, con, row.names = FALSE, na = "")
}

read_table <- function(path) {
    read.csv(path, colClasses = "character", check.names = FALSE,
             na.strings = "", encoding = "UTF-8")
}

# File-name-safe version of a unit, e.g. "pmol/mg tissue" -> "pmol_per_mg_tissue"
unit_slug <- function(unit) {
    x <- gsub("/", "_per_", unit, fixed = TRUE)
    gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", x))
}

# Apply `fun` to every element of `x` in parallel and stop if any call failed.
run_parallel <- function(x, fun) {
    cores <- if (.Platform$OS.type == "windows") 1L else
        as.integer(Sys.getenv("WORKFLOW_CORES",
                              max(1L, parallel::detectCores() %/% 2L)))
    res <- parallel::mclapply(x, function(z)
        tryCatch(fun(z), error = function(e)
            structure(conditionMessage(e), class = "workflow_error")),
        mc.cores = cores, mc.preschedule = FALSE)
    bad <- vapply(res, function(r) is.null(r) ||
                      inherits(r, c("workflow_error", "try-error")), NA)
    if (any(bad))
        stop(sum(bad), " item(s) failed:\n",
             paste0("  ", x[bad], ": ",
                    vapply(res[bad], function(r) paste(format(unclass(r)),
                                                       collapse = " "), ""),
                    collapse = "\n"), call. = FALSE)
    res
}
