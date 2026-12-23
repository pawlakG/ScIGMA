# Runs the tests of the installed package in child processes that write their position on disk, so that
# the place and the exit code of a crash are known. Usage: Rscript windows_tests.R (from the source tree)
tests <- normalizePath("tests/testthat"); rscript <- file.path(R.home("bin"), "Rscript")
runner <- tempfile(fileext = ".R")
writeLines(c(
    'a <- commandArgs(TRUE); library(testthat); library(ScIGMA)',
    'multi <- MultiReporter$new(reporters = list(LocationReporter$new(file = a[2]), ListReporter$new()))',
    'r <- as.data.frame(test_dir(a[1], package = "ScIGMA", load_package = "installed", filter = if (nzchar(a[3])) a[3], reporter = multi, stop_on_failure = FALSE))',
    'saveRDS(multi$reporters[[2]]$get_results(), paste0(a[2], ".rds"))',
    'cat(sprintf("\\nRESULT pass %d fail %d error %d skip %d warn %d\\n", sum(r$passed), sum(r$failed), sum(r$error), sum(r$skipped), sum(r$warning)))'
), runner)
run <- function(label, filter, times = 1) for (k in seq_len(times)) {
    progress <- tempfile(); log <- tempfile()
    status <- system2(rscript, c("--no-init-file", shQuote(runner), shQuote(tests), shQuote(progress), shQuote(filter)), stdout = log, stderr = log)
    cat(sprintf("\n=== %s, run %d: exit %s (0x%s)\n", label, k, status, format(as.hexmode(as.integer(status)))))
    writeLines(grep("^RESULT", readLines(log, warn = FALSE), value = TRUE))
    if (status != 0) {
        cat("--- last positions\n"); if (file.exists(progress)) writeLines(tail(readLines(progress, warn = FALSE), 12))
        cat("--- last output\n"); writeLines(tail(readLines(log, warn = FALSE), 12))
    }
    if (filter == "" && file.exists(paste0(progress, ".rds"))) {
        results <- unlist(lapply(readRDS(paste0(progress, ".rds")), `[[`, "results"), recursive = FALSE)
        w <- Filter(function(e) inherits(e, "expectation_warning"), results)
        cat("--- warnings\n"); print(utils::head(sort(table(substr(vapply(w, function(e) strsplit(conditionMessage(e), "\n")[[1]][1], ""), 1, 160)), decreasing = TRUE), 12))
    }
}
run("seeds alone", "^seeds$", 3)
run("compass_validation then seeds", "^(compass_validation|seeds)$", 3)
run("mae_export then seeds", "^(mae_export|seeds)$", 2)
run("ridge_plot to umap_point_size", "^(ridge_plot|run_step|seeds|select_dna_clones|ui_labels|umap_point_size)$", 2)
run("all the tests", "")
