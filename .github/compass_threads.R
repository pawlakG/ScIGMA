# Builds the C++ sources of COMPASS at several commits as small packages (Rcpp only) and runs
# sequences of numbers of chains, each in its own R process. Usage: Rscript compass_threads.R <commit>...
source_dir <- normalizePath(".")
work <- tempfile("compass_threads_"); dir.create(work)
helper <- file.path(source_dir, "tests/testthat/helper-synthetic.R")
sequences <- list(c(2, 2), c(2, 3), c(3, 3), c(3, 1), c(3, 2), c(4, 2), c(3, 1, 2))
runner <- file.path(work, "run.R")
writeLines(c(
    'a <- commandArgs(TRUE); library(ScIGMA, lib.loc = a[1]); source(a[2]); i <- synthetic_compass_inputs(); m <- i$variant_matrices',
    'f <- getFromNamespace("run_compass_inference_cpp", "ScIGMA")',
    'for (n in as.integer(strsplit(a[3], ",")[[1]])) { p <- tempfile("run_")',
    '  invisible(capture.output(f(m$REF, m$ALT, m$GT, as.integer(i$locus_regions), i$region_matrix, i$locus_names, i$locus_chromosomes,',
    '    i$region_names, i$region_chromosomes, colnames(m$REF), p, n, 200L, TRUE, "female", 5L)))',
    '  files <- sort(list.files(dirname(p), basename(p), full.names = TRUE))',
    '  t <- tempfile(); writeLines(unlist(lapply(files, readLines)), t, sep = "\\n", useBytes = TRUE)',
    '  cat(sprintf("%d:%d files:%d lines:%s ", n, length(files), length(readLines(t)), substr(tools::md5sum(t), 1, 8))) }',
    'cat("finished\\n")'
), runner)
rscript <- file.path(R.home("bin"), "Rscript")
for (commit in commandArgs(TRUE)) {
    pkg <- file.path(work, commit, "ScIGMA"); lib <- file.path(work, commit, "lib")
    dir.create(file.path(pkg, "src"), recursive = TRUE); dir.create(file.path(pkg, "R")); dir.create(lib)
    files <- system2("git", c("ls-tree", "-r", "--name-only", commit, "src", "R/RcppExports.R"), stdout = TRUE)
    for (f in files) writeLines(system2("git", c("show", paste0(commit, ":", f)), stdout = TRUE), file.path(pkg, f))
    writeLines(c("Package: ScIGMA", "Version: 0.0.1", "Title: Test", "Description: Test.", "License: GPL-3", "Imports: Rcpp", "LinkingTo: Rcpp"), file.path(pkg, "DESCRIPTION"))
    writeLines(c("useDynLib(ScIGMA, .registration = TRUE)", "importFrom(Rcpp, evalCpp)"), file.path(pkg, "NAMESPACE"))
    log <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-multiarch", "--no-test-load", paste0("--library=", shQuote(lib)), shQuote(pkg)), stdout = TRUE, stderr = TRUE)
    if (!dir.exists(file.path(lib, "ScIGMA"))) { writeLines(tail(log, 40)); quit(status = 1) }
    cat("\n== commit", substr(commit, 1, 7), "\n")
    for (s in sequences) for (repeat_id in 1:3) {
        out <- suppressWarnings(system2(rscript, c(shQuote(runner), shQuote(lib), shQuote(helper), paste(s, collapse = ",")), stdout = TRUE, stderr = TRUE))
        status <- attr(out, "status"); if (is.null(status)) status <- 0L
        cat(sprintf("chains %-6s run %d exit %s %s | %s\n", paste(s, collapse = ","), repeat_id, status, if (status == 0) "OK   " else "CRASH", tail(c("(no output)", out), 1)))
    }
}
