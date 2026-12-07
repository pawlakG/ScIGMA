#!/usr/bin/env Rscript
# Benchmark of the filter step, version reviewed (0.99.3) against the current one (README.md).
# Installs each version from its git commit into the output folder, runs every measurement in its own
# R process under /usr/bin/time (peak resident memory), one after the other, and collects the rows.
# A finished measurement is not run again, so the same command resumes an interrupted folder.
# Run from reproducibility/:
#   Rscript validation/performance/R/run_filter_benchmark.R                  # new dated folder
#   Rscript validation/performance/R/run_filter_benchmark.R --out=<folder>   # resume
#   Rscript validation/performance/R/run_filter_benchmark.R --datasets=zenodo --replicates=1   # pilot
#   Rscript validation/performance/R/run_filter_benchmark.R --file_patient=<h5>   # another copy of a dataset
# Both versions open the h5 file in read-write mode (rhdf5::H5Fopen default): a read-only file cannot be
# loaded, so a dataset may be given as a writable copy (its MD5 is recorded in provenance.txt).
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default = NULL) {
    hit <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(hit) == 0L) default else sub(paste0("^--", name, "="), "", hit[[1L]])
}
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/performance/R"
})
config_file <- normalizePath(arg_value("config", file.path(script_dir, "..", "filter_benchmark.yml")))
cfg <- yaml::read_yaml(config_file)$default
repo <- normalizePath("..")
deps_library <- normalizePath(Sys.getenv(
    "SCIGMA_DEPS_LIB",
    file.path("renv", "library", "macos", paste0("R-", R.version$major, ".", sub("\\..*", "", R.version$minor)), R.version$platform)
))
rscript <- file.path(R.home("bin"), "Rscript")
task_script <- normalizePath(file.path(script_dir, "filter_benchmark_task.R"))

out <- arg_value("out")
if (is.null(out)) out <- file.path("results", "performance", "filter", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(file.path(out, "runs"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "logs"), showWarnings = FALSE)
out <- normalizePath(out)
if (!file.exists(file.path(out, "filter_benchmark.yml"))) invisible(file.copy(config_file, file.path(out, "filter_benchmark.yml")))
message("Output folder: ", out)

# ---- Machine and provenance
os <- Sys.info()[["sysname"]]
machine <- if (os == "Darwin") {
    c(cpu = system2("sysctl", c("-n", "machdep.cpu.brand_string"), stdout = TRUE),
      ram_gb = as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE)) / 1024^3)
} else {
    c(cpu = sub(".*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L]),
      ram_gb = as.numeric(sub("\\D*(\\d+).*", "\\1", grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE))) / 1024^2)
}
# Appended at each invocation (a resumed folder keeps the history)
write(c(
    "---- invocation",
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("repository HEAD:", system2("git", c("-C", repo, "rev-parse", "HEAD"), stdout = TRUE)),
    paste("os:", os, Sys.info()[["release"]]), paste("cpu:", machine[["cpu"]]),
    paste("ram_gb:", round(as.numeric(machine[["ram_gb"]]), 1)), paste("R:", R.version.string),
    paste("dependency library:", deps_library)
), file.path(out, "provenance.txt"), append = TRUE)

# ---- One library per version, installed from its commit
libraries <- list()
for (v in cfg$versions) {
    lib <- file.path(out, "libs", v$id)
    if (!dir.exists(file.path(lib, "ScIGMA"))) {
        dir.create(lib, recursive = TRUE, showWarnings = FALSE)
        src <- file.path(tempdir(), paste0("ScIGMA_", v$id))
        dir.create(src)
        archive <- file.path(tempdir(), paste0(v$id, ".tar"))
        stopifnot(system2("git", c("-C", repo, "archive", "-o", archive, v$commit)) == 0L)
        utils::untar(archive, exdir = src)
        unlink(file.path(src, ".Rprofile"))
        message("Installing ", v$label, " (", v$commit, ")")
        status <- system2(
            file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs", paste0("--library=", lib), src),
            env = paste0("R_LIBS=", deps_library),
            stdout = file.path(out, "logs", paste0("install_", v$id, ".log")), stderr = file.path(out, "logs", paste0("install_", v$id, ".log"))
        )
        if (status != 0L) stop("Installation of ", v$id, " failed: see logs/install_", v$id, ".log", call. = FALSE)
        writeLines(system2("git", c("-C", repo, "rev-parse", v$commit), stdout = TRUE), file.path(lib, "COMMIT"))
    }
    libraries[[v$id]] <- lib
}

# ---- Datasets
dataset_file <- function(d) {
    path <- arg_value(paste0("file_", d$id))
    if (is.null(path)) path <- if (!is.null(d[["file"]])) d[["file"]] else yaml::read_yaml(d$file_from_config)$default$dataset$file
    normalizePath(path, mustWork = TRUE)
}
datasets <- cfg$datasets
only <- arg_value("datasets")
if (!is.null(only)) datasets <- Filter(function(d) d$id %in% strsplit(only, ",")[[1L]], datasets)
replicates <- as.integer(arg_value("replicates", cfg$replicates))
for (d in datasets) {
    write(paste0("dataset ", d$id, ": MD5 ", unname(tools::md5sum(dataset_file(d))), " (", format(Sys.time(), "%H:%M:%S"), ")"),
          file.path(out, "provenance.txt"), append = TRUE)
}

# ---- Peak resident memory and wall time as reported by /usr/bin/time
parse_time <- function(lines) {
    if (os == "Darwin") {
        peak <- as.numeric(sub("^\\s*(\\d+)\\s+maximum resident set size.*", "\\1", grep("maximum resident set size", lines, value = TRUE)))
        wall <- as.numeric(sub("^\\s*([0-9.]+)\\s+real.*", "\\1", grep("^\\s*[0-9.]+\\s+real", lines, value = TRUE)))
        c(peak_gb = peak / 1024^3, wall = wall)
    } else {
        peak <- as.numeric(sub(".*:\\s*", "", grep("Maximum resident set size", lines, value = TRUE)))
        wall_txt <- sub(".*\\):\\s*", "", grep("Elapsed \\(wall clock\\)", lines, value = TRUE))
        parts <- rev(as.numeric(strsplit(wall_txt, ":")[[1L]]))
        c(peak_gb = peak / 1024^2, wall = sum(parts * c(1, 60, 3600)[seq_along(parts)]))
    }
}
time_flag <- if (os == "Darwin") "-l" else "-v"

# Interleaved order (replicate, dataset, version, mode) so that a drift of the machine or of the
# network affects both versions alike
for (r in seq_len(replicates)) for (d in datasets) for (v in cfg$versions) for (m in cfg$modes) {
    id <- paste(d$id, v$id, m, r, sep = "_")
    row_file <- file.path(out, "runs", paste0(id, ".csv"))
    if (file.exists(row_file)) next
    message(format(Sys.time(), "%H:%M:%S"), " ", id)
    log_file <- file.path(out, "logs", paste0(id, ".log"))
    task_csv <- file.path(out, "runs", paste0(id, ".task.csv"))
    h5_file <- dataset_file(d)
    owd <- setwd(out)  # no .Rprofile here: renv does not take over the libraries
    status <- system2(
        "/usr/bin/time", c(time_flag, rscript, "--vanilla", task_script, config_file, v$id, d$id, h5_file, m, r, task_csv),
        env = c(paste0("R_LIBS=", libraries[[v$id]], ":", deps_library), "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE"),
        stdout = log_file, stderr = log_file
    )
    setwd(owd)
    measured <- parse_time(readLines(log_file))
    row <- if (file.exists(task_csv)) {
        read.csv(task_csv)
    } else {
        data.frame(Version_Id = v$id, Dataset_Id = d$id, Mode = m, Replicate = r, Step_Status = "process failed")
    }
    row$Version_Label <- v$label
    row$Dataset_Label <- d$label
    row$Exit_Status <- status
    row$Peak_Rss_Gb <- measured[["peak_gb"]]
    row$Process_Wall_Seconds <- measured[["wall"]]
    write.csv(row, row_file, row.names = FALSE)
    unlink(task_csv)
    message("  peak ", round(measured[["peak_gb"]], 2), " GB, ", round(measured[["wall"]], 1), " s, exit ", status)
}

# ---- Collection
files <- list.files(file.path(out, "runs"), pattern = "\\.csv$", full.names = TRUE)
files <- files[!grepl("\\.task\\.csv$", files)]
rows <- lapply(files, read.csv)
all_columns <- unique(unlist(lapply(rows, names)))
runs <- do.call(rbind, lapply(rows, function(x) {
    x[setdiff(all_columns, names(x))] <- NA
    x[all_columns]
}))
runs <- runs[order(runs$Dataset_Id, runs$Version_Id, runs$Mode, runs$Replicate), ]
write.csv(runs, file.path(out, "runs.csv"), row.names = FALSE)

# Same filtered genotypes in both versions? (one checksum per dataset expected)
steps <- runs[runs$Mode == "step", ]
same <- tapply(steps$Filtered_Md5, steps$Dataset_Id, function(x) length(unique(x[!is.na(x)])) == 1L)
writeLines(paste(names(same), ifelse(same, "identical filtered genotypes in all runs", "DIFFERENT filtered genotypes"), sep = ": "),
           file.path(out, "filtered_identity.txt"))
message(paste(readLines(file.path(out, "filtered_identity.txt")), collapse = "\n"))
message("Done: ", file.path(out, "runs.csv"))
