# One measurement of the benchmark (README.md): loads an h5 file with the installed ScIGMA (first
# library of R_LIBS), then, in mode "step", runs the filter step as the application of that version
# does. Writes one CSV row. The peak memory is measured outside, by /usr/bin/time (run_filter_benchmark.R).
# usage: Rscript --vanilla filter_benchmark_task.R <config> <version_id> <dataset_id> <h5> <mode> <replicate> <out_csv>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7L)
config_file <- args[[1L]]
version_id <- args[[2L]]
dataset_id <- args[[3L]]
h5_file <- args[[4L]]
mode <- args[[5L]]
replicate <- as.integer(args[[6L]])
out_csv <- args[[7L]]
stopifnot(mode %in% c("load", "step"), file.exists(h5_file))

cfg <- yaml::read_yaml(config_file)$default
set.seed(cfg$seed)
suppressPackageStartupMessages(library(ScIGMA))
ns <- asNamespace("ScIGMA")
elapsed <- function() proc.time()[["elapsed"]]
rss_gb <- function() as.numeric(system2("ps", c("-o", "rss=", "-p", Sys.getpid()), stdout = TRUE)) / 1024^2

# Package versions of this run, once per version
session_file <- file.path(dirname(out_csv), paste0("sessioninfo_", version_id, ".txt"))
if (!file.exists(session_file)) writeLines(capture.output(sessionInfo()), session_file)

# ---- Timing wrappers around the two internal functions that both versions share
vep <- list(seconds = 0, status = "not_called", n_variants = NA_integer_)
filt <- list(seconds = NA_real_, md5 = NA_character_, n_cells = NA_integer_, n_variants = NA_integer_, overhead = 0)
original_vep <- get("fetch_clinical_vep_annotations", ns)
original_filter <- get("filter_variant_ScIGMA_mae", ns)

timed_vep <- function(custom_variant_vector, ...) {
    vep$n_variants <<- length(custom_variant_vector)
    t0 <- elapsed()
    on.exit(vep$seconds <<- vep$seconds + elapsed() - t0)
    result <- tryCatch(original_vep(custom_variant_vector, ...), error = function(e) {
        vep$status <<- paste("error:", conditionMessage(e))
        stop(e)
    })
    vep$status <<- "ok"
    result
}
timed_filter <- function(...) {
    t0 <- elapsed()
    result <- original_filter(...)
    t1 <- elapsed()
    filt$seconds <<- t1 - t0
    on.exit(filt$overhead <<- elapsed() - t1)
    # Content of the filtered genotypes and allele frequencies, to compare the two versions
    sce <- result$mae[["dna_variants"]]
    content <- list(
        variants = rownames(sce), cells = colnames(sce),
        gt = as.matrix(SummarizedExperiment::assay(sce, "gt")),
        vaf = as.matrix(SummarizedExperiment::assay(sce, "vaf"))
    )
    dimnames(content$gt) <- NULL
    dimnames(content$vaf) <- NULL
    tmp <- tempfile()
    saveRDS(content, tmp, compress = FALSE)
    filt$md5 <<- unname(tools::md5sum(tmp))
    unlink(tmp)
    filt$n_cells <<- ncol(sce)
    filt$n_variants <<- nrow(sce)
    result
}
assignInNamespace("fetch_clinical_vep_annotations", timed_vep, ns = "ScIGMA")
assignInNamespace("filter_variant_ScIGMA_mae", timed_filter, ns = "ScIGMA")

# ---- Loading, as the application of this version does
t0 <- elapsed()
obj <- if (exists("read_tapestri_h5", envir = ns, inherits = FALSE)) {
    get("read_tapestri_h5", ns)(filepath = h5_file, sample_name = dataset_id, omic_type = cfg$omic_type)
} else {
    get("loadH5_HDF5_biocond", ns)(filepath = h5_file, sample_name = dataset_id, omic_type = cfg$omic_type)
}
load_seconds <- elapsed() - t0
rss_after_load <- rss_gb()
n_cells_raw <- ncol(obj$mae[["dna_variants"]])
n_variants_raw <- nrow(obj$mae[["dna_variants"]])

# ---- Filter step (filtering + annotation), as the module of this version calls it
step_seconds <- NA_real_
step_status <- "not_run"
if (mode == "step") {
    f <- cfg$filters
    t0 <- elapsed()
    step_status <- tryCatch({
        if (exists("filter_annotate_variants", envir = ns, inherits = FALSE)) {
            # 0.99.17: VEP failures are caught inside; no pre-selection of variants
            obj <- get("filter_annotate_variants", ns)(
                obj = obj, min_dp = f$min_dp, min_gq = f$min_gq, vaf_ref = f$vaf_ref,
                vaf_hom = f$vaf_hom, vaf_het = f$vaf_het, min_cell_pt = f$min_cell_pt,
                min_mut_cell_pt = f$min_mut_cell_pt
            )
        } else {
            # 0.99.3: the module then sanitises the strings of the object
            obj <- get("filter_and_annotate_variants", ns)(
                obj = obj, paths = NULL, min_dp = f$min_dp, min_gq = f$min_gq, vaf_ref = f$vaf_ref,
                vaf_hom = f$vaf_hom, vaf_het = f$vaf_het, min_cell_pt = f$min_cell_pt,
                min_mut_cell_pt = f$min_mut_cell_pt
            )
            obj$mae <- get("sanitize_mae_strings", ns)(obj$mae)
        }
        "completed"
    }, error = function(e) paste("failed:", conditionMessage(e)))
    # The checksum computed in the wrapper is not part of the step
    step_seconds <- elapsed() - t0 - filt$overhead
}

row <- data.frame(
    Version_Id = version_id,
    ScIGMA_Version = as.character(packageVersion("ScIGMA")),
    Dataset_Id = dataset_id,
    Mode = mode,
    Replicate = replicate,
    N_Cells_Raw = n_cells_raw,
    N_Variants_Raw = n_variants_raw,
    Load_Seconds = load_seconds,
    Rss_After_Load_Gb = rss_after_load,
    Step_Status = step_status,
    Step_Seconds = step_seconds,
    Filter_Seconds = filt$seconds,
    Vep_Seconds = if (mode == "step") vep$seconds else NA_real_,
    Vep_Status = vep$status,
    Vep_N_Variants = vep$n_variants,
    N_Cells_Kept = filt$n_cells,
    N_Variants_Kept = filt$n_variants,
    Filtered_Md5 = filt$md5
)
write.csv(row, out_csv, row.names = FALSE)
