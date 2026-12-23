# The exported functions check their arguments themselves, whatever the interface restricts. The table
# below gives, for each argument, what it accepts; the last test makes sure that no argument is forgotten.

# Values that no argument of a kind accepts
common_wrong <- list(text = "a", null = NULL, missing = NA_real_, not_a_number = NaN, several = c(1, 2), logical = TRUE)
wrong_values <- list(
    at_least_0 = c(common_wrong, list(negative = -1, infinite = Inf)),
    percent = c(common_wrong, list(negative = -1, infinite = Inf, above_100 = 100.5)),
    positive = c(common_wrong, list(negative = -1, zero = 0, infinite = Inf)),
    positive_or_infinite = c(common_wrong, list(negative = -1, zero = 0)),
    limit = c(common_wrong, list(negative = -1)),
    at_least_2 = c(common_wrong, list(negative = -1, one = 1, fraction = 15.5, infinite = Inf)),
    flag = list(text = "yes", null = NULL, missing = NA, several = c(TRUE, FALSE), number = 1),
    string = list(number = 1, null = NULL, missing = NA_character_, none = character(), several = c("CD19", "CD33")),
    strings = list(number = 1, null = NULL, missing = c("CD19", NA), none = character()),
    strings_or_none = list(number = 1, missing = c("CD19", NA)),
    seed = list(text = "a", missing = NA_real_, several = c(1, 2), negative = -1, fraction = 1.5, infinite = Inf),
    choice = list(unknown = "nope"),
    known = list(unknown = "nope")
)

# The message says which argument is wrong; match.arg() lists the choices instead
expect_refused <- function(name, arguments, argument, kind) {
    pattern <- if (kind == "choice") "should be one of" else paste0("`", argument, "`")
    for (case in names(wrong_values[[kind]])) {
        given <- arguments
        given[argument] <- wrong_values[[kind]][case]
        expect_error(
            suppressMessages(do.call(name, given)), pattern,
            fixed = TRUE, info = paste(name, argument, case)
        )
    }
}

dna_checks <- list(
    filter_annotate_variants = c(
        min_dp = "at_least_0", min_gq = "at_least_0", vaf_ref = "percent", vaf_hom = "percent",
        vaf_het = "percent", min_cell_pt = "percent", min_mut_cell_pt = "percent", keep_selected = "flag"
    ),
    select_variants = c(variant_ids = "strings"),
    run_compass_inference = c(chains = "positive", chain_length = "positive", patient_sex = "string", seed = "seed"),
    run_cnv_analysis = c(
        diploid_reference = "string", diploid_reference = "known", amp_completeness = "percent",
        amp_read_depth = "at_least_0", mean_cell_read_depth = "at_least_0", use_compass_clones = "flag",
        min_native_pct = "percent"
    ),
    generate_cnv_heatmap_filtered = c(features = "strings_or_none", projection_type = "known"),
    generate_cnv_lineplot_filtered = c(
        features = "strings_or_none", projection_type = "string", projection_type = "known",
        clone = "known", show_origin = "flag"
    )
)
protein_checks <- list(
    normalize_protein_asinh = c(cofactor = "positive"),
    normalize_protein_dsb = c(min_bg_counts = "at_least_0", max_bg_counts = "limit"),
    normalize_protein_nsp = c(seed = "seed"),
    run_protein_pca = c(norm_method = "choice", asinh_cofactor = "positive", seed = "seed"),
    run_protein_umap = c(
        features = "strings_or_none", features = "known", n_neighbors = "at_least_2",
        min_dist = "at_least_0", seed = "seed"
    ),
    run_protein_clustering = c(resolution = "at_least_0", seed = "seed"),
    generate_protein_heatmap = c(
        mode = "choice", cluster_proteins = "flag", cluster_within_clones = "flag", cluster_clones = "flag",
        include_unassigned = "flag", exclude = "strings_or_none", max_cells_per_clone = "positive_or_infinite",
        clip = "positive_or_infinite", seed = "seed", show_origin = "flag"
    ),
    generate_protein_biplot = c(
        xvar = "string", yvar = "string", logx = "flag", logy = "flag", color_genotype = "strings_or_none",
        color_genotype = "known", show_origin = "flag", min_native_pct = "percent", below_threshold = "choice"
    ),
    generate_protein_umap_markers = c(markers = "strings", clip = "positive_or_infinite")
)
multiomics_checks <- list(
    generate_multi_umap_dna_clones = c(
        use_compass = "flag", show_origin = "flag", min_native_pct = "percent", below_threshold = "choice"
    ),
    generate_multi_umap_dna_genotype = c(
        variant_id = "string", variant_id = "known", use_compass = "flag", show_origin = "flag"
    ),
    generate_multi_barplot_clones_per_cluster = c(
        use_compass = "flag", show_origin = "flag", min_native_pct = "percent"
    ),
    generate_multi_barplot_clones_per_gate = c(
        use_compass = "flag", show_origin = "flag", min_native_pct = "percent"
    ),
    generate_multi_barplot_variant_genotype = c(
        variant_ids = "strings", variant_ids = "known", use_compass = "flag", show_origin = "flag"
    ),
    generate_multi_barplot_gating_genotype = c(
        variant_ids = "strings", variant_ids = "known", use_compass = "flag", target_gate = "string",
        show_origin = "flag"
    ),
    summarise_genotype_origin = c(by = "choice")
)

# Valid values of the arguments that have no default
valid_arguments <- function(name, obj) {
    variants <- rownames(obj$variants.filtered)
    others <- list(
        select_variants = list(variant_ids = variants),
        run_cnv_analysis = list(diploid_reference = "clone_03"),
        generate_cnv_lineplot_filtered = list(clone = "clone_01"),
        generate_protein_biplot = list(xvar = "CD19", yvar = "CD33", color_genotype = "clone_01"),
        generate_protein_umap_markers = list(markers = "CD19"),
        generate_multi_umap_dna_genotype = list(variant_id = variants[1]),
        generate_multi_barplot_variant_genotype = list(variant_ids = variants),
        generate_multi_barplot_gating_genotype = list(variant_ids = variants),
        set_protein_gates = list(gates = list(all = names(obj$dna.clones)))
    )
    c(list(obj = obj), others[[name]])
}

# What the functions modify in the object
state <- function(obj) {
    list(
        obj$dna.clones, obj$variants.filtered, obj$ploidy.mtx, obj$cnv.active.clones, obj$protein_gates,
        obj$seed_log, S4Vectors::metadata(obj$mae)$protein_normalize_method,
        rownames(obj$mae[["proteins"]]), SummarizedExperiment::assayNames(obj$mae[["proteins"]]),
        obj$seurat_object@reductions$umap@cell.embeddings, obj$seurat_object$seurat_clusters
    )
}

expect_table_refused <- function(table) {
    obj <- example_scigma_object()
    before <- state(obj)
    for (name in names(table)) {
        arguments <- valid_arguments(name, obj)
        for (i in seq_along(table[[name]])) {
            expect_refused(name, arguments, names(table[[name]])[i], table[[name]][[i]])
        }
    }
    expect_identical(state(obj), before) # refused before the object is modified
}

test_that("the DNA and copy-number functions refuse wrong arguments and leave the object as it was", {
    expect_table_refused(dna_checks)
})

test_that("the protein functions refuse wrong arguments and leave the object as it was", {
    expect_table_refused(protein_checks)
})

test_that("the multi-omics functions refuse wrong arguments", {
    expect_table_refused(multiomics_checks)
})

exported_functions <- function() {
    exported <- sort(getNamespaceExports("ScIGMA"))
    Filter(function(name) is.function(getExportedValue("ScIGMA", name)), exported)
}

test_that("every function that takes an object says so when it gets something else", {
    obj <- example_scigma_object()
    with_object <- Filter(function(name) "obj" %in% names(formals(name)), exported_functions())
    expect_gt(length(with_object), 25L)
    for (name in with_object) {
        for (wrong in list(NULL, list(), "sample.h5", data.frame())) {
            arguments <- valid_arguments(name, obj)
            arguments["obj"] <- list(wrong)
            expect_error(do.call(name, arguments), "`obj` must be a ScIGMA_object", fixed = TRUE, info = name)
        }
    }
})

test_that("the functions of the proteins say that a DNA file has none", {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    dna <- suppressMessages(read_tapestri_h5(file, sample_name = "example", omic_type = "DNA"))
    calls <- list(
        normalize_protein_asinh = list(), normalize_protein_dsb = list(), normalize_protein_nsp = list(),
        run_protein_pca = list(), generate_protein_ridgeplot = list(), generate_protein_barplot = list(),
        generate_protein_biplot = list(xvar = "CD19", yvar = "CD33"), set_protein_gates = list(gates = list(a = "b"))
    )
    for (name in names(calls)) {
        expect_error(
            suppressMessages(do.call(name, c(list(obj = dna), calls[[name]]))),
            "The object has no `proteins` experiment", fixed = TRUE, info = name
        )
    }
})

test_that("the arguments that go together are checked together", {
    obj <- example_scigma_object()
    variants <- rownames(obj$variants.filtered)
    expect_error(normalize_protein_dsb(obj, min_bg_counts = 500, max_bg_counts = 10), "must be greater than")
    expect_error(run_protein_umap(obj, dims = 1), "`dims` must be a single whole number from 2 to 9")
    expect_error(run_protein_umap(obj, dims = 10), "`dims` must be a single whole number from 2 to 9")
    expect_error(run_cnv_analysis(obj, "clone_03", exclude_clone = "clone_03"), "Unknown clone in `diploid_reference`")
    expect_error(run_cnv_analysis(obj, "clone_03", exclude_clone = c("small", "clone_01")), "`exclude_clone`")
    expect_error(generate_multi_barplot_variant_genotype(obj, variants[c(1, 1)]), "must be given once")
    expect_error(generate_multi_barplot_gating_genotype(obj, variants[c(1, 1)]), "must be given once")
    expect_error(summarise_genotype_origin(obj, by = "clone", clones = c("a", "b")), "named by the barcodes")
    cells <- colnames(obj$mae[["proteins"]])
    expect_error(set_protein_gates(obj, list(a = cells[1:2], a = cells[3:4])), "its own name")
    expect_error(set_protein_gates(obj, cells), "named list")
})

test_that("reading a file and making the example check their arguments", {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    for (path in list(NULL, NA_character_, 1, tempdir(), file.path(tempdir(), "absent.h5"), c(file, file))) {
        expect_error(read_tapestri_h5(path, "example"), "`filepath` must be the path of an existing .h5 file", fixed = TRUE)
    }
    for (sample in list(NULL, NA, c("a", "b"))) {
        expect_error(read_tapestri_h5(file, sample), "`sample_name` must be a single name", fixed = TRUE)
    }
    expect_error(read_tapestri_h5(file, "example", omic_type = "RNA"), "should be one of")
    expect_error(example_scigma_object(refresh = "yes"), "`refresh` must be TRUE or FALSE", fixed = TRUE)
})

test_that("the NSP classes check their arguments", {
    reads <- matrix(as.numeric(1:60), nrow = 12)
    expect_nsp_refused <- function(argument, kind) {
        for (wrong in wrong_values[[kind]]) {
            expect_error(do.call(NSP$new, stats::setNames(list(wrong), argument)), paste0("`", argument, "`"), fixed = TRUE)
        }
    }
    expect_nsp_refused("jitter", "at_least_0")
    expect_nsp_refused("sample_size", "positive_or_infinite")
    expect_error(NSP$new(max_zero_read_cells = 1.1), "from 0 to 1")
    expect_error(NSP$new(random_state = "a"), "`seed` must be")
    expect_error(NSP$new()$transform(as.data.frame(reads)), "`reads` must be a numeric matrix")
    expect_error(NSP$new()$transform(replace(reads, 1, NA)), "without missing or infinite value")
    expect_error(NSP$new()$transform(-reads), "negative count")
    expect_error(NSP$new()$transform(reads, scale = 0), "`scale` must be a single positive number")
    for (wrong in wrong_values$positive) {
        expect_error(ExpressionProfile$new(bandwidth = wrong), "`bandwidth` must be a single positive number")
    }
    for (wrong in list("a", NULL, numeric(), c(1, NA), c(1, Inf))) {
        expect_error(ExpressionProfile$new()$fit(wrong), "`expression` must be a numeric vector")
    }
})

test_that("the bounds of the ranges are accepted", {
    expect_silent(check_number(0, "x"))
    expect_silent(check_number(100, "x", max = 100))
    expect_silent(check_number(1L, "x", positive = TRUE))
    expect_silent(check_number(Inf, "x", infinite = TRUE))
    expect_identical(check_count(2, "x", min = 2L), 2L)
    expect_silent(check_strings(c("a", "b"), "x", choices = letters, several = TRUE))
    expect_error(check_strings(c("a", "A"), "x", choices = letters, several = TRUE), "Unknown values in `x`: A", fixed = TRUE)
    # A long list of choices is cut
    expect_error(check_strings("A", "x", choices = letters), "a, b, c, d, e, f, g, h, i, j, ...)", fixed = TRUE)
})

test_that("a line plot shows the first clone by default", {
    obj <- example_scigma_object()
    first <- plotly::plotly_build(generate_cnv_lineplot_filtered(obj, clone = colnames(obj$ploidy.mtx)[1]))
    default <- plotly::plotly_build(generate_cnv_lineplot_filtered(obj))
    expect_identical(default$x$data[[1]]$y, first$x$data[[1]]$y)
    expect_identical(default$x$layout$title, first$x$layout$title)
})

test_that("a variant that is selected twice counts once, and no clone can be excluded", {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    vep <- readRDS(system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA"))
    ids <- rownames(example_scigma_object()$variants.filtered)
    selected <- function(ids) {
        obj <- suppressMessages(read_tapestri_h5(file, sample_name = "example"))
        obj <- suppressMessages(filter_annotate_variants(obj, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = vep))
        suppressMessages(select_variants(obj, ids))
    }
    once <- selected(ids)
    twice <- selected(c(ids[1], ids))
    expect_identical(twice$variants.filtered, once$variants.filtered)
    expect_identical(twice$dna.clones, once$dna.clones)
    for (none in list(NULL, NA, NA_character_)) {
        all_clones <- suppressMessages(run_cnv_analysis(once, "clone_03", exclude_clone = none))
        expect_setequal(colnames(all_clones$ploidy.mtx), levels(factor(once$dna.clones)))
    }
})

test_that("no argument of an exported function is left out of these tests", {
    # Checked above, or in the test file named here
    elsewhere <- list(
        filter_annotate_variants = c("variants", "annotation"), # test-filter_variants.R, test-workflow.R
        run_cnv_analysis = "exclude_clone",
        run_protein_umap = "dims",
        set_protein_gates = "gates",
        generate_protein_ridgeplot = "markers", # test-ridge_plot.R
        generate_multi_barplot_variant_genotype = c("cluster_subset", "cells"), # test-multiomics_genotype_origin.R
        summarise_genotype_origin = "clones",
        read_tapestri_h5 = c("filepath", "sample_name", "omic_type"),
        example_scigma_object = "refresh",
        save_scigma_mae = c("mae", "file"), load_scigma_mae = c("file", "dir") # test-mae_export.R
    )
    not_checked <- list(
        generate_protein_barplot = "title", generate_protein_biplot = "title", # any label
        generate_cnv_heatmap_filtered = "show_origin", # no longer used
        run_app = names(formals(run_app)) # given to shiny::shinyApp()
    )
    tables <- c(dna_checks, protein_checks, multiomics_checks)
    for (name in exported_functions()) {
        covered <- c("obj", names(tables[[name]]), elsewhere[[name]], not_checked[[name]])
        expect_identical(setdiff(names(formals(name)), covered), character(0), info = name)
    }
})
