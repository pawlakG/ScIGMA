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
    at_least_2 = c(common_wrong, list(negative = -1, one = 1, infinite = Inf)),
    at_least_2_or_infinite = c(common_wrong, list(negative = -1, one = 1)),
    flag = list(text = "yes", null = NULL, missing = NA, several = c(TRUE, FALSE), number = 1),
    string = list(number = 1, null = NULL, missing = NA_character_, none = character(), several = c("CD19", "CD33")),
    string_or_none = list(number = 1, none = character(), several = c("small", "clone_01")),
    strings = list(number = 1, null = NULL, missing = c("CD19", NA), none = character()),
    strings_or_none = list(number = 1, missing = c("CD19", NA)),
    seed = list(text = "a", missing = NA_real_, several = c(1, 2), negative = -1, fraction = 1.5, infinite = Inf),
    choice = list(unknown = "nope"),
    known = list(unknown = "nope"),
    label = list(several = c("a", "b"))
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
        min_native_pct = "percent", exclude_clone = "string_or_none", exclude_clone = "known"
    ),
    generate_cnv_heatmap_filtered = c(
        features = "strings_or_none", features = "known", projection_type = "known"
    ),
    generate_cnv_lineplot_filtered = c(
        features = "strings_or_none", features = "known", projection_type = "string", projection_type = "known",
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
        include_unassigned = "flag", exclude = "strings_or_none", exclude = "known", max_cells_per_clone = "positive_or_infinite",
        clip = "positive_or_infinite", seed = "seed", show_origin = "flag"
    ),
    generate_protein_biplot = c(
        xvar = "string", yvar = "string", logx = "flag", logy = "flag", color_genotype = "strings_or_none",
        color_genotype = "known", show_origin = "flag", min_native_pct = "percent", below_threshold = "choice"
    ),
    generate_protein_barplot = c(title = "label"),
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
        run_protein_pca = list(norm_method = "asinh"),
        generate_multi_umap_dna_genotype = list(variant_id = variants[1]),
        generate_multi_barplot_variant_genotype = list(variant_ids = variants),
        generate_multi_barplot_gating_genotype = list(variant_ids = variants),
        set_protein_gates = list(gates = list(all = names(obj$dna.clones)))
    )
    c(list(obj = obj), others[[name]])
}

# What the functions modify in the object, with the values of the matrices that they write
state <- function(obj) {
    fields <- c(
        "dna.clones", "dna.clones_pre_compass", "dna_clone_colors", "dna_clone_names", "variants.filtered",
        "cnv_dp_filtered", "is_cnv_filtered", "cnv.active.clones", "ploidy.mtx", "protein_gates", "seed_log"
    )
    dna <- obj$mae[["dna_variants"]]
    imputed <- if ("compass_imputed" %in% SummarizedExperiment::assayNames(dna)) {
        as.matrix(SummarizedExperiment::assay(dna, "compass_imputed"))
    }
    list(
        lapply(stats::setNames(fields, fields), function(field) obj[[field]]),
        S4Vectors::metadata(obj$mae)[c("compass", "protein_normalize_method")], imputed,
        lapply(as.list(SummarizedExperiment::assays(obj$mae[["proteins"]])), as.matrix),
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
    expect_error(run_cnv_analysis(obj, "clone_03", exclude_clone = "clone_03"), "are the same clone (clone_03)", fixed = TRUE)
    expect_error(run_cnv_analysis(obj, "clone_03", exclude_clone = c("small", "clone_01")), "`exclude_clone`")
    expect_error(generate_multi_barplot_variant_genotype(obj, variants[c(1, 1)]), "must be given once")
    expect_error(generate_multi_barplot_gating_genotype(obj, variants[c(1, 1)]), "must be given once")
    expect_error(run_protein_umap(obj, features = "CD19"), "at least two markers")
    expect_error(run_protein_umap(obj, features = c("CD19", "CD19")), "at least two markers")
    n_cells <- ncol(obj$seurat_object)
    expect_error(run_protein_umap(obj, n_neighbors = n_cells + 1), paste("single number from 2 to", n_cells))
    expect_error(generate_cnv_heatmap_filtered(obj, features = c("chr17", "TP53")), "chromosomes or genes, not both")
    expect_error(generate_cnv_lineplot_filtered(obj, features = "CHR17"), "Unknown chromosomes or genes in `features`: CHR17")
    expect_error(summarise_genotype_origin(obj, by = "clone", clones = c("a", "b")), "named by the barcodes")
    cells <- colnames(obj$mae[["proteins"]])
    expect_error(set_protein_gates(obj, list(a = cells[1:2], a = cells[3:4])), "its own name")
    expect_error(set_protein_gates(obj, cells), "named list")
    expect_error(set_protein_gates(obj, stats::setNames(list(), character())), "named list")
    expect_error(set_protein_gates(obj, list(All = cells[1:2])), "cannot be named \"All\"")
})

test_that("reading a file and making the example check their arguments", {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    for (path in list(NULL, NA_character_, 1, tempdir(), file.path(tempdir(), "absent.h5"), c(file, file))) {
        expect_error(read_tapestri_h5(path, "example"), "`filepath` must be the path of an existing .h5 file", fixed = TRUE)
    }
    for (sample in list(NULL, NA, c("a", "b"), "", TRUE, list("a"))) {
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
    expect_nsp_refused("sample_size", "at_least_2_or_infinite")
    expect_error(NSP$new(max_zero_read_cells = 1.1), "from 0 to 1")
    expect_nsp_refused("random_state", "seed")
    # Without a difference between the cells the fits have no slope: every value was NA
    same_total <- matrix(rep(c(100, 90, 80, 1, 2, 3), each = 20), nrow = 20)
    expect_error(suppressMessages(NSP$new()$transform(same_total)), "must differ in their total number")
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

test_that("a variant without COMPASS genotype is not shown as missing in every cell", {
    obj <- example_scigma_object()
    absent <- setdiff(rownames(obj$mae[["dna_variants"]]), rownames(obj$variants.filtered))[1]
    refused <- "COMPASS was not given these variants"
    expect_error(generate_multi_umap_dna_genotype(obj, absent), refused)
    expect_error(generate_multi_barplot_variant_genotype(obj, absent), refused)
    expect_error(generate_multi_barplot_gating_genotype(obj, absent), refused)
    native <- generate_multi_umap_dna_genotype(obj, absent, use_compass = FALSE)
    expect_true(any(native$data$Variant_Genotype %in% c("WT", "HET", "HOM")))
})

test_that("clones taken from the object, a factor, are read by their name", {
    obj <- example_scigma_object()$clone()
    clone <- factor("clone_02", levels = levels(obj$dna.clones))
    figure <- function(clone) plotly::plotly_build(generate_cnv_lineplot_filtered(obj, clone = clone))$x$layout$title
    expect_identical(figure(clone), figure("clone_02"))
    biplot <- function(clone) {
        built <- plotly::plotly_build(generate_protein_biplot(obj, "CD19", "CD33", color_genotype = clone))
        lapply(built$x$data, function(trace) trace[c("name", "x", "y")])
    }
    expect_identical(biplot(clone), biplot("clone_02"))
    suppressMessages(run_cnv_analysis(obj, clone))
    by_factor <- obj$ploidy.mtx
    suppressMessages(run_cnv_analysis(obj, "clone_02"))
    expect_identical(by_factor, obj$ploidy.mtx)
})

test_that("the cofactor of the arcsinh is only checked when it is used", {
    obj <- example_scigma_object()$clone()
    expect_no_error(suppressWarnings(suppressMessages(run_protein_pca(obj, "CLR", asinh_cofactor = NULL))))
})

test_that("the clusters and the cells to count are compared with those of the object", {
    obj <- example_scigma_object()
    variants <- rownames(obj$variants.filtered)
    cells <- colnames(obj$seurat_object)
    bars <- function(...) generate_multi_barplot_variant_genotype(obj, variants, ...)
    for (wrong in list(99, NA, TRUE, character())) {
        expect_error(bars(cluster_subset = wrong), "None of the clusters of `cluster_subset`", fixed = TRUE)
    }
    expect_error(bars(cells = "nope"), "None of the cells of `cells`", fixed = TRUE)
    expect_warning(bars(cluster_subset = c(0, 99)), "Unknown clusters in `cluster_subset`, left out: 99", fixed = TRUE)
    expect_warning(bars(cells = c(cells, "nope")), "Unknown cells in `cells`, left out: nope", fixed = TRUE)
    expect_no_warning(bars(cluster_subset = 0, cells = cells))
})

test_that("clones that name no cell of the object are refused", {
    obj <- example_scigma_object()
    for (clones in list(c(x = "a", y = "b"), stats::setNames(character(), character()))) {
        for (by in c("clone", "clone_variant")) {
            expect_error(summarise_genotype_origin(obj, by = by, clones = clones), "check the barcodes")
        }
    }
    expect_identical(summarise_genotype_origin(obj, by = "clone", clones = obj$dna.clones[1:50])$N_Cells |> sum(), 50L)
})

# The example object is shared by the tests: those that modify an object take a copy, or read the file
filtered_example <- function() {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    vep <- readRDS(system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA"))
    obj <- suppressMessages(read_tapestri_h5(file, sample_name = "example"))
    suppressMessages(filter_annotate_variants(obj, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = vep))
}

test_that("a new selection removes the results of the previous one", {
    obj <- example_scigma_object()$clone()
    variants <- rownames(obj$variants.filtered)
    expect_true(has_compass(obj))
    expect_message(select_variants(obj, variants[1:2]), "COMPASS results of the previous selection are removed")
    expect_false(has_compass(obj))
    expect_null(obj$ploidy.mtx)
    expect_null(obj$cnv.active.clones)
    expect_error(run_cnv_analysis(obj, "clone_01", use_compass_clones = TRUE), "COMPASS")
    expect_no_match(generate_multi_umap_dna_clones(obj, use_compass = FALSE)$labels$caption, "COMPASS,")
})

test_that("the same selection keeps the COMPASS results, also in an object that was reloaded", {
    obj <- example_scigma_object()$clone()
    variants <- rownames(obj$variants.filtered)
    before <- state(obj)
    expect_message(select_variants(obj, variants), "already selected")
    expect_identical(state(obj), before)

    archive <- tempfile(fileext = ".zip")
    suppressMessages(save_scigma_mae(obj$mae, archive))
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    reloaded <- suppressMessages(read_tapestri_h5(file, sample_name = "example"))
    reloaded$mae <- load_scigma_mae(archive)
    suppressMessages(select_variants(reloaded, rev(variants)))
    expect_true(has_compass(reloaded))
    clones <- reloaded$dna.clones[names(obj$dna.clones)]
    # Same cells in each clone, whatever the names
    expect_identical(as.integer(rowSums(table(clones, obj$dna.clones) > 0)), rep(1L, nlevels(obj$dna.clones)))
    expect_identical(length(reloaded$dna.clones), length(obj$dna.clones))
})

test_that("a selection or a normalization that fails leaves the object as it was", {
    obj <- example_scigma_object()$clone()
    before <- state(obj)
    local_mocked_bindings(generate_dna_variant_heatmap = function(...) stop("no figure"))
    expect_error(suppressMessages(select_variants(obj, rownames(obj$variants.filtered)[1:2])), "no figure")
    expect_identical(state(obj), before)
    # Accepted by the check, too large for the PCA
    expect_error(suppressWarnings(suppressMessages(run_protein_pca(obj, "asinh", asinh_cofactor = 1e300))))
    expect_identical(state(obj), before)
})

test_that("a new selection forgets the names and the seed of the previous one", {
    obj <- example_scigma_object()$clone()
    variants <- rownames(obj$variants.filtered)
    suppressMessages(select_variants(obj, variants[1:2]))
    expect_null(obj$seed_log$COMPASS)
    renamed <- obj$dna.clones
    levels(renamed)[1] <- "BLAST"
    obj$dna_clones_renamed <- renamed
    suppressMessages(select_variants(obj, variants[3:4]))
    expect_null(obj$dna_clones_renamed)
    expect_false("BLAST" %in% levels(obj$dna.clones))
})

test_that("two alleles of one position are selected together", {
    obj <- filtered_example()
    dna <- obj$mae[["dna_variants"]]
    pair <- c("chr17:7577581:A/G", "chr17:7577581:A/GT")
    other <- setdiff(rownames(dna), pair)[1]
    rownames(dna)[rownames(dna) == other] <- pair[2]
    SummarizedExperiment::rowData(dna)$variant_id <- paste0("TP53:", rownames(dna))
    obj$mae[["dna_variants"]] <- dna
    expect_no_error(suppressMessages(select_variants(obj, pair)))
    expect_identical(rownames(obj$variants.filtered), pair)
})

test_that("the UMAP of a large panel uses the components that exist", {
    seurat <- example_scigma_object()$seurat_object
    expect_identical(default_umap_dims(seurat), as.integer(nrow(seurat) - 2L))
    fewer <- seurat
    fewer@reductions$pca@cell.embeddings <- seurat@reductions$pca@cell.embeddings[, 1:3]
    expect_identical(default_umap_dims(fewer), 3L)
})

test_that("a copy-number analysis that fails leaves the object as it was", {
    obj <- example_scigma_object()$clone()
    before <- state(obj)
    for (thresholds in list(
        list(amp_read_depth = 1e6), list(mean_cell_read_depth = 1e6), list(amp_completeness = 100)
    )) {
        arguments <- c(list(obj = obj, diploid_reference = "clone_03", use_compass_clones = TRUE), thresholds)
        expect_error(
            suppressWarnings(suppressMessages(do.call(run_cnv_analysis, arguments))),
            "No amplicon or no cell is left"
        )
        expect_identical(state(obj), before)
    }
    # A seed is recorded with the result it gave
    expect_error(suppressWarnings(suppressMessages(run_protein_umap(obj, min_dist = 5, seed = 7))))
    expect_error(suppressWarnings(suppressMessages(run_protein_clustering(obj, resolution = 100, seed = 7))))
    expect_identical(obj$seed_log, before[[1]]$seed_log)
})

test_that("the ploidy stays a matrix when one amplicon is left", {
    filtered <- list(filtered_cnv_mtx = matrix(
        c(10, 20, 30, 40), nrow = 1, dimnames = list("AMPL1", paste0("cell", 1:4))
    ))
    clones <- stats::setNames(c("a", "a", "b", "b"), paste0("cell", 1:4))
    ploidy <- process_cnv_to_clonal_profile(filtered, clones, diploid_ref = "a")
    expect_identical(dimnames(ploidy), list("AMPL1", c("a", "b")))
    expect_identical(ploidy[["AMPL1", "a"]], 2)
})

test_that("the steps that need annotated or selected variants say so", {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    obj <- suppressMessages(read_tapestri_h5(file, sample_name = "example"))
    expect_error(select_variants(obj, "chr17:7577581:A/G"), "Filter and annotate the variants first")
    expect_error(run_compass_inference(obj, chain_length = 2), "Filter and annotate the variants first")
    ready <- example_scigma_object()
    unselected <- ready$clone()
    unselected$variants.filtered <- NULL
    variants <- rownames(ready$variants.filtered)
    expect_error(run_cnv_analysis(unselected, "clone_03"), "Select the variants first")
    expect_error(generate_multi_barplot_variant_genotype(unselected, variants), "Select the variants first")
    expect_error(generate_multi_barplot_gating_genotype(unselected, variants), "Select the variants first")
})

test_that("the variants can be filtered a second time, and the annotation can be partial", {
    vep <- readRDS(system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA"))
    once <- filtered_example()
    again <- suppressMessages(filter_annotate_variants(once, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = vep))
    columns <- function(obj) colnames(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))
    expect_setequal(columns(again), columns(once))
    expect_false(identical(again, once)) # a new object, the first one is left as it was
    expect_no_error(suppressMessages(select_variants(again, "TP53:chr17:7577581:A/G")))

    partial <- function(annotation) {
        suppressMessages(filter_annotate_variants(once, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = annotation))
    }
    ids_only <- partial(vep["original_variant"])
    expect_no_error(suppressMessages(select_variants(ids_only, "chr17:7577581:A/G")))
    expect_warning(partial(transform(vep, original_variant = "none")), "`annotation` has none of the variants kept")
    none <- data.frame(original_variant = "chr1:1:A/G", gene = "X")
    expect_warning(unannotated <- partial(none), "`annotation` has none of the variants kept")

    # A second filtering clears the failure of the first annotation
    status <- function(obj) S4Vectors::metadata(obj$mae)$vep_status
    expect_identical(status(unannotated), "unavailable")
    annotated <- suppressMessages(
        filter_annotate_variants(unannotated, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = vep)
    )
    expect_null(status(annotated))

    # The columns of the file stay when the annotation has the same names
    rows <- as.data.frame(SummarizedExperiment::rowData(once$mae[["dna_variants"]]))
    earlier <- transform(rows, original_variant = rownames(rows), chrom = "wrong")[1:2, ]
    kept <- as.data.frame(SummarizedExperiment::rowData(partial(earlier)$mae[["dna_variants"]]))
    expect_identical(kept$chrom, rows$chrom)
    expect_identical(kept$amplicon, rows$amplicon)
    expect_identical(kept$gene[1:2], rows$gene[1:2])
})

test_that("a new filtering does not copy the COMPASS results", {
    vep <- readRDS(system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA"))
    obj <- example_scigma_object()$clone()
    again <- suppressMessages(filter_annotate_variants(obj, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = vep))
    expect_false(has_compass(again))
    expect_true(has_compass(obj))
    empty <- suppressWarnings(suppressMessages(filter_annotate_variants(obj, min_cell_pt = 100, min_mut_cell_pt = 100)))
    expect_error(select_variants(empty, "chr17:7577581:A/G"), "No variant is left after the filters")
})

test_that("a factor names the sample and the markers, and an unused `dir` is not checked", {
    file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
    expect_no_error(suppressMessages(read_tapestri_h5(file, sample_name = factor("s1"))))
    expect_identical(ridge_plot_markers(c("CD11b", "CD19", "CD34"), factor(c("CD34", "CD19"))), c("CD34", "CD19"))
    obj <- example_scigma_object()
    archive <- tempfile(fileext = ".zip")
    suppressMessages(save_scigma_mae(obj$mae, archive))
    extracted <- tempfile("extracted_")
    load_scigma_mae(archive, dir = extracted)
    expect_no_error(load_scigma_mae(extracted, dir = NULL))
    expect_error(load_scigma_mae(archive, dir = NULL), "`dir` must be the path of a directory")
})

test_that("a selection without any complete cell is reported", {
    obj <- filtered_example()
    dna <- obj$mae[["dna_variants"]]
    calls <- as.matrix(SummarizedExperiment::assay(dna, "gt"))
    calls["chr17:7577581:A/G", ] <- 3L
    SummarizedExperiment::assay(dna, "gt") <- calls
    obj$mae[["dna_variants"]] <- dna
    expect_warning(suppressMessages(select_variants(obj, "chr17:7577581:A/G")), "there is no native clone")
})

test_that("values that the drawing code did not accept are now drawn", {
    obj <- example_scigma_object()
    expect_no_error(generate_protein_heatmap(obj, clip = Inf))
    expect_lt(length(protein_heatmap_legend_ticks(1e5)), 20L)
    once <- generate_protein_biplot(obj, "CD19", "CD33", color_genotype = "clone_01")
    twice <- generate_protein_biplot(obj, "CD19", "CD33", color_genotype = c("clone_01", "clone_01"))
    expect_identical(twice$x$visdat |> length(), once$x$visdat |> length())
    expect_error(normalize_protein_dsb(obj, min_bg_counts = 498, max_bg_counts = 500), "empty droplets")
})

test_that("files that are not Tapestri files, or have no proteins, are named", {
    text <- tempfile(fileext = ".h5")
    writeLines("a", text)
    expect_error(read_tapestri_h5(text, "a"), "is not a readable HDF5 file", fixed = TRUE)
    other <- tempfile(fileext = ".h5")
    rhdf5::h5createFile(other)
    expect_error(read_tapestri_h5(other, "a"), "is not a Tapestri file", fixed = TRUE)
    dna_only <- tempfile(fileext = ".h5")
    file.copy(system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA"), dna_only)
    rhdf5::h5delete(dna_only, "/assays/protein_read_counts")
    expect_error(suppressMessages(read_tapestri_h5(dna_only, "a")), "The file has no proteins", fixed = TRUE)
    expect_no_error(suppressMessages(read_tapestri_h5(dna_only, "a", omic_type = "DNA")))
    unlink(c(text, other, dna_only))
})

test_that("the paths of an archive are checked before the matrices are written", {
    mae <- example_scigma_object()$mae
    expect_error(save_scigma_mae(mae, tempdir()), "not a directory")
    archive <- tempfile(fileext = ".zip")
    file.create(archive)
    for (dir in list(NULL, NA_character_, c("a", "b"), "", archive)) {
        expect_error(load_scigma_mae(archive, dir = dir), "`dir` must be the path of a directory", fixed = TRUE)
    }
    unlink(archive)
})

test_that("no argument of an exported function is left out of these tests", {
    # Checked above, or in the test file named here
    elsewhere <- list(
        filter_annotate_variants = c("variants", "annotation"), # test-filter_variants.R, test-workflow.R
        run_protein_umap = "dims",
        set_protein_gates = "gates",
        generate_protein_ridgeplot = "markers", # test-ridge_plot.R
        generate_multi_barplot_variant_genotype = c("cluster_subset", "cells"),
        summarise_genotype_origin = "clones",
        read_tapestri_h5 = c("filepath", "sample_name", "omic_type"),
        example_scigma_object = "refresh",
        save_scigma_mae = c("mae", "file"), load_scigma_mae = c("file", "dir") # test-mae_export.R
    )
    not_checked <- list(
        generate_protein_biplot = "title", # any label
        generate_cnv_heatmap_filtered = "show_origin", # no longer used
        run_app = names(formals(run_app)) # given to shiny::shinyApp()
    )
    tables <- c(dna_checks, protein_checks, multiomics_checks)
    for (name in exported_functions()) {
        covered <- c("obj", names(tables[[name]]), elsewhere[[name]], not_checked[[name]])
        expect_identical(setdiff(names(formals(name)), covered), character(0), info = name)
    }
})
