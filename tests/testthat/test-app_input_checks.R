# Values that the interface can send although the functions refuse them: the application says so, and goes on.

module_flags <- c(
    "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
    "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
)

test_that("wrong parameters of the UMAP and of the clustering give a message and keep the session", {
    obj <- example_scigma_object()$clone()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    embedding <- obj$seurat_object@reductions$umap@cell.embeddings
    clusters <- obj$seurat_object$seurat_clusters
    notes <- character()
    local_mocked_bindings(
        showNotification = function(ui, ...) {
            notes <<- c(notes, as.character(ui))
            invisible(NULL)
        },
        .package = "shiny"
    )
    last_note <- function() utils::tail(notes, 1L)
    suppressWarnings(suppressMessages(shiny::testServer(
        mod_analysis_Protein_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(module_flags))
            session$flushReact()
            clicks <- 0
            for (resolution in list(-0.5, NA_real_)) {
                clicks <- clicks + 1
                session$setInputs(umap_clust_resolution = resolution, find_clusters_btn = clicks)
                expect_false(session$isClosed())
                expect_length(notes, clicks)
                expect_match(last_note(), "`resolution` must be a single number", fixed = TRUE)
            }
            session$setInputs(umap_features = c("CD19", "CD33", "CD34"), n_neighbors = 15, min_dist = -0.1)
            session$setInputs(run_umap_btn = 1)
            expect_match(last_note(), "`min_dist` must be a single number", fixed = TRUE)
            session$setInputs(min_dist = 0.2, n_neighbors = 1e6)
            session$setInputs(run_umap_btn = 2)
            expect_match(last_note(), "`n_neighbors` must be a single number", fixed = TRUE)
            expect_false(session$isClosed())
        }
    )))
    expect_identical(obj$seurat_object@reductions$umap@cell.embeddings, embedding)
    expect_identical(obj$seurat_object$seurat_clusters, clusters)
    expect_null(obj$analysis_params$umap)
})

test_that("a variant added after the COMPASS run does not replace the figure of the clusters by an error", {
    obj <- example_scigma_object()$clone()
    rows <- as.data.frame(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))
    added <- setdiff(rownames(rows), rownames(obj$variants.filtered))[1]
    selected <- rows[c(rownames(obj$variants.filtered), added), ]
    selected$label <- paste(selected$protein, selected$cdna, sep = " / ")
    obj$variants.filtered <- selected
    suppressWarnings(suppressMessages(shiny::testServer(
        mod_analysis_multiomics_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(module_flags))
            session$setInputs(clusterPtn_DNA_compass_choice = TRUE, show_origin_cluster = TRUE)
            expect_no_error(output$plot_clust_variants)
            session$setInputs(clusterPtn_DNA_compass_choice = FALSE)
            expect_no_error(output$plot_clust_variants)
        }
    )))
})
