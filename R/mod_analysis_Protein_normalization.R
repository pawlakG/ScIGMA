# Protein tab: normalization of the proteins and PCA.

#' Run the normalization, then reset what depended on the former one
#'
#' @param r_state `reactiveValues` of the gates, reset to the root.
#' @param open_abundance `reactiveVal` set to `TRUE` when the run is over.
#' @noRd
protein_normalization_server <- function(input, output, session, ScIGMA_data, r_state, open_abundance) {
    observeEvent(input$protein_preprocess_run, {
        req(ScIGMA_data$mae)

        prot_norm_method <- input$protein_preprocess_normMethod
        asinh_cofactor <- input$protein_preprocess_asinhCofactor
        req(prot_norm_method)

        w <- Waiter$new(
            html = step_progress_html(0L, protein_pca_steps, "Starting"),
            color = "rgba(255, 255, 255, 0.5)"
        )

        result <- protein_normalization_run(w, ScIGMA_data, prot_norm_method, asinh_cofactor)
        req(!is.null(result))

        ScIGMA_data$seurat_object <- result$seurat
        protein_normalization_record(ScIGMA_data, result, prot_norm_method, asinh_cofactor)

        if (!is.null(ScIGMA_data$seurat_object@reductions$umap)) {
            ScIGMA_data$seurat_object@reductions$umap <- NULL
        }

        protein_normalization_reset_gates(ScIGMA_data, r_state)

        # What was done (the method actually applied, cells left out) and where
        # to see it: the abundance panel is open in the rebuilt interface
        run_summary <- protein_run_summary(
            ScIGMA_data,
            prot_norm_method,
            result$seurat,
            result$seconds
        )
        shiny::showNotification(
            run_summary$text,
            type = if (run_summary$fallback) "warning" else "message",
            duration = if (run_summary$fallback) 15 else 8
        )

        open_abundance(TRUE)
        trigger("protein_normalized")
        trigger("umap_computed")
    })
}

#' Normalize the proteins and run the PCA behind the waiter
#'
#' @param w `waiter::Waiter` that shows the progress.
#' @return List of the Seurat object and the duration in seconds, or `NULL` after a failure.
#' @noRd
protein_normalization_run <- function(w, ScIGMA_data, prot_norm_method, asinh_cofactor) {
    # The waiter says which step runs; a failure is reported in a
    # notification instead of ending the session
    scigma_run_step(w, "Protein normalization", {
        message("Preprocessing protein data ...")
        started <- Sys.time()

        safe_rownames <- sanitize_protein_markers(rownames(ScIGMA_data$mae[[
            "proteins"
        ]]))
        rownames(ScIGMA_data$mae[["proteins"]]) <- safe_rownames

        seurat <- protein_run_pca(
            ScIGMA_data,
            norm_method = prot_norm_method,
            asinh_cofactor = ifelse(
                is.null(asinh_cofactor),
                5,
                asinh_cofactor
            ),
            progress = function(step, n_steps, label) {
                w$update(html = step_progress_html(step, n_steps, label))
            }
        )
        list(
            seurat = seurat,
            seconds = as.numeric(difftime(
                Sys.time(),
                started,
                units = "secs"
            ))
        )
    })
}

#' Record the normalization for the reproducibility archive
#'
#' @param result What `protein_normalization_run()` returned.
#' @noRd
protein_normalization_record <- function(ScIGMA_data, result, prot_norm_method, asinh_cofactor) {
    pca <- result$seurat@reductions$pca
    record_analysis_step(ScIGMA_data, "protein_normalization", list(
        function_called = "protein_run_pca",
        method_requested = prot_norm_method,
        method_used = S4Vectors::metadata(ScIGMA_data$mae)$protein_normalize_method,
        asinh_cofactor = if (identical(tolower(prot_norm_method), "asinh")) ifelse(is.null(asinh_cofactor), 5, asinh_cofactor) else NULL,
        seed = ScIGMA_data$seed_log[["Protein PCA"]],
        pca = "exact SVD (Seurat::RunPCA approx = FALSE, center = FALSE) of the scaled markers",
        n_pcs = if (is.null(pca)) NULL else ncol(pca@cell.embeddings),
        n_cells = ncol(result$seurat),
        markers = as.list(rownames(result$seurat))
    ))
}

#' Back to the root gate, with the cells of the normalized object
#'
#' @noRd
protein_normalization_reset_gates <- function(ScIGMA_data, r_state) {
    n_cells_current <- ncol(SummarizedExperiment::assay(
        ScIGMA_data$mae[["proteins"]],
        ifelse(
            "normalized" %in%
                SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                    "proteins"
                ]]),
            "normalized",
            "counts"
        )
    ))

    # Reset local state
    r_state$subsets <- list(root = seq_len(n_cells_current))
    r_state$subset_meta <- list(
        root = list(name = "All", parent = NA, depth = 0)
    )
    r_state$current_view <- "root"
    r_state$temp_selection <- NULL
}
