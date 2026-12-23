# Protein tab: the UMAP of the proteins, its quality and its downloads.

#' Default UMAP parameters when the normalization method changes
#'
#' @noRd
protein_umap_controls_server <- function(input, output, session, ScIGMA_data) {
    # Reset UMAP UI when normalization method changes
    observeEvent(
        input$protein_preprocess_normMethod,
        {
            req(ScIGMA_data$mae[["proteins"]])
            shinyWidgets::updatePickerInput(
                session = session,
                inputId = "umap_features",
                selected = rownames(ScIGMA_data$mae[["proteins"]])
            )
            updateNumericInput(session, "n_neighbors", value = 15)
            updateNumericInput(session, "min_dist", value = 0.2)
        },
        ignoreInit = TRUE
    )
}

#' Compute the UMAP with the parameters of the interface
#'
#' @noRd
protein_umap_run_server <- function(input, output, session, ScIGMA_data) {
    # 5. UMAP Calculation

    observeEvent(input$run_umap_btn, {
        gargoyle::trigger("launch_umap")
    })

    observe({
        watch("launch_umap")

        w <- waiter::Waiter$new(
            html = waiter::spin_loaders(1, color = "black"),
            color = "rgba(255, 255, 255, 0.5)"
        )
        w$show()

        n_neighbors <- isolate(input$n_neighbors)
        min_dist <- isolate(input$min_dist)

        umap_features <- isolate(input$umap_features)

        req(ScIGMA_data$mae[["proteins"]])

        if (is.null(umap_features) || length(umap_features) < 3) {
            shiny::showNotification(
                "Please select at least 3 protein markers to build a UMAP model.",
                type = "error"
            )
            w$hide()
            return()
        }

        accepted <- input_accepted({
            check_number(n_neighbors, "n_neighbors", min = 2, max = ncol(ScIGMA_data$seurat_object))
            check_number(min_dist, "min_dist")
        })
        if (accepted) {
            protein_umap_compute(ScIGMA_data, umap_features, n_neighbors, min_dist)
        }
        w$hide()
        req(accepted)
        gargoyle::trigger("umap_computed")
        message("UMAP computation and evaluations finished.")
    }) |>
        shiny::bindEvent(input$run_umap_btn)
}

#' Compute, score and record the UMAP
#'
#' @noRd
protein_umap_compute <- function(ScIGMA_data, umap_features, n_neighbors, min_dist) {
    message("Computing UMAP...")

    umap_seed <- scigma_seed()
    scigma_log_seed("UMAP", umap_seed, ScIGMA_data)
    ScIGMA_data$seurat_object <- Seurat::RunUMAP(
        ScIGMA_data$seurat_object,
        features = umap_features,
        min.dist = min_dist,
        n.neighbors = n_neighbors,
        seed.use = umap_seed
    )

    protein_umap_score(ScIGMA_data, umap_features, n_neighbors)

    record_analysis_step(ScIGMA_data, "umap", list(
        function_called = "Seurat::RunUMAP",
        features = as.list(umap_features),
        n_neighbors = n_neighbors,
        min_dist = min_dist,
        seed = umap_seed,
        other_arguments = "Seurat defaults (metric cosine, umap.method uwot)",
        quality = ScIGMA_data$umaps$metrics
    ))
}

#' Quality of the UMAP against the abundances it was computed from, stored in the object
#'
#' @noRd
protein_umap_score <- function(ScIGMA_data, umap_features, n_neighbors) {
    message(
        "Computing rigorous UMAP metrics against raw normalized data..."
    )

    assay_to_use <- ifelse(
        "normalized" %in%
            SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                "proteins"
            ]]),
        "normalized",
        "counts"
    )

    true_ground_truth_mat <- t(SummarizedExperiment::assay(
        ScIGMA_data$mae[["proteins"]],
        assay_to_use
    )[umap_features, , drop = FALSE])
    umap_mat <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings

    # Compute metrics triplet
    metrics <- compute_umap_metrics(
        high_dim_mat = true_ground_truth_mat,
        low_dim_mat = umap_mat,
        k = n_neighbors
    )

    ScIGMA_data$umaps$metrics <- list(
        trustworthiness = round(metrics$trustworthiness * 100, 1),
        continuity = round(metrics$continuity * 100, 1),
        spearman = round(metrics$global_spearman, 3)
    )
}

#' Quality panel of the UMAP
#'
#' @noRd
protein_umap_quality_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    # Render dynamic score panel (Radar Plot)
    output$umap_evaluation_panel <- renderUI({
        watch("umap_computed")
        req(ScIGMA_data$umaps$metrics)

        div(
            style = "margin-top: 15px; padding: 5px; background-color: #f8f9fa; border-radius: 5px; border: 1px solid #dee2e6;",
            plotlyOutput(ns("umap_radar_plot"), height = "280px")
        )
    })

    output$umap_radar_plot <- renderPlotly({
        watch("umap_computed")
        req(ScIGMA_data$umaps$metrics)

        metrics <- ScIGMA_data$umaps$metrics

        spearman_scaled <- max(0, metrics$spearman * 100)

        r_values <- c(
            metrics$trustworthiness,
            metrics$continuity,
            spearman_scaled,
            metrics$trustworthiness
        )

        theta_labels <- c(
            "<b>Local</b><br>(Trustworthiness)",
            "<b>Structure</b><br>(Continuity)",
            "<b>Global</b><br>(Topology)",
            "<b>Local</b><br>(Trustworthiness)"
        )

        protein_umap_radar_plot(r_values, theta_labels)
    })
}

#' Radar plot of the quality metrics
#'
#' @param r_values,theta_labels Values (0 to 100) and labels of the axes, the first one repeated last.
#' @noRd
protein_umap_radar_plot <- function(r_values, theta_labels) {
    plot_ly(
        type = "scatterpolar",
        r = r_values,
        theta = theta_labels,
        fill = "toself",
        fillcolor = "rgba(41, 128, 185, 0.3)",
        line = list(color = "#2c3e50", width = 2),
        marker = list(color = "#e74c3c", size = 6)
    ) %>%
        layout(
            polar = list(
                radialaxis = list(
                    visible = TRUE,
                    range = c(0, 100),
                    tickfont = list(
                        family = "Arial",
                        size = 10,
                        color = "black"
                    ),
                    gridcolor = "#e0e0e0",
                    linecolor = "black"
                ),
                angularaxis = list(
                    tickfont = list(
                        family = "Arial",
                        size = 11,
                        color = "black"
                    ),
                    linecolor = "black"
                )
            ),
            margin = list(t = 40, b = 20, l = 40, r = 40),
            paper_bgcolor = "rgba(0,0,0,0)", # Fond transparent
            plot_bgcolor = "rgba(0,0,0,0)",
            showlegend = FALSE,
            title = list(
                text = "<b>Model Fidelity (%)</b>",
                font = list(
                    family = "Arial",
                    size = 14,
                    color = "black"
                ),
                y = 0.95
            )
        ) %>%
        config(displaylogo = FALSE, displayModeBar = FALSE)
}

#' UMAP without clusters: the figure to download and the interactive one
#'
#' @noRd
protein_umap_figure_server <- function(input, output, session, ScIGMA_data) {
    # render UMAP without clustering
    observeEvent(
        {
            watch("umap_computed")
        },
        {
            req(ScIGMA_data$seurat_object)
            req("umap" %in% names(ScIGMA_data$seurat_object@reductions))
            umap_cluster <- protein_umap_hover_data(ScIGMA_data)

            ScIGMA_data$umaps$umap_protein_general <- umap_cluster |>
                ggplot(aes(x = umap_1, y = umap_2)) +
                geom_point(size = umap_point_size(1.5), color = "#2c3e50", alpha = 0.8) +
                xlab("UMAP 1") +
                ylab("UMAP 2") +
                ggprism::theme_prism(base_size = 14, base_fontface = "bold")

            # Interactive version (Plotly)
            output$umap_plot_build <- renderPlotly({
                p <- plot_ly(
                    data = umap_cluster,
                    x = ~umap_1,
                    y = ~umap_2,
                    type = "scattergl",
                    mode = "markers",
                    text = ~hover_info,
                    hoverinfo = "text",
                    marker = list(
                        size = umap_point_size(5),
                        opacity = 0.8,
                        color = "#2c3e50"
                    )
                ) %>%
                    layout(
                        plot_bgcolor = "white",
                        paper_bgcolor = "white",
                        xaxis = list(visible = FALSE),
                        yaxis = list(visible = FALSE),
                        margin = list(l = 60, r = 30, b = 10, t = 30)
                    ) %>%
                    config(displaylogo = FALSE)
                return(p)
            })
        },
        ignoreInit = TRUE
    )
}

#' Coordinates of the cells on the UMAP, with their three most abundant proteins as hover text
#'
#' @noRd
protein_umap_hover_data <- function(ScIGMA_data) {
    umap_cluster <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
        as.data.frame()
    umap_cluster$barcode <- rownames(umap_cluster)

    assay_to_use <- ifelse(
        "normalized" %in%
            SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                "proteins"
            ]]),
        "normalized",
        "counts"
    )

    mat <- t(SummarizedExperiment::assay(
        ScIGMA_data$mae[["proteins"]],
        assay_to_use
    ))
    mat <- mat[umap_cluster$barcode, , drop = FALSE]

    ptn_names <- colnames(mat)
    n_top <- min(3, ncol(mat))

    top_strings <- apply(mat, 1, function(x) {
        idx <- order(x, decreasing = TRUE)[seq_len(n_top)]
        paste(
            paste0(
                "<b>",
                seq_len(n_top),
                ". ",
                ptn_names[idx],
                "</b>: ",
                round(x[idx], 2)
            ),
            collapse = "<br>"
        )
    })

    umap_cluster$hover_info <- paste0(
        "<b>--- Top Expression ---</b><br>",
        top_strings
    )

    umap_cluster
}

#' Downloads of the UMAP and of the UMAPs of the markers
#'
#' @noRd
protein_umap_downloads_server <- function(input, output, session, ScIGMA_data) {
    # Download primary UMAP
    output$protein_umap_download_bttn <- downloadHandler(
        filename = function() {
            "protein_umap.png"
        },
        content = function(file) {
            ggsave(
                file,
                ScIGMA_data$umaps$umap_protein_general,
                units = "in",
                width = 12,
                height = 10,
                dpi = 300,
                bg = "transparent"
            )
        }
    )

    # Download markers UMAPs
    output$protein_umap_markers_download_bttn <- downloadHandler(
        filename = function() {
            "protein_umap_markers.png"
        },
        content = function(file) {
            ggsave(
                file,
                ScIGMA_data$umaps$umap_protein_markers,
                units = "in",
                width = 12,
                height = 10,
                dpi = 300,
                bg = "transparent"
            )
        }
    )
}
