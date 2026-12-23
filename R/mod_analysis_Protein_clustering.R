# Protein tab: unsupervised clustering of the cells.

#' Cluster the cells and show the clusters on the UMAP
#'
#' @noRd
protein_clustering_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    # render UMAP with clustering
    observeEvent(
        {
            watch("umap_computed")
            input$find_clusters_btn
        },
        {
            clustering_resolution <- input$umap_clust_resolution
            req(input_accepted(check_number(clustering_resolution, "resolution")))
            # Compute umap
            if (is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                protein_default_umap(ScIGMA_data)
            }
            ScIGMA_data <- protein_cluster_cells(ScIGMA_data, clustering_resolution)

            umap_cluster <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
                as.data.frame()
            umap_cluster$cluster <- ScIGMA_data$seurat_object$seurat_clusters[rownames(
                umap_cluster
            )]

            # 2. Rendering
            output$umap_clustering_plot <- renderPlotly({
                w <- Waiter$new(
                    id = ns("umap_clustering_plot"),
                    html = spin_3(),
                    color = transparent(0.5)
                )
                w$show()

                p <- protein_umap_clusters_plot(umap_cluster)

                w$hide()
                return(p)
            })

            trigger("clusters_computed")
        },
        ignoreInit = TRUE
    )
}

#' UMAP with default parameters, when none was computed before the clustering
#'
#' @noRd
protein_default_umap <- function(ScIGMA_data) {
    message("UMAP is missing, computing default UMAP") # TODO: display notification

    fallback_seed <- scigma_seed()
    dims <- default_umap_dims(ScIGMA_data$seurat_object)
    ScIGMA_data$seurat_object <- RunUMAP(
        ScIGMA_data$seurat_object,
        dims = seq_len(dims),
        min.dist = 0.15,
        n.neighbors = 30,
        future.seed = TRUE,
        seed.use = fallback_seed
    )
    record_analysis_step(ScIGMA_data, "umap", list(
        function_called = "Seurat::RunUMAP (default UMAP made before the clustering)",
        dims = dims,
        n_neighbors = 30,
        min_dist = 0.15,
        seed = fallback_seed
    ))
}

#' Cluster the cells and record the step
#'
#' @return The ScIGMA object.
#' @noRd
protein_cluster_cells <- function(ScIGMA_data, clustering_resolution) {
    # 1. Clustering via API wrapper
    ScIGMA_data <- run_protein_clustering(
        obj = ScIGMA_data,
        resolution = clustering_resolution
    )
    record_analysis_step(ScIGMA_data, "clustering", list(
        function_called = "run_protein_clustering (Seurat::FindNeighbors then FindClusters)",
        resolution = clustering_resolution,
        seed = ScIGMA_data$seed_log[["Protein clustering"]],
        neighbours = "shared nearest-neighbour graph on every PC (Seurat defaults: k.param 20, prune.SNN 1/15)",
        algorithm = "Louvain (Seurat FindClusters algorithm 1)",
        n_clusters = length(unique(ScIGMA_data$seurat_object$seurat_clusters))
    ))

    ScIGMA_data
}

#' Interactive UMAP coloured by cluster
#'
#' @param umap_cluster Data frame: `umap_1`, `umap_2` and `cluster` of each cell.
#' @noRd
protein_umap_clusters_plot <- function(umap_cluster) {
    n_clusters <- length(unique(umap_cluster$cluster))
    pal <- viridis::viridis(n_clusters)

    plot_ly(
        data = umap_cluster,
        x = ~umap_1,
        y = ~umap_2,
        type = "scattergl",
        mode = "markers",
        color = ~cluster,
        colors = pal,
        marker = list(size = umap_point_size(5), opacity = 0.8)
    ) %>%
        layout(
            plot_bgcolor = "white",
            paper_bgcolor = "white",
            xaxis = list(visible = FALSE),
            yaxis = list(visible = FALSE),
            legend = list(
                title = list(
                    text = "<b>Cluster</b>",
                    font = list(
                        family = "Arial",
                        color = "black"
                    )
                ),
                font = list(
                    family = "Arial",
                    size = 12,
                    color = "black"
                )
            ),
            margin = list(l = 60, r = 30, b = 10, t = 30)
        ) %>%
        config(displaylogo = FALSE)
}
