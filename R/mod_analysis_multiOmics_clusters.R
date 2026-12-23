# Multi-omics tab, panel "UMAP Unsupervised Clusters x SNV": the clones and the genotypes per protein cluster.

#' Render the clones per protein cluster
#' @noRd
multiomics_cluster_clones_server <- function(input, output, session, ScIGMA_data, prism_axis_style) {
    output$plot_clust_clones <- plotly::renderPlotly({
        watch("dna_clones_renamed")
        watch("compass_completed")
        watch("clusters_computed")

        shiny::req(ScIGMA_data$seurat_object)

        if (isTRUE(input$clusterPtn_DNA_compass_choice) && !has_compass(ScIGMA_data)) {
            shiny::showNotification("COMPASS not run. Displaying raw clones.", type = "warning")
        }
        dna_clones_to_use <- select_dna_clones(ScIGMA_data, isTRUE(input$clusterPtn_DNA_compass_choice))

        shiny::req(dna_clones_to_use)

        restriction <- restrict_clones_by_native_support(
            ScIGMA_data, dna_clones_to_use, isTRUE(input$clusterPtn_DNA_compass_choice),
            native_pct_value(input$min_native_pct), "remove"
        )
        if (!is.null(native_support_message(restriction))) {
            shiny::validate(native_support_message(restriction))
        }
        dna_clones_to_use <- restriction$kept

        dna_clones_clusters_df <- multiomics_cluster_clones_data(ScIGMA_data, dna_clones_to_use, restriction)

        use_compass <- isTRUE(input$clusterPtn_DNA_compass_choice)
        show_origin <- !isFALSE(input$show_origin_cluster)
        clone_labels <- clone_support_labels(ScIGMA_data, dna_clones_to_use, use_compass, show_origin)
        caption <- clone_figure_caption(ScIGMA_data, use_compass, NULL, show_origin, restriction)
        dna_clones_clusters_df$Clone <- as.character(dna_clones_clusters_df$Clone)
        dna_clones_clusters_df$Clone <- ifelse(
            dna_clones_clusters_df$Clone %in% names(clone_labels),
            clone_labels[dna_clones_clusters_df$Clone],
            dna_clones_clusters_df$Clone
        )

        if (!is.null(input$selected_clusters_multiomics) && length(input$selected_clusters_multiomics) > 0) {
            dna_clones_clusters_df <- dna_clones_clusters_df |> dplyr::filter(as.character(Cluster) %in% input$selected_clusters_multiomics)
            dna_clones_clusters_df$Cluster <- droplevels(dna_clones_clusters_df$Cluster)
        }

        dna_clones_clusters_df_summarized <- multiomics_cluster_clones_summary(dna_clones_clusters_df)

        clone_distribution_barplot(dna_clones_clusters_df_summarized, "Cluster", prism_axis_style, caption)
    })
}

#' Clone and protein cluster of each cell
#'
#' @param restriction Output of `restrict_clones_by_native_support()`.
#' @return A data frame (`Barcode`, `Clone`, `Cluster`), one row per cell.
#' @noRd
multiomics_cluster_clones_data <- function(ScIGMA_data, dna_clones_to_use, restriction) {
    cell_barcodes <- SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], "normalized") |>
        colnames()
    cell_barcodes <- setdiff(cell_barcodes, restriction$below) # not the cells left out

    dna_clones_clusters_df <- data.frame(
        "Barcode" = cell_barcodes,
        "Clone" = dna_clones_to_use[cell_barcodes],
        "Cluster" = ScIGMA_data$seurat_object$seurat_clusters[cell_barcodes]
    )

    dna_clones_clusters_df$Clone <- forcats::fct_na_value_to_level(dna_clones_clusters_df$Clone, level = "Missing")
    dna_clones_clusters_df
}

#' Count and percentage of each clone in each protein cluster
#' @noRd
multiomics_cluster_clones_summary <- function(dna_clones_clusters_df) {
    dna_clones_clusters_df |>
        dplyr::group_by(Clone, Cluster) |>
        dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
        dplyr::group_by(Cluster) |>
        dplyr::mutate(
            Total_In_Variant = sum(Count),
            Percentage = (Count / Total_In_Variant) * 100
        ) |>
        dplyr::ungroup()
}

#' Render the genotypes of the variants per protein cluster
#' @noRd
multiomics_cluster_variants_server <- function(input, output, session, ScIGMA_data) {
    output$plot_clust_variants <- plotly::renderPlotly({
        watch("dna_clones_renamed")
        watch("compass_completed")
        watch("clusters_computed")

        shiny::req(ScIGMA_data$seurat_object, ScIGMA_data$variants.filtered)

        assay_to_use <- ifelse(
            "normalized" %in% SummarizedExperiment::assayNames(
                ScIGMA_data$mae[["proteins"]]
            ),
            "normalized",
            "counts"
        )
        assay_colnames <- SummarizedExperiment::assay(
            ScIGMA_data$mae[["proteins"]],
            assay_to_use
        ) |> colnames()

        selected_clusters <- input$selected_clusters_multiomics
        variant_ids <- rownames(ScIGMA_data$variants.filtered)
        use_compass <- isTRUE(input$clusterPtn_DNA_compass_choice)
        if (use_compass && has_compass(ScIGMA_data)) {
            # A row clicked in the table of the DNA tab after the run has no COMPASS genotype
            variant_ids <- intersect(variant_ids, S4Vectors::metadata(ScIGMA_data$mae)$compass$target_variants)
            shiny::req(length(variant_ids) > 0L)
        }
        generate_multi_barplot_variant_genotype(
            ScIGMA_data,
            variant_ids = variant_ids,
            use_compass = use_compass,
            show_origin = !isFALSE(input$show_origin_cluster),
            cluster_subset = if (length(selected_clusters) > 0) selected_clusters,
            cells = assay_colnames
        )
    })
}
