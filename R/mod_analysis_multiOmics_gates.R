# Multi-omics tab, panel "scADT-seq Gating x SNV": the genotypes in a gate and the clones per gate.

#' Render the genotypes of the variants in the chosen gate
#' @noRd
multiomics_gate_variants_server <- function(input, output, session, ScIGMA_data) {
    output$biplot_dna_distribution_plot <- plotly::renderPlotly({
        watch("dna_clones_renamed")
        watch("compass_completed")
        watch("clusters_computed")

        shiny::req(input$selected_biplot_pop, ScIGMA_data$variants.filtered)

        selected_biplot_gate_name <- input$selected_biplot_pop
        cel_barcode <- multiomics_gate_cells(ScIGMA_data, selected_biplot_gate_name)

        use_compass <- isTRUE(input$use_compass_biplot)
        show_origin <- !isFALSE(input$show_origin_biplot)
        variant_ids <- rownames(ScIGMA_data$variants.filtered)

        bars <- genotype_bar_data(
            ScIGMA_data,
            variant_ids = variant_ids,
            cells = cel_barcode,
            use_compass = use_compass,
            show_origin = show_origin
        )
        shiny::validate(shiny::need(
            nrow(bars) > 0,
            "None of the cells of this population has a genotype."
        ))
        # The axis names the protein change when there is one
        bars$Variant <- paste(
            ifelse(is.na(bars$protein) | bars$protein == "NA", bars$gene, bars$protein),
            bars$cdna,
            sep = "<br>"
        )

        genotype_gate_bars_plotly(
            bars,
            caption = if (show_origin) {
                genotype_source_caption(
                    ScIGMA_data,
                    use_compass = use_compass,
                    cells = cel_barcode,
                    variants = variant_ids
                )
            }
        )
    })
}

#' Barcodes of the cells of a gate, given by its name
#' @noRd
multiomics_gate_cells <- function(ScIGMA_data, selected_biplot_gate_name) {
    selected_biplot_gate_ids_list <- vapply(ScIGMA_data$protein_gating_tree$meta_list, \(x){
        as.character(x$name)
    }, character(1))
    selected_biplot_gate_ids <- names(selected_biplot_gate_ids_list)[selected_biplot_gate_ids_list == selected_biplot_gate_name]

    assay_to_use <- ifelse("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]]), "normalized", "counts")

    assay_colnames <- SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], assay_to_use) |> colnames()
    assay_colnames[ScIGMA_data$protein_gating_tree$gates_list[[selected_biplot_gate_ids]]]
}

#' Render the clones per gate
#' @noRd
multiomics_gate_clones_server <- function(input, output, session, ScIGMA_data, prism_axis_style) {
    output$biplot_dna_clone_distribution_plot <- plotly::renderPlotly({
        watch("dna_clones_renamed")
        watch("compass_completed")
        watch("protein_normalized")

        shiny::req(ScIGMA_data$protein_gating_tree$gates_list)

        dna_clones_to_use <- select_dna_clones(ScIGMA_data, isTRUE(input$use_compass_biplot))
        shiny::req(dna_clones_to_use)

        restriction <- restrict_clones_by_native_support(
            ScIGMA_data, dna_clones_to_use, isTRUE(input$use_compass_biplot),
            native_pct_value(input$min_native_pct), "remove"
        )
        if (!is.null(native_support_message(restriction))) {
            shiny::validate(native_support_message(restriction))
        }
        dna_clones_to_use <- restriction$kept

        df_all <- multiomics_gate_clones_data(ScIGMA_data, dna_clones_to_use, restriction)

        use_compass <- isTRUE(input$use_compass_biplot)
        show_origin <- !isFALSE(input$show_origin_biplot)
        clone_labels <- clone_support_labels(ScIGMA_data, dna_clones_to_use, use_compass, show_origin)
        caption <- clone_figure_caption(ScIGMA_data, use_compass, NULL, show_origin, restriction)
        df_all$Clone <- ifelse(df_all$Clone %in% names(clone_labels), clone_labels[df_all$Clone], df_all$Clone)

        # Reorder Gate based on original tree order
        gate_levels <- vapply(ScIGMA_data$protein_gating_tree$meta_list, \(x) as.character(x$name), character(1))
        df_all$Gate <- factor(df_all$Gate, levels = unique(gate_levels))

        if (!is.null(input$selected_gates_multiomics) && length(input$selected_gates_multiomics) > 0) {
            df_all <- df_all |> dplyr::filter(as.character(Gate) %in% input$selected_gates_multiomics)
            df_all$Gate <- droplevels(df_all$Gate)
        }

        df_summarized <- multiomics_gate_clones_summary(df_all)

        clone_distribution_barplot(df_summarized, "Gate", prism_axis_style, caption, tick_angle = 45)
    })
}

#' Clone of each cell of each gate
#'
#' @param restriction Output of `restrict_clones_by_native_support()`.
#' @return A data frame (`Gate`, `Clone`), one row per cell and gate.
#' @noRd
multiomics_gate_clones_data <- function(ScIGMA_data, dna_clones_to_use, restriction) {
    assay_to_use <- ifelse("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]]), "normalized", "counts")
    assay_colnames <- SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], assay_to_use) |> colnames()

    df_list <- list()
    for (gate_id in names(ScIGMA_data$protein_gating_tree$gates_list)) {
        gate_name <- ScIGMA_data$protein_gating_tree$meta_list[[gate_id]]$name
        cel_indices <- ScIGMA_data$protein_gating_tree$gates_list[[gate_id]]
        cel_barcodes <- setdiff(assay_colnames[cel_indices], restriction$below) # not the cells left out

        clones_in_gate <- dna_clones_to_use[cel_barcodes]
        df_list[[gate_id]] <- data.frame(
            Gate = gate_name,
            Clone = clones_in_gate
        )
    }
    df_all <- do.call(rbind, df_list)
    df_all$Clone <- as.character(df_all$Clone)
    df_all$Clone[is.na(df_all$Clone)] <- "Missing"
    df_all
}

#' Count and percentage of each clone in each gate
#' @noRd
multiomics_gate_clones_summary <- function(df_all) {
    df_all |>
        dplyr::group_by(Gate, Clone) |>
        dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
        dplyr::group_by(Gate) |>
        dplyr::mutate(
            Total = sum(Count),
            Percentage = (Count / Total) * 100
        ) |>
        dplyr::ungroup()
}
