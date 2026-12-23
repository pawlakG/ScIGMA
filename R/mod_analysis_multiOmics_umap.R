# Multi-omics tab, panel "Protein UMAP x SNV": the clones and the genotypes of a variant on the protein UMAP.

#' Render the clones on the protein UMAP
#' @noRd
multiomics_umap_clones_server <- function(input, output, session, ScIGMA_data, prism_axis_style) {
    ns <- session$ns

    output$ptnUMAP_DNA_acc_dnaClones_plot <- plotly::renderPlotly({
        watch("umap_computed")
        watch("dna_clones_renamed")
        watch("compass_completed")

        w <- waiter::Waiter$new(id = ns("ptnUMAP_DNA_acc_dnaClones_plot"), html = waiter::spin_3(), color = waiter::transparent(0.5))
        w$show()

        # FIX: Use isTRUE to prevent crashes if input is NULL during UI rebuild
        use_compass <- isTRUE(input$ptnUMAP_DNA_acc_gtMtx_choice)

        if (use_compass && !has_compass(ScIGMA_data)) {
            shiny::showNotification("COMPASS not run. Displaying raw clones.", type = "warning")
        }
        dna_clones_to_use <- select_dna_clones(ScIGMA_data, use_compass)

        shiny::req(dna_clones_to_use)

        show_origin <- !isFALSE(input$show_origin_clones)
        below_threshold <- native_mode_value(input$below_native)
        restriction <- restrict_clones_by_native_support(
            ScIGMA_data, dna_clones_to_use, use_compass,
            native_pct_value(input$min_native_pct), below_threshold
        )
        if (!is.null(native_support_message(restriction))) {
            shiny::validate(native_support_message(restriction))
        }
        clone_labels <- clone_support_labels(ScIGMA_data, restriction$kept, use_compass, show_origin)

        caption <- clone_figure_caption(ScIGMA_data, use_compass, NULL, show_origin, restriction)
        p <- multiomics_umap_clones_plotly(
            ScIGMA_data, restriction, below_threshold, clone_labels, caption, prism_axis_style
        )

        w$hide()
        return(p)
    })
}

#' Plotly UMAP of the clones, the cells below the threshold of native support greyed or left out
#'
#' @param restriction Output of `restrict_clones_by_native_support()`.
#' @param below_threshold "grey" or "remove", see `native_mode_value()`.
#' @param clone_labels Named vector of labels, see `clone_support_labels()`.
#' @noRd
multiomics_umap_clones_plotly <- function(
    ScIGMA_data,
    restriction,
    below_threshold,
    clone_labels,
    caption,
    prism_axis_style
) {
    ptnUmap_dna_df <- as.data.frame(ScIGMA_data$seurat_object@reductions$umap@cell.embeddings)
    if (restriction$active && identical(below_threshold, "remove")) {
        ptnUmap_dna_df <- ptnUmap_dna_df[!rownames(ptnUmap_dna_df) %in% restriction$below, , drop = FALSE]
    }
    ptnUmap_dna_df$dna_clones <- as.character(restriction$clones[rownames(ptnUmap_dna_df)])
    ptnUmap_dna_df$dna_clones[is.na(ptnUmap_dna_df$dna_clones)] <- "Missing"
    greyed <- ptnUmap_dna_df$dna_clones == below_native_level
    ptnUmap_dna_df$dna_clones <- ifelse(
        ptnUmap_dna_df$dna_clones %in% names(clone_labels),
        clone_labels[ptnUmap_dna_df$dna_clones],
        ptnUmap_dna_df$dna_clones
    )
    grey_label <- if (restriction$active) native_threshold_label(restriction) else below_native_level
    ptnUmap_dna_df$dna_clones[greyed] <- grey_label

    plot_ly(
        data = ptnUmap_dna_df,
        x = ~umap_1, y = ~umap_2,
        type = "scattergl", mode = "markers",
        color = ~dna_clones,
        # R6 palette utilization
        colors = clone_colour_values(
            ScIGMA_data$dna_clone_colors, clone_labels,
            unique(ptnUmap_dna_df$dna_clones),
            if (any(greyed)) grey_label
        ),
        marker = list(size = umap_point_size(5), opacity = 0.8),
        text = ~ paste("<b>DNA clones</b>:", dna_clones),
        hoverinfo = "text"
    ) %>%
        layout(
            xaxis = c(list(title = "<b>UMAP 1</b>"), prism_axis_style),
            yaxis = c(list(title = "<b>UMAP 2</b>"), prism_axis_style),
            title = genotype_figure_title(if (!is.null(caption)) gsub("\n", "<br>", caption, fixed = TRUE)),
            legend = list(title = list(text = "<b>Clones</b>"))
        ) %>%
        config(displaylogo = FALSE)
}

#' Update the choice of the variant when a file is loaded or the clones are renamed
#' @noRd
multiomics_variant_picker_server <- function(input, output, session, ScIGMA_data) {
    observeEvent(
        {
            watch("dataLoaded")
            watch("dna_clones_renamed")
        },
        {
            shiny::req(ScIGMA_data$mae)
            # available_variants <- rownames(ScIGMA_data$mae[["dna_variants"]])
            available_variants <- ScIGMA_data$variants.filtered$label
            shinyWidgets::updatePickerInput(
                session = session,
                inputId = "selected_variant",
                choices = available_variants
            )
        },
        ignoreInit = TRUE
    )
}

#' Render the genotypes of the chosen variant on the protein UMAP
#' @noRd
multiomics_umap_variants_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    output$ptnUMAP_DNA_acc_dnaVariants_plot <- plotly::renderPlotly({
        watch("umap_computed")
        watch("dna_clones_renamed")
        watch("compass_completed")

        w <- waiter::Waiter$new(id = ns("ptnUMAP_DNA_acc_dnaVariants_plot"), html = waiter::spin_3(), color = waiter::transparent(0.5))
        w$show()

        shiny::req("DNA Variants" %in% input$ptnUMAP_DNA_acc)
        shiny::req(ScIGMA_data$seurat_object, input$selected_variant)

        # FIX: Ensure targeted variant still exists after filtering
        shiny::req(input$selected_variant %in% ScIGMA_data$variants.filtered$label)

        tmp_selected_variant <- rownames(ScIGMA_data$variants.filtered)[ScIGMA_data$variants.filtered$label == input$selected_variant]
        use_compass <- isTRUE(input$use_compass_variant)
        show_origin <- !isFALSE(input$show_origin_variant)

        plot_df <- genotype_umap_data(
            ScIGMA_data,
            variant_id = tmp_selected_variant,
            use_compass = use_compass,
            show_origin = show_origin
        )
        p <- genotype_umap_plotly(
            plot_df,
            caption = if (show_origin) {
                genotype_source_caption(
                    ScIGMA_data,
                    use_compass = use_compass,
                    cells = plot_df$Barcode,
                    variants = tmp_selected_variant
                )
            }
        )

        w$hide()
        return(p)
    })
}
