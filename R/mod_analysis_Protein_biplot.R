# Protein tab: the biplot on which the gates are drawn.

#' Container of the biplot, and the clones offered for its colours
#'
#' @noRd
protein_biplot_controls_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    # 2. Bi-plot Rendering (Optimized)

    # Container output to ensure correct sizing
    output$biplot_container <- renderUI({
        plotlyOutput(ns("biplot"), height = "600px")
    })

    shiny::observeEvent(
        list(
            watch("dnaVariant_selected"),
            watch("dna_clones_renamed"),
            watch("compass_completed")
        ),
        {
            shiny::req(ScIGMA_data$dna.clones)

            current_clones <- unique(as.character(ScIGMA_data$dna.clones))

            current_clones <- setdiff(
                current_clones,
                c("Missing", "Missing/ADO", "small", "NA", "Unknown")
            )

            # 3. Clean sorting
            current_clones <- sort(current_clones)

            shiny::updateSelectInput(
                session = session,
                inputId = "color_genotype",
                choices = c("None", current_clones)
            )
        },
        ignoreInit = TRUE
    )
}

#' Biplot of two markers for the cells of the current gate
#'
#' @param r_state `reactiveValues` of the gates.
#' @noRd
protein_biplot_server <- function(input, output, session, ScIGMA_data, r_state) {
    ns <- session$ns

    # Plotly "Prism-like" theme specification
    prism_axis_style <- list(
        titlefont = list(size = 16, color = "black", family = "Arial"),
        tickfont = list(size = 14, color = "black", family = "Arial"),
        showline = TRUE,
        linewidth = 2,
        linecolor = "black",
        mirror = FALSE,
        ticks = "outside",
        tickwidth = 2,
        ticklen = 6,
        tickcolor = "black",
        showgrid = FALSE,
        zeroline = FALSE
    )

    output$biplot <- renderPlotly({
        req(input$xvar, input$yvar, r_state$current_view)

        current_indices <- r_state$subsets[[r_state$current_view]]
        plot_df <- protein_biplot_data(input, ScIGMA_data, current_indices)

        color_formula <- NULL
        color_palette <- NULL
        marker_config <- list(size = 5, opacity = 0.8, color = "#2c3e50")
        threshold_note <- NULL

        if (
            !is.null(input$color_genotype) && input$color_genotype != "None"
        ) {
            coloured <- protein_biplot_clones(input, ScIGMA_data, plot_df)
            plot_df <- coloured$plot_df
            color_formula <- ~Genotype
            color_palette <- coloured$color_palette
            threshold_note <- coloured$threshold_note
            marker_config <- list(size = 5)
        }

        protein_biplot_figure(
            input, r_state, ns, plot_df,
            color_formula, color_palette, marker_config, threshold_note, prism_axis_style
        )
    })
}

#' Abundance of the two markers in the cells of the gate
#'
#' @param current_indices Integer. Columns of the protein assay: the cells of the gate.
#' @noRd
protein_biplot_data <- function(input, ScIGMA_data, current_indices) {
    assay_to_use <- ifelse(
        "normalized" %in%
            SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                "proteins"
            ]]),
        "normalized",
        "counts"
    )

    raw_x <- SummarizedExperiment::assay(
        ScIGMA_data$mae[["proteins"]],
        assay_to_use
    )[input$xvar, current_indices]
    raw_y <- SummarizedExperiment::assay(
        ScIGMA_data$mae[["proteins"]],
        assay_to_use
    )[input$yvar, current_indices]

    plot_df <- data.frame(
        x = raw_x,
        y = raw_y,
        custom_id = current_indices
    )

    if (input$logx) {
        plot_df$x <- signed_log1p(plot_df$x)
    }
    if (input$logy) {
        plot_df$y <- signed_log1p(plot_df$y)
    }

    plot_df
}

#' Clone of each cell of the biplot, restricted to the native support asked for
#'
#' @return What `protein_biplot_clone_layers()` returns.
#' @noRd
protein_biplot_clones <- function(input, ScIGMA_data, plot_df) {
    below_threshold <- native_mode_value(input$biplot_below_native)
    restriction <- restrict_clones_by_native_support(
        ScIGMA_data,
        ScIGMA_data$dna.clones,
        use_compass = TRUE,
        native_pct_value(input$biplot_min_native_pct),
        below_threshold
    )
    if (!is.null(native_support_message(restriction))) {
        shiny::validate(native_support_message(restriction))
    }
    if (restriction$active && identical(below_threshold, "remove")) {
        plot_df <- plot_df[!rownames(plot_df) %in% restriction$below, , drop = FALSE]
    }
    plot_df$Genotype <- as.character(restriction$kept[rownames(
        plot_df
    )])

    plot_df$Genotype <- ifelse(
        plot_df$Genotype %in% input$color_genotype,
        plot_df$Genotype,
        "Other"
    )

    # The clones with their size and their share of native genotype calls
    clone_labels <- clone_support_labels(
        ScIGMA_data,
        restriction$kept,
        use_compass = TRUE,
        show_origin = !isFALSE(input$biplot_show_origin)
    )
    shown_labels <- ifelse(
        input$color_genotype %in% names(clone_labels),
        clone_labels[input$color_genotype],
        input$color_genotype
    )
    plot_df$Genotype <- ifelse(
        plot_df$Genotype %in% input$color_genotype,
        shown_labels[match(plot_df$Genotype, input$color_genotype)],
        plot_df$Genotype
    )

    protein_biplot_clone_layers(ScIGMA_data, plot_df, restriction, below_threshold, clone_labels, shown_labels)
}

#' Order and colours of the layers: the other cells, the clones, the cells below the threshold
#'
#' @param restriction Result of `restrict_clones_by_native_support()`.
#' @param below_threshold `"grey"` or `"remove"`.
#' @param clone_labels,shown_labels Labels of every clone, and of the clones that are coloured.
#' @return List: `plot_df`, `color_palette` and `threshold_note`.
#' @noRd
protein_biplot_clone_layers <- function(ScIGMA_data, plot_df, restriction, below_threshold, clone_labels,
                                        shown_labels) {
    # The cells below the threshold of native support, in grey
    grey_label <- native_threshold_label(restriction)
    greyed <- restriction$active &
        identical(below_threshold, "grey") &
        rownames(plot_df) %in% restriction$below
    plot_df$Genotype[greyed] <- grey_label
    threshold_note <- native_threshold_note(restriction)

    # 3. Factorial locking (Z-Indexing): By placing "Other" first, Plotly will draw the gray points in the background
    plot_df$Genotype <- factor(
        plot_df$Genotype,
        levels = c("Other", unname(shown_labels), if (any(greyed)) grey_label)
    )
    plot_df <- plot_df[order(plot_df$Genotype), ]

    color_palette <- c(
        relabel_clone_colors(ScIGMA_data$dna_clone_colors, clone_labels),
        "Other" = "#e0e0e033",
        if (any(greyed)) stats::setNames(below_native_colour, grey_label)
    )

    list(plot_df = plot_df, color_palette = color_palette, threshold_note = threshold_note)
}

#' Interactive figure of the biplot, with the lasso that draws a gate
#'
#' @noRd
protein_biplot_figure <- function(input, r_state, ns, plot_df, color_formula, color_palette, marker_config,
                                  threshold_note, prism_axis_style) {
    plotly::plot_ly(
        data = plot_df,
        x = ~x,
        y = ~y,
        key = ~custom_id,
        color = color_formula,
        colors = color_palette,
        type = "scattergl",
        mode = "markers",
        source = ns("gating_plot"),
        marker = marker_config
    ) %>%
        plotly::layout(
            title = list(
                text = paste0(
                    "<b>Gate:</b> ",
                    r_state$subset_meta[[r_state$current_view]]$name,
                    if (!is.null(threshold_note)) {
                        paste0("<br><sup>", threshold_note, "</sup>")
                    }
                ),
                font = list(family = "Arial", size = 18)
            ),
            plot_bgcolor = "white",
            paper_bgcolor = "white",
            xaxis = c(
                list(
                    title = paste("<b>", input$xvar, "</b>"),
                    range = list(min(plot_df$x), max(plot_df$x))
                ),
                prism_axis_style
            ),
            yaxis = c(
                list(
                    title = paste("<b>", input$yvar, "</b>"),
                    range = list(min(plot_df$y), max(plot_df$y))
                ),
                prism_axis_style
            ),
            dragmode = "lasso",
            legend = list(title = list(text = "<b>Genotype</b>")),
            margin = list(l = 60, r = 30, b = 60, t = if (is.null(threshold_note)) 50 else 70)
        ) %>%
        plotly::config(displaylogo = FALSE) %>%
        plotly::event_register("plotly_selected")
}
