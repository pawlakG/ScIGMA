# Protein tab: ridge plot and bar plot of the abundance (the heatmap is a module of its own,
# mod_protein_heatmap.R).

#' Ridge plot of the selected markers
#'
#' @noRd
protein_ridge_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    # Ridge plot of the selected markers (the first 20 by default); its height follows their number
    ridge_markers <- reactive({
        watch("dnaVariant_filtered")
        watch("protein_normalized")
        req(ScIGMA_data$mae[["proteins"]])
        available <- rownames(ScIGMA_data$mae[["proteins"]])
        ridge_plot_markers(available, intersect(input$ridge_markers, available))
    })
    output$protein_ridge_container <- renderUI({
        plotlyOutput(
            outputId = ns("protein_ridge"),
            height = paste0(ridge_plot_height(length(ridge_markers())), "px")
        )
    })
    output$protein_ridge <- renderPlotly({
        render_protein_ridge_plot(obj = ScIGMA_data, markers = ridge_markers())
    })
}

#' Bar plot of the proteins
#'
#' @noRd
protein_barplot_server <- function(input, output, session, ScIGMA_data) {
    # Render Barplot for all proteins
    output$protein_bar <- renderPlotly({
        watch("dnaVariant_filtered")
        watch("protein_normalized")

        plot_protein_barplot(obj = ScIGMA_data)
    })
}
