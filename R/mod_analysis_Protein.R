#' analysis_right_Protein UI Function
#'
#' @noRd
#' @importFrom plotly plotlyOutput
#' @importFrom shiny NS actionButton checkboxInput column fluidRow h3 h4 hr
mod_analysis_Protein_ui <- function(id) {
    ns <- NS(id)
    tagList(
        uiOutput(ns("protein_main_ui"))
    )
}

#' analysis_right_Protein Server Functions
#'
#' @noRd
#' @importFrom ggplot2 aes facet_wrap geom_point ggplot ggsave scale_color_viridis_c xlab ylab
#' @importFrom ggprism theme_prism
#' @importFrom plotly renderPlotly plot_ly layout event_data toWebGL config
#' @importFrom shiny moduleServer reactiveValues observe req updateSelectInput updateTextInput renderUI renderText actionLink div observeEvent
#' @importFrom tidyr pivot_longer
mod_analysis_Protein_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        is_filtered_flag <- shiny::reactiveVal(FALSE)
        # Set by the normalization: the interface is rebuilt afterwards and shows the
        # normalized abundances, so that the user sees what the run produced
        open_abundance <- shiny::reactiveVal(FALSE)

        # State: Stores indices (pointers) only. Zero data duplication.
        r_state <- reactiveValues(
            subsets = list(),
            subset_meta = list(),
            current_view = "root",
            temp_selection = NULL
        )

        # Subsets whose navigation link already has an observer. Kept in an
        # environment so that the observers can update it.
        listeners <- new.env(parent = emptyenv())
        listeners$ids <- character(0)

        # The sections share the namespace of the module. The order of the calls is the order in
        # which their observers and outputs are created, and run within a flush: keep it.
        protein_filter_flag_server(input, output, session, ScIGMA_data, is_filtered_flag)
        protein_layout_server(input, output, session, ScIGMA_data, is_filtered_flag, open_abundance)
        protein_normalization_server(input, output, session, ScIGMA_data, r_state, open_abundance)
        protein_umap_controls_server(input, output, session, ScIGMA_data)
        protein_root_gate_server(input, output, session, ScIGMA_data, r_state, listeners)
        protein_biplot_controls_server(input, output, session, ScIGMA_data)
        protein_biplot_server(input, output, session, ScIGMA_data, r_state)
        protein_gate_selection_server(input, output, session, ScIGMA_data, r_state)
        protein_gate_create_server(input, output, session, ScIGMA_data, r_state)
        protein_gate_tree_server(input, output, session, ScIGMA_data, r_state, listeners)

        # Heatmap of the z-scored abundance per DNA clone, next to the ridge plot
        mod_protein_heatmap_server("abundance_heatmap", ScIGMA_data)

        protein_ridge_server(input, output, session, ScIGMA_data)
        protein_gate_save_server(input, output, session, ScIGMA_data, r_state)
        protein_umap_run_server(input, output, session, ScIGMA_data)
        protein_umap_quality_server(input, output, session, ScIGMA_data)
        protein_umap_figure_server(input, output, session, ScIGMA_data)
        protein_barplot_server(input, output, session, ScIGMA_data)
        protein_clustering_server(input, output, session, ScIGMA_data)
        protein_marker_panel_server(input, output, session, ScIGMA_data)
        protein_gate_panel_server(input, output, session, ScIGMA_data)
        protein_gate_projection_server(input, output, session, ScIGMA_data)
        protein_marker_figure_server(input, output, session, ScIGMA_data)
        protein_umap_downloads_server(input, output, session, ScIGMA_data)
    })
}

## To be copied in the UI
# mod_analysis_Protein_ui("analysis_Protein_1")

## To be copied in the server
# mod_analysis_Protein_server("analysis_Protein_1")
