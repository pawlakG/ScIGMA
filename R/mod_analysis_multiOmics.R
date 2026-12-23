#' analysis_multiomics UI Function
#' @importFrom shiny NS tagList uiOutput plotOutput
#' @importFrom bslib card navset_card_underline nav_panel
#' @noRd
mod_analysis_multiomics_ui <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::uiOutput(ns("multiomics_main_ui"))
    )
}

#' analysis_multiomics Server Functions
#' @noRd
mod_analysis_multiomics_server <- function(id, ScIGMA_data) {
    shiny::moduleServer(id, function(input, output, session) {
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

        multiomics_layout_server(input, output, session, ScIGMA_data)

        # Protein UMAP x SNV
        multiomics_umap_clones_server(input, output, session, ScIGMA_data, prism_axis_style)
        multiomics_variant_picker_server(input, output, session, ScIGMA_data)
        multiomics_umap_variants_server(input, output, session, ScIGMA_data)

        # Bi-plot Gates x SNV Distribution
        multiomics_gate_variants_server(input, output, session, ScIGMA_data)
        multiomics_gate_clones_server(input, output, session, ScIGMA_data, prism_axis_style)

        # UMAP Unsupervised Clusters x SNV
        multiomics_cluster_clones_server(input, output, session, ScIGMA_data, prism_axis_style)
        multiomics_cluster_variants_server(input, output, session, ScIGMA_data)
    })
}
