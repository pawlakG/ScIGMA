# Protein tab: what is projected on the UMAP, the abundance of markers and the gates.

#' Panel of the projection of the markers, once the UMAP is computed
#'
#' @noRd
protein_marker_panel_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    # Markers projection
    observeEvent(
        watch("umap_computed"),
        {
            req(ScIGMA_data$seurat_object)

            if (is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                output$markers_umap_panel_ui <- renderUI({
                    tagList(fluidRow(h2("Please compute UMAP first")))
                })
            } else {
                protein_names <- rownames(ScIGMA_data$mae[["proteins"]])

                output$markers_umap_panel_ui <- renderUI({
                    protein_marker_projection_ui(ns, protein_names)
                })
            }
        },
        ignoreInit = TRUE
    )
}

#' Choice of the markers and their figure
#'
#' @noRd
protein_marker_projection_ui <- function(ns, protein_names) {
    fluidRow(
        tagList(
            column(
                3,
                bslib::card(
                    area = "umap_marker_select",
                    virtualSelectInput(
                        inputId = ns(
                            "protein_umap_markers"
                        ),
                        label = "Markers :",
                        choices = protein_names,
                        multiple = TRUE,
                        width = "100%",
                        dropboxWrapper = "body",
                        selected = "None"
                    ),
                    hr(),
                    actionBttn(
                        inputId = ns(
                            "protein_umap_markers_bttn"
                        ),
                        label = "Plot markers projections",
                        style = "unite",
                        color = "primary"
                    ),
                    hr(),
                    downloadButton(
                        outputId = ns(
                            "protein_umap_markers_download_bttn"
                        ),
                        label = "Download UMAPs"
                    )
                )
            ),
            column(
                9,
                plotOutput(
                    ns("umap_plot_markers"),
                    height = "600px"
                )
            )
        )
    )
}

#' Panel of the projection of the gates, once the UMAP is computed and gates are saved
#'
#' @noRd
protein_gate_panel_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    # Biplot clones projection
    observeEvent(
        list(
            watch("umap_computed"),
            input$save_to_r6
        ),
        {
            req(ScIGMA_data$seurat_object)

            if (is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                output$biplotClones_umap_panel_ui <- renderUI({
                    tagList(fluidRow(h2("Please compute UMAP first")))
                })
                return()
            }
            gating_tree <- ScIGMA_data$protein_gating_tree
            if (
                is.null(gating_tree) || length(gating_tree$meta_list) <= 1
            ) {
                output$biplotClones_umap_panel_ui <- renderUI({
                    tagList(fluidRow(h4(
                        "No sub-samples saved yet. Please create and save gates in the scADT-seq Gating tab.",
                        style = "color:#7f8c8d; padding:20px;"
                    )))
                })
                return()
            }

            meta_list <- gating_tree$meta_list
            valid_ids <- setdiff(names(meta_list), "root")

            choices_list <- setNames(
                valid_ids,
                vapply(
                    valid_ids,
                    function(id) meta_list[[id]]$name,
                    character(1)
                )
            )

            output$biplotClones_umap_panel_ui <- renderUI({
                protein_gate_projection_ui(ns, choices_list)
            })
        },
        ignoreInit = TRUE
    )
}

#' Choice of the gates and their figure
#'
#' @param choices_list Ids of the gates, named by the names shown.
#' @noRd
protein_gate_projection_ui <- function(ns, choices_list) {
    fluidRow(
        tagList(
            column(
                3,
                bslib::card(
                    area = "umap_clone_select",
                    virtualSelectInput(
                        inputId = ns("umap_clones_to_project"),
                        label = "Select sub-gates:",
                        choices = choices_list,
                        multiple = TRUE,
                        width = "100%",
                        dropboxWrapper = "body"
                    ),
                    hr(),
                    actionBttn(
                        inputId = ns("project_clones_btn"),
                        label = "Project gates",
                        style = "unite",
                        color = "primary"
                    ),
                    helpText(
                        "Child gates are automatically drawn on top of their parents."
                    )
                )
            ),
            column(
                9,
                plotlyOutput(
                    ns("umap_plot_biplot_clones"),
                    height = "600px"
                )
            )
        )
    )
}

#' Projection of the chosen gates on the UMAP
#'
#' @noRd
protein_gate_projection_server <- function(input, output, session, ScIGMA_data) {
    observeEvent(input$project_clones_btn, {
        req(ScIGMA_data$seurat_object@reductions$umap)
        req(input$umap_clones_to_project)

        selected_ids <- input$umap_clones_to_project
        projection <- protein_gate_projection_data(ScIGMA_data, selected_ids)

        p <- protein_gate_projection_plot(projection$umap_df, projection$color_map)

        output$umap_plot_biplot_clones <- renderPlotly({
            p
        })
    })
}

#' Gate of each cell on the UMAP: the deepest of the chosen gates that hold it
#'
#' @return List: `umap_df` and the named colours `color_map`.
#' @noRd
protein_gate_projection_data <- function(ScIGMA_data, selected_ids) {
    gates_list <- ScIGMA_data$protein_gating_tree$gates_list
    meta_list <- ScIGMA_data$protein_gating_tree$meta_list
    all_cell_barcodes <- colnames(ScIGMA_data$mae[["proteins"]])

    # Extract UMAP
    req("umap" %in% names(ScIGMA_data$seurat_object@reductions))
    umap_df <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
        as.data.frame()
    umap_df$barcode <- rownames(umap_df)
    umap_df$Clone <- "Background"

    # 1. Sort by depth (Depth-First)
    depths <- vapply(
        selected_ids,
        function(id) meta_list[[id]]$depth,
        numeric(1)
    )
    ordered_ids <- selected_ids[order(depths)]

    for (sid in ordered_ids) {
        cell_indices <- gates_list[[sid]]
        cell_barcodes <- all_cell_barcodes[cell_indices]
        valid_barcodes <- intersect(cell_barcodes, umap_df$barcode)

        clone_name <- meta_list[[sid]]$name
        umap_df[valid_barcodes, "Clone"] <- clone_name
    }

    clone_levels <- c(
        "Background",
        vapply(
            ordered_ids,
            function(id) meta_list[[id]]$name,
            character(1)
        )
    )
    umap_df$Clone <- factor(
        umap_df$Clone,
        levels = unique(clone_levels)
    )
    umap_df <- umap_df[order(umap_df$Clone), ]

    n_clones <- length(unique(clone_levels)) - 1
    pal <- if (n_clones > 0) scales::hue_pal()(n_clones) else c()
    color_map <- setNames(c("#e0e0e0", pal), unique(clone_levels))

    list(umap_df = umap_df, color_map = color_map)
}

#' Interactive UMAP coloured by gate
#'
#' @noRd
protein_gate_projection_plot <- function(umap_df, color_map) {
    # 5. WebGL rendering
    plot_ly(
        data = umap_df,
        x = ~umap_1,
        y = ~umap_2,
        color = ~Clone,
        colors = color_map,
        type = "scattergl",
        mode = "markers",
        marker = list(size = umap_point_size(5), opacity = 0.8),
        text = ~ paste("<b>Gate:</b>", Clone),
        hoverinfo = "text"
    ) %>%
        layout(
            plot_bgcolor = "white",
            paper_bgcolor = "white",
            xaxis = list(visible = FALSE),
            yaxis = list(visible = FALSE),
            legend = list(
                title = list(
                    text = "<b>Sub-gates</b>",
                    font = list(family = "Arial", color = "black")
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

#' Figure of the chosen markers on the UMAP
#'
#' @noRd
protein_marker_figure_server <- function(input, output, session, ScIGMA_data) {
    # Protein markers
    observeEvent(
        input$protein_umap_markers_bttn,
        {
            req(input$protein_umap_markers)
            umap_marker_choice <- input$protein_umap_markers

            # Extract UMAP base
            req("umap" %in% names(ScIGMA_data$seurat_object@reductions))

            if (
                length(umap_marker_choice) == 0 ||
                    "None" %in% umap_marker_choice
            ) {
                umap_df <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
                    as.data.frame()
                umap_df$ptn_expression <- 0
                umap_df$marker <- "No marker selected"
                ScIGMA_data$umaps$umap_protein_markers <- umap_df |>
                    ggplot(aes(
                        x = umap_1,
                        y = umap_2,
                        color = ptn_expression
                    )) +
                    geom_point(size = umap_point_size(1.2), alpha = 0.9) +
                    facet_wrap(~marker) +
                    scale_color_viridis_c("inferno", name = "z-score") +
                    xlab("UMAP 1") +
                    ylab("UMAP 2") +
                    ggprism::theme_prism(base_size = 14, base_fontface = "bold")
            } else {
                # The z-score of each marker, bounded at +-3 as the heatmap: the
                # figure of the API, so that the two cannot differ
                ScIGMA_data$umaps$umap_protein_markers <- generate_protein_umap_markers(
                    ScIGMA_data,
                    umap_marker_choice
                )
            }

            output$umap_plot_markers <- renderPlot(
                ScIGMA_data$umaps$umap_protein_markers
            )
        },
        ignoreInit = TRUE
    )
}
