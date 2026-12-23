# Protein tab: the panels of the interface, built by protein_main_tabs(). `ns` is the namespace
# function of the module; the `curr_` arguments are the values shown in the controls.

#' Tab of the normalization and of the abundance figures
#'
#' @param norm_state,abundance_state Values of the controls: `protein_normalization_state()` and
#'   `protein_abundance_state()`.
#' @noRd
protein_preprocess_panel <- function(ns, ScIGMA_data, norm_state, open_panels, abundance_state) {
    nav_panel(
        title = "Preprocessing & exploration",
        value = "tab_description",
        protein_normalization_controls(ns, norm_state$curr_norm_method, norm_state$curr_asinh_cofactor),
        br(),
        accordion(
            id = ns("acc_ptn"),
            open = open_panels,
            protein_abundance_panel(
                ns,
                ScIGMA_data,
                curr_view = abundance_state$curr_view,
                all_markers = abundance_state$all_markers,
                curr_ridge_markers = abundance_state$curr_ridge_markers,
                heatmap_state = abundance_state$heatmap_state
            ),
            accordion_panel(
                "Protein bar plot",
                fluidRow(plotlyOutput(
                    outputId = ns("protein_bar")
                ))
            )
        )
    )
}

#' Normalization method, cofactor and run button
#'
#' @noRd
protein_normalization_controls <- function(ns, curr_norm_method, curr_asinh_cofactor) {
    fluidRow(
        column(
            3,
            radioGroupButtons(
                inputId = ns(
                    "protein_preprocess_normMethod"
                ),
                label = "Normalization Method",
                choices = c("NSP", "DSB", "CLR", "asinh"),
                selected = curr_norm_method,
                justified = TRUE
            )
        ),
        column(
            3,
            conditionalPanel(
                condition = sprintf(
                    "input['%s'] == 'asinh'",
                    ns("protein_preprocess_normMethod")
                ),
                numericInput(
                    ns("protein_preprocess_asinhCofactor"),
                    "Cofactor",
                    value = curr_asinh_cofactor,
                    min = 1
                )
            )
        ),
        column(
            4,
            div(
                style = "margin-top: 24px;",
                actionBttn(
                    inputId = ns("protein_preprocess_run"),
                    label = "Run Normalization & PCA",
                    color = "primary",
                    style = "stretch",
                    block = TRUE
                )
            )
        )
    )
}

#' Abundance of the proteins: ridge plot or heatmap
#'
#' @param heatmap_state List: values of the controls of the heatmap module.
#' @noRd
protein_abundance_panel <- function(ns, ScIGMA_data, curr_view, all_markers, curr_ridge_markers, heatmap_state) {
    accordion_panel(
        "Protein abundance",
        radioGroupButtons(
            inputId = ns("abundance_view"),
            label = NULL,
            choices = c(
                "Ridge plot" = "ridge",
                "Heatmap (z-score)" = "heatmap"
            ),
            selected = curr_view,
            size = "sm"
        ),
        conditionalPanel(
            condition = sprintf(
                "input['%s'] == 'ridge'",
                ns("abundance_view")
            ),
            shinyWidgets::pickerInput(
                inputId = ns("ridge_markers"),
                label = "Markers shown",
                choices = all_markers,
                selected = curr_ridge_markers,
                multiple = TRUE,
                options = shinyWidgets::pickerOptions(
                    actionsBox = TRUE,
                    liveSearch = TRUE,
                    selectedTextFormat = "count > 4"
                )
            ),
            fluidRow(uiOutput(ns("protein_ridge_container")))
        ),
        conditionalPanel(
            condition = sprintf(
                "input['%s'] == 'heatmap'",
                ns("abundance_view")
            ),
            mod_protein_heatmap_ui(
                ns("abundance_heatmap"),
                current = heatmap_state,
                compass = has_compass(ScIGMA_data)
            )
        )
    )
}

#' Tab of the biplot and of the gates
#'
#' @noRd
protein_gating_panel <- function(input, ns, ScIGMA_data) {
    nav_panel(
        title = "scADT-seq Gating",
        value = "tab_biplot",
        fluidRow(
            column(
                3,
                protein_gating_controls(input, ns, ScIGMA_data)
            ),
            # 2. Visualization (Bi-plot)
            column(
                6,
                bslib::card(uiOutput(ns("biplot_container")))
            ),
            # 3. Tree navigation
            column(
                3,
                bslib::card(
                    area = "subsets",
                    h3("Sub-samples"),
                    uiOutput(ns("subsets_ui")),
                    hr(),
                    actionButton(
                        ns("save_to_r6"),
                        "Save for further analysis",
                        class = "btn-success",
                        style = "margin-bottom: 10px; width: 100%;"
                    ),
                    actionButton(
                        ns("reset_root"),
                        "Reset root",
                        class = "btn-warning"
                    )
                )
            )
        )
    )
}

#' Card with the controls of the biplot and the creation of a gate
#'
#' @noRd
protein_gating_controls <- function(input, ns, ScIGMA_data) {
    bslib::card(
        area = "sidebar",
        h3("Controls"),
        selectInput(
            ns("xvar"),
            "X-axis",
            choices = rownames(ScIGMA_data$mae[[
                "proteins"
            ]])
        ),
        selectInput(
            ns("yvar"),
            "Y-axis",
            choices = rownames(ScIGMA_data$mae[[
                "proteins"
            ]])
        ),
        checkboxInput(
            ns("logx"),
            "Log X",
            FALSE
        ),
        checkboxInput(
            ns("logy"),
            "Log Y",
            FALSE
        ),
        protein_biplot_colour_controls(input, ns, ScIGMA_data),
        hr(),
        h4("Gating"),
        textInput(
            ns("subset_name"),
            "Gate name",
            placeholder = "ex: Gate A"
        ),
        actionButton(
            ns("mk_subset"),
            "Create sub-sample",
            class = "btn-primary"
        ),
        verbatimTextOutput(ns("selection_info"))
    )
}

#' Clone that is coloured on the biplot, and its native support
#'
#' @noRd
protein_biplot_colour_controls <- function(input, ns, ScIGMA_data) {
    tagList(
        selectInput(
            ns("color_genotype"),
            "Color by Genotype",

            choices = c(
                "None",
                levels(ScIGMA_data$dna.clones)
            )
        ),
        # Where the genotypes come from is known once COMPASS has run
        if (has_compass(ScIGMA_data)) {
            checkboxInput(
                ns("biplot_show_origin"),
                "Show the native share of each clone",
                TRUE
            )
        },
        native_support_ui(
            ns,
            ScIGMA_data,
            slider_id = "biplot_min_native_pct",
            mode_id = "biplot_below_native",
            value = shiny::isolate(input$biplot_min_native_pct),
            mode = shiny::isolate(input$biplot_below_native),
            help = "Applies to the clones coloured above."
        )
    )
}

#' Tab of the UMAP and of what is projected on it
#'
#' @param umap_ready Logical: has the UMAP been computed?
#' @param umap_state Values of the UMAP parameters, from `protein_umap_state()`.
#' @noRd
protein_umap_panel <- function(ns, ScIGMA_data, umap_ready, umap_state) {
    nav_panel(
        title = "UMAP",
        value = "tab_umap",
        accordion(
            id = ns("umap_accordion_main"),
            protein_umap_build_panel(ns, ScIGMA_data, umap_state),
            accordion_panel(
                "Markers expression",
                if (umap_ready) {
                    uiOutput(ns("markers_umap_panel_ui"))
                } else {
                    fluidRow(h3(
                        "Please compute UMAP first",
                        style = "text-align: center; color: #7f8c8d; margin-top: 20px;"
                    ))
                }
            ),
            accordion_panel(
                "scADT-seq Gating",
                if (umap_ready) {
                    uiOutput(ns("biplotClones_umap_panel_ui"))
                } else {
                    fluidRow(h3(
                        "Please compute UMAP first",
                        style = "text-align: center; color: #7f8c8d; margin-top: 20px;"
                    ))
                }
            ),
            protein_umap_clustering_panel(ns, umap_ready)
        )
    )
}

#' Panel where the UMAP is computed and shown
#'
#' @noRd
protein_umap_build_panel <- function(ns, ScIGMA_data, umap_state) {
    accordion_panel(
        "Built UMAP model",
        fluidRow(
            column(
                3,
                tagList(
                    protein_umap_parameters_card(
                        ns,
                        ScIGMA_data,
                        umap_state$curr_features,
                        umap_state$curr_n_neighbors,
                        umap_state$curr_min_dist
                    )
                )
            ),
            column(
                9,
                bslib::card(
                    area = "main",
                    h3("2D Projection"),
                    plotlyOutput(
                        ns("umap_plot_build"),
                        height = "600px"
                    )
                )
            )
        )
    )
}

#' Card with the parameters of the UMAP, its quality and its download
#'
#' @noRd
protein_umap_parameters_card <- function(ns, ScIGMA_data, curr_features, curr_n_neighbors, curr_min_dist) {
    bslib::card(
        area = "umap_accordion_first",
        h3("UMAP parameters"),
        protein_umap_marker_picker(ns, ScIGMA_data, curr_features),
        numericInput(
            ns("n_neighbors"),
            "Neighbors",
            value = curr_n_neighbors,
            min = 5,
            max = 100
        ),
        numericInput(
            ns("min_dist"),
            "Distance Min",
            value = curr_min_dist,
            min = 0.01,
            max = 1.0,
            step = 0.1
        ),
        hr(),
        actionBttn(
            inputId = ns(
                "run_umap_btn"
            ),
            label = "Run UMAP",
            style = "unite",
            color = "primary"
        ),
        helpText(
            "The calculation may take a few seconds."
        ),
        uiOutput(ns(
            "umap_evaluation_panel"
        )),
        hr(),
        downloadButton(
            outputId = ns(
                "protein_umap_download_bttn"
            ),
            label = "Download UMAP in high resolution."
        )
    )
}

#' Markers used to compute the UMAP
#'
#' @noRd
protein_umap_marker_picker <- function(ns, ScIGMA_data, curr_features) {
    shinyWidgets::pickerInput(
        inputId = ns(
            "umap_features"
        ),
        label = "Protein markers",
        choices = rownames(ScIGMA_data$mae[[
            "proteins"
        ]]),
        selected = curr_features,
        multiple = TRUE,
        options = shinyWidgets::pickerOptions(
            actionsBox = TRUE,
            liveSearch = TRUE,
            size = 10,
            `selected-text-format` = "count > 3"
        )
    )
}

#' Panel of the unsupervised clustering
#'
#' @noRd
protein_umap_clustering_panel <- function(ns, umap_ready) {
    accordion_panel(
        "Unsupervised clustering",
        if (umap_ready) {
            fluidRow(
                column(
                    3,
                    tagList(
                        bslib::card(
                            area = "sidebar",
                            h3("Clustering parameters"),
                            numericInput(
                                ns(
                                    "umap_clust_resolution"
                                ),
                                "Resolution",
                                value = 0.15,
                                min = 0.01,
                                max = 5
                            ),
                            hr(),
                            actionButton(
                                ns("find_clusters_btn"),
                                "Find clusters",
                                class = "btn-primary",
                                width = "100%"
                            )
                        )
                    )
                ),
                column(
                    9,
                    bslib::card(
                        area = "main",
                        h3("2D Projection"),
                        plotlyOutput(
                            ns("umap_clustering_plot"),
                            height = "600px"
                        )
                    )
                )
            )
        } else {
            fluidRow(h3(
                "Please compute UMAP first",
                style = "text-align: center; color: #7f8c8d; margin-top: 20px;"
            ))
        }
    )
}
