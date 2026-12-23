# Protein tab: when the interface is built, and the values it is built with. The panels are in
# mod_analysis_Protein_panels.R.

#' Flag that says whether the variants and the cells are filtered
#'
#' @param is_filtered_flag `reactiveVal` set here and read by the interface.
#' @noRd
protein_filter_flag_server <- function(input, output, session, ScIGMA_data, is_filtered_flag) {
    observeEvent(
        {
            list(
                watch("dnaVariant_filtered"),
                watch("dataLoaded")
            )
        },
        {
            filter_status <- tryCatch(
                S4Vectors::metadata(ScIGMA_data$mae)$variant_filter,
                error = function(e) NULL
            )

            if (!is.null(filter_status) && filter_status == "filtered") {
                is_filtered_flag(TRUE)
            } else {
                is_filtered_flag(FALSE)
            }
        },
        ignoreNULL = FALSE,
        ignoreInit = FALSE
    )
}

#' Interface of the protein tab, rebuilt when the filter, COMPASS or the UMAP is run
#'
#' @param is_filtered_flag `reactiveVal`: are the variants and the cells filtered?
#' @param open_abundance `reactiveVal`: `TRUE` after a normalization, to open the abundance panel.
#' @noRd
protein_layout_server <- function(input, output, session, ScIGMA_data, is_filtered_flag, open_abundance) {
    ns <- session$ns

    output$protein_main_ui <- shiny::renderUI({
        watch("dnaVariant_filtered")
        watch("compass_completed")
        watch("umap_computed")

        # print removed

        if (!isTRUE(is_filtered_flag())) {
            card(
                br(),
                br(),
                h3(
                    "Please filter variant and cells first.",
                    style = "text-align: center; color: #7f8c8d;"
                ),
                br(),
                br()
            )
        } else {
            protein_main_tabs(input, ns, ScIGMA_data, open_abundance)
        }
    })
}

#' The three tabs of the interface, with the controls as the user left them
#'
#' @noRd
protein_main_tabs <- function(input, ns, ScIGMA_data, open_abundance) {
    umap_ready <- FALSE
    if (!is.null(ScIGMA_data$seurat_object)) {
        umap_ready <- !is.null(
            ScIGMA_data$seurat_object@reductions$umap
        )
    }

    umap_state <- protein_umap_state(input, ScIGMA_data)

    curr_tab <- shiny::isolate(input$protein_tabs)
    if (is.null(curr_tab)) {
        curr_tab <- "tab_description"
    }

    norm_state <- protein_normalization_state(input)
    open_panels <- protein_open_panels(input, open_abundance)
    abundance_state <- protein_abundance_state(input, ScIGMA_data)

    navset_card_underline(
        id = ns("protein_tabs"),
        selected = curr_tab,
        protein_preprocess_panel(ns, ScIGMA_data, norm_state, open_panels, abundance_state),
        protein_gating_panel(input, ns, ScIGMA_data),
        protein_umap_panel(ns, ScIGMA_data, umap_ready, umap_state)
    )
}

#' Current values of the UMAP parameters, or their defaults
#'
#' @noRd
protein_umap_state <- function(input, ScIGMA_data) {
    curr_features <- shiny::isolate(input$umap_features)
    if (!is.null(curr_features) && !is.null(ScIGMA_data$mae[["proteins"]])) {
        # The normalization renames the markers (sanitize_protein_markers(): "Mouse IgG1k"
        # becomes "Mouse-IgG1k"): the selection follows the new names instead of losing them
        curr_features <- intersect(
            sanitize_protein_markers(curr_features),
            rownames(ScIGMA_data$mae[["proteins"]])
        )
        if (length(curr_features) == 0L) {
            curr_features <- NULL
        }
    }
    if (
        is.null(curr_features) &&
            !is.null(ScIGMA_data$mae[["proteins"]])
    ) {
        curr_features <- rownames(ScIGMA_data$mae[["proteins"]])
    }

    curr_n_neighbors <- shiny::isolate(input$n_neighbors)
    if (is.null(curr_n_neighbors)) {
        curr_n_neighbors <- 15
    }

    curr_min_dist <- shiny::isolate(input$min_dist)
    if (is.null(curr_min_dist)) {
        curr_min_dist <- 0.2
    }

    list(
        curr_features = curr_features,
        curr_n_neighbors = curr_n_neighbors,
        curr_min_dist = curr_min_dist
    )
}

#' Current normalization method and cofactor, or their defaults
#'
#' @noRd
protein_normalization_state <- function(input) {
    # The normalization method and its cofactor stay as set: rebuilt with the
    # default, the buttons showed DSB after an NSP run (and a new run used DSB)
    curr_norm_method <- shiny::isolate(input$protein_preprocess_normMethod)
    if (is.null(curr_norm_method)) {
        curr_norm_method <- "DSB"
    }
    curr_asinh_cofactor <- shiny::isolate(input$protein_preprocess_asinhCofactor)
    if (is.null(curr_asinh_cofactor)) {
        curr_asinh_cofactor <- 5
    }

    list(curr_norm_method = curr_norm_method, curr_asinh_cofactor = curr_asinh_cofactor)
}

#' Panels to open in the preprocessing tab
#'
#' @param open_abundance `reactiveVal`, set back to `FALSE` once it has been used.
#' @noRd
protein_open_panels <- function(input, open_abundance) {
    # The panels that the user opened stay open when the interface is
    # rebuilt; after a normalization the abundance panel is opened too
    open_panels <- shiny::isolate(input$acc_ptn)
    if (isTRUE(shiny::isolate(open_abundance()))) {
        open_panels <- union(open_panels, "Protein abundance")
        shiny::isolate(open_abundance(FALSE))
    }
    if (length(open_panels) == 0L) {
        open_panels <- FALSE
    }

    open_panels
}

#' Current view and controls of the abundance panel, or their defaults
#'
#' @noRd
protein_abundance_state <- function(input, ScIGMA_data) {
    # The abundance panel keeps its view and its controls when the
    # interface is rebuilt (after the UMAP, for example)
    curr_view <- shiny::isolate(input$abundance_view)
    if (is.null(curr_view)) {
        curr_view <- "ridge"
    }
    heatmap_state <- lapply(
        c(
            mode = "mode",
            cluster_proteins = "cluster_proteins",
            cluster_within = "cluster_within",
            cluster_clones = "cluster_clones",
            unassigned = "unassigned",
            show_origin = "show_origin",
            clip = "clip",
            max_cells = "max_cells"
        ),
        function(control) {
            shiny::isolate(input[[paste0("abundance_heatmap-", control)]])
        }
    )
    heatmap_state <- Filter(Negate(is.null), heatmap_state)

    # Markers of the ridge plot: the selection is kept when the interface is rebuilt,
    # renamed with the markers by the normalization
    all_markers <- rownames(ScIGMA_data$mae[["proteins"]])
    curr_ridge_markers <- shiny::isolate(input$ridge_markers)
    if (!is.null(curr_ridge_markers)) {
        curr_ridge_markers <- intersect(sanitize_protein_markers(curr_ridge_markers), all_markers)
    }
    if (length(curr_ridge_markers) == 0L) {
        curr_ridge_markers <- ridge_plot_markers(all_markers)
    }

    list(
        curr_view = curr_view,
        heatmap_state = heatmap_state,
        all_markers = all_markers,
        curr_ridge_markers = curr_ridge_markers
    )
}
