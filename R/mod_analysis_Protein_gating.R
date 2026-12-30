# Protein tab: the gates (subsets of cells). `r_state` holds, for each gate, the indices of its
# cells (`subsets`) and its description (`subset_meta`), the gate that is shown and the selection.

#' Root gate, rebuilt when the cells change or when the user asks for it
#'
#' @param listeners Environment: `ids` are the gates whose link already has an observer.
#' @noRd
protein_root_gate_server <- function(input, output, session, ScIGMA_data, r_state, listeners) {
    # 1. Initialization & State (Bi-plot Logic)

    # Initialize Inputs & Root Gate from R6 Object
    observeEvent(
        list(
            watch("dataLoaded"),
            watch("dnaVariant_filtered"),
            watch("compass_completed"),
            input$reset_root
        ),
        {
            req(ScIGMA_data$mae)

            if (!("proteins" %in% names(ScIGMA_data$mae))) {
                return()
            }

            protein_root_gate(ScIGMA_data, r_state)

            listeners$ids <- character(0)

            updateSelectInput(
                session = session,
                inputId = "protein_umap_markers",
                choices = c(
                    "None",
                    rownames(ScIGMA_data$mae[["proteins"]])
                ),
                selected = "None"
            )
        },
        ignoreInit = FALSE
    )
}

#' Forget every gate but the root, which holds all the cells
#'
#' @noRd
protein_root_gate <- function(ScIGMA_data, r_state) {
    assay_to_use_state <- ifelse(
        "normalized" %in%
            SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                "proteins"
            ]]),
        "normalized",
        "counts"
    )
    n_cells_current <- ncol(SummarizedExperiment::assay(
        ScIGMA_data$mae[["proteins"]],
        assay_to_use_state
    ))

    r_state$subsets <- list()
    r_state$subsets[["root"]] <- seq_len(n_cells_current)

    r_state$subset_meta <- list()
    r_state$subset_meta[["root"]] <- list(
        name = "All",
        parent = NA,
        depth = 0
    )

    r_state$current_view <- "root"
    r_state$temp_selection <- NULL
}

#' Cells selected on the biplot
#'
#' @noRd
protein_gate_selection_server <- function(input, output, session, ScIGMA_data, r_state) {
    ns <- session$ns

    # 3. Selection & Gating Logic

    # Listener
    observeEvent(
        # plotly warns while the gating plot is not drawn yet (its event is
        # registered when it is)
        muffle_conditions(
            event_data("plotly_selected", source = ns("gating_plot")),
            warnings = "is not registered"
        ),
        {
            sel <- muffle_conditions(
                event_data("plotly_selected", source = ns("gating_plot")),
                warnings = "is not registered"
            )

            # 1. Absolute shield: Intercept NULL, list(), and empty dataframes
            if (
                is.null(sel) ||
                    length(sel) == 0 ||
                    (is.data.frame(sel) && nrow(sel) == 0)
            ) {
                r_state$temp_selection <- NULL
                return()
            }

            extracted_indices <- protein_selected_indices(sel, r_state)

            if (!is.null(extracted_indices)) {
                valid_indices <- extracted_indices[
                    !is.na(extracted_indices)
                ]

                if (length(valid_indices) > 0) {
                    r_state$temp_selection <- valid_indices
                } else {
                    r_state$temp_selection <- NULL
                }
            } else {
                r_state$temp_selection <- NULL
            }
        },
        ignoreNULL = FALSE,
        ignoreInit = TRUE
    )
}

#' Indices of the selected cells, from the plotly event
#'
#' @param sel Data frame of the event `plotly_selected`.
#' @noRd
protein_selected_indices <- function(sel, r_state) {
    # 2. Extraction cascade
    extracted_indices <- NULL
    if ("customdata" %in% colnames(sel)) {
        extracted_indices <- as.numeric(sel$customdata)
    } else if ("key" %in% colnames(sel)) {
        extracted_indices <- as.numeric(sel$key)
    } else if ("pointNumber" %in% colnames(sel)) {
        current_indices <- r_state$subsets[[r_state$current_view]]
        extracted_indices <- current_indices[
            as.numeric(sel$pointNumber) + 1
        ]
    }

    extracted_indices
}

#' Size of the selection, and creation of a gate from it
#'
#' @noRd
protein_gate_create_server <- function(input, output, session, ScIGMA_data, r_state) {
    # Feedback Info
    output$selection_info <- renderText({
        req(r_state$temp_selection)
        n <- length(r_state$temp_selection)
        parent_n <- length(r_state$subsets[[r_state$current_view]])
        pct <- round(n / parent_n * 100, 1)
        paste0("Selection: ", n, " (", pct, "%)")
    })

    # Create Subset
    observeEvent(input$mk_subset, {
        req(r_state$temp_selection)

        new_id <- paste0("sub_", as.numeric(Sys.time()))

        safe_name <- sanitize_gate_name(input$subset_name)

        if (safe_name == "") {
            safe_name <- paste0("Gate_", length(r_state$subsets))
        }
        used_names <- vapply(r_state$subset_meta, function(meta) meta$name, character(1))
        if (safe_name %in% used_names) {
            taken <- safe_name
            safe_name <- unique_gate_name(taken, used_names)
            showNotification(
                sprintf("A gate is already called '%s': the new one is called '%s'.", taken, safe_name),
                type = "message"
            )
        }

        # Save Indices & Meta
        r_state$subsets[[new_id]] <- r_state$temp_selection

        parent_id <- r_state$current_view
        # The axes on which the gate was drawn: the reproducibility archive reports them
        r_state$subset_meta[[new_id]] <- list(
            name = safe_name,
            parent = parent_id,
            depth = r_state$subset_meta[[parent_id]]$depth + 1,
            x_marker = input$xvar,
            y_marker = input$yvar,
            log_x = isTRUE(input$logx),
            log_y = isTRUE(input$logy),
            assay = if ("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]])) "normalized" else "counts"
        )

        # Update View
        r_state$current_view <- new_id
        r_state$temp_selection <- NULL
        updateTextInput(session, "subset_name", value = "")
    })
}

#' Tree of the gates, and the links that show one of them
#'
#' @param listeners Environment: `ids` are the gates whose link already has an observer.
#' @noRd
protein_gate_tree_server <- function(input, output, session, ScIGMA_data, r_state, listeners) {
    ns <- session$ns

    # 4. Navigation Tree

    output$subsets_ui <- renderUI({
        req(length(r_state$subset_meta) > 0)
        meta_list <- r_state$subset_meta

        protein_gate_tree_ui(meta_list, r_state, ns)
    })

    # Tree Navigation Logic
    observe({
        sids <- names(r_state$subsets)

        new_sids <- setdiff(sids, listeners$ids)

        lapply(new_sids, function(sid) {
            # Remove once = TRUE. Click is persistent.
            observeEvent(
                input[[paste0("go_", sid)]],
                {
                    r_state$current_view <- sid
                    r_state$temp_selection <- NULL
                },
                ignoreInit = TRUE
            )
        })

        if (length(new_sids) > 0) {
            listeners$ids <- c(listeners$ids, new_sids)
        }
    })
}

#' Links of the gates, indented by depth
#'
#' @param meta_list `r_state$subset_meta`.
#' @noRd
protein_gate_tree_ui <- function(meta_list, r_state, ns) {
    build_tree_ui <- function(node_id) {
        meta <- meta_list[[node_id]]
        indent <- meta$depth * 15

        style_str <- paste0(
            "margin-left:",
            indent,
            "px; ",
            "display: block; padding: 2px 0; ",
            if (node_id == r_state$current_view) {
                "font-weight:bold; color:#007bff;"
            } else {
                "color:#333;"
            }
        )

        # 1. Render parent node
        current_ui <- div(
            actionLink(
                ns(paste0("go_", node_id)),
                label = meta$name,
                style = style_str
            )
        )

        children_ids <- names(meta_list)[vapply(
            meta_list,
            function(m) {
                !is.na(m$parent) && m$parent == node_id
            },
            logical(1)
        )]

        if (length(children_ids) > 0) {
            children_ui <- lapply(children_ids, build_tree_ui)
            return(tagList(current_ui, do.call(tagList, children_ui)))
        } else {
            return(current_ui)
        }
    }

    if ("root" %in% names(meta_list)) {
        return(build_tree_ui("root"))
    } else {
        return(NULL)
    }
}

#' Save the gates in the object, for the other tabs and the archive
#'
#' @noRd
protein_gate_save_server <- function(input, output, session, ScIGMA_data, r_state) {
    # --- 6. PERSISTENCE LOGIC (R6 Bridge) ---

    observeEvent(input$save_to_r6, {
        req(ScIGMA_data)

        if (length(r_state$subsets) <= 1) {
            showNotification(
                "No sub-population created to save.",
                type = "warning"
            )
            return()
        }

        # The barcodes as well: the indices hold only for the cells of the object at that time
        gate_cells <- colnames(SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], 1L))
        ScIGMA_data$protein_gating_tree <- list(
            "gates_list" = r_state$subsets,
            "meta_list" = r_state$subset_meta,
            "barcodes_list" = lapply(r_state$subsets, function(i) gate_cells[i])
        )
        record_analysis_step(ScIGMA_data, "gating", list(
            method = "manual gates drawn on the protein biplot (lasso or box selection); cells in gates.csv and gate_cells.csv",
            gates = unname(lapply(names(r_state$subset_meta), function(id) {
                meta <- r_state$subset_meta[[id]]
                c(meta[intersect(names(meta), c("name", "x_marker", "y_marker", "log_x", "log_y", "assay"))],
                  list(parent = if (is.na(meta$parent)) NULL else r_state$subset_meta[[meta$parent]]$name,
                       n_cells = length(r_state$subsets[[id]])))
            }))
        ))

        showNotification(
            paste(
                "Success !",
                length(r_state$subsets),
                "populations saved."
            ),
            type = "message"
        )

        trigger("gating_updated")
    })
}
