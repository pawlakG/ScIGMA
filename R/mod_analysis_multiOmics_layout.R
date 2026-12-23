# The content of the multi-omics tab: one panel per comparison, offered once its data exist.

#' Render the content of the multi-omics tab
#' @noRd
multiomics_layout_server <- function(input, output, session, ScIGMA_data) {
    ns <- session$ns

    output$multiomics_main_ui <- shiny::renderUI({
        watch("umap_computed")
        watch("dnaVariant_selected")
        watch("dna_clones_renamed")
        watch("compass_completed")
        watch("clusters_computed")
        watch("gating_updated")

        # A. Do DNA clones exist?
        has_dna <- !is.null(ScIGMA_data$dna.clones_pre_compass) || !is.null(ScIGMA_data$dna.clones)

        has_umap <- !is.null(ScIGMA_data$seurat_object) && !is.null(ScIGMA_data$seurat_object@reductions$umap)

        has_clusters <- has_umap && ("seurat_clusters" %in% colnames(ScIGMA_data$seurat_object@meta.data))

        # D. Is manual gating done?
        has_gates <- !is.null(ScIGMA_data$protein_gating_tree) && (length(ScIGMA_data$protein_gating_tree) > 0)

        if (!has_dna || (!has_umap && !has_clusters && !has_gates)) {
            return(
                shiny::div(
                    class = "text-center mt-5",
                    shiny::h4("Please compute UMAP unsupervised clusters and DNA clones first", class = "text-muted")
                )
            )
        }

        compass_exists <- has_compass(ScIGMA_data)
        tabs <- multiomics_tabs_ui(ns, ScIGMA_data, compass_exists, has_dna, has_umap, has_clusters, has_gates)

        if (length(tabs) > 0) {
            shiny::tagList(
                if (compass_exists) {
                    multiomics_native_support_ui(input, ns, ScIGMA_data)
                },
                do.call(bslib::navset_card_underline, c(list(id = ns("multiomics_tabs")), tabs))
            )
        } else {
            return(
                shiny::div(
                    class = "text-center mt-5",
                    shiny::h4("Please compute UMAP unsupervised clusters and DNA clones first", class = "text-muted")
                )
            )
        }
    })
}

#' Panels of the multi-omics tab whose data exist
#'
#' @param compass_exists Whether COMPASS has run.
#' @param has_dna,has_umap,has_clusters,has_gates Whether the DNA clones, the protein UMAP, its
#'   clusters and the manual gates exist.
#' @return A list of `bslib::nav_panel()`, possibly empty.
#' @noRd
multiomics_tabs_ui <- function(ns, ScIGMA_data, compass_exists, has_dna, has_umap, has_clusters, has_gates) {
    tabs <- list()

    # Panel 1 : Protein UMAP x SNV
    if (has_dna && has_umap) {
        tabs[[length(tabs) + 1]] <- multiomics_umap_panel_ui(ns, ScIGMA_data, compass_exists)
    }

    # Panel 2 : UMAP Unsupervised Clusters x SNV
    if (has_dna && has_clusters) {
        tabs[[length(tabs) + 1]] <- multiomics_clusters_panel_ui(ns, ScIGMA_data, compass_exists)
    }

    # Panel 3 : Bi-plot Gates x SNV
    if (has_dna && has_gates) {
        tabs[[length(tabs) + 1]] <- multiomics_gates_panel_ui(ns, ScIGMA_data, compass_exists)
    }

    tabs
}

#' Accordion of the threshold of native support of the clones
#' @noRd
multiomics_native_support_ui <- function(input, ns, ScIGMA_data) {
    # Closed at first (the default threshold, 0, leaves out no cell); the tab is
    # rebuilt by many events, so the panel keeps the state the user gave it
    bslib::accordion(
        id = ns("native_support_accordion"),
        open = if (is.null(shiny::isolate(input$native_support_accordion))) FALSE else "native_support",
        bslib::accordion_panel(
            title = "Clones: native support",
            value = "native_support",
            icon = shiny::icon("filter"),
            native_support_ui(
                ns,
                ScIGMA_data,
                slider_id = "min_native_pct",
                mode_id = "below_native",
                value = shiny::isolate(input$min_native_pct),
                mode = shiny::isolate(input$below_native),
                help = paste(
                    "Applies to the figures of clones (UMAP, per cluster, per gate), not to",
                    "the genotypes of a variant. A cell below the minimum has a COMPASS clone",
                    "made mostly of imputed genotypes. The UMAP greys these cells or leaves",
                    "them out; the barplots always leave them out. 0 keeps every cell."
                )
            )
        )
    )
}

#' Switch between the native and the COMPASS genotypes, disabled before COMPASS has run
#' @noRd
multiomics_compass_switch_ui <- function(ns, compass_exists, id) {
    compass_switch_ui <- shinyWidgets::materialSwitch(
        inputId = ns(id),
        label = if (compass_exists) {
            "Use COMPASS imputed matrix ?"
        } else {
            "Run MCMC first"
        },
        value = compass_exists,
        status = "success"
    )

    if (!compass_exists) {
        compass_switch_ui <- shiny::div(
            style = "pointer-events: none; opacity: 0.5;",
            compass_switch_ui
        )
    } else {
        compass_switch_ui <- shiny::div(
            compass_switch_ui
        )
    }
    compass_switch_ui
}

#' Switch "Show genotype origin ?"
#'
#' On by default, offered once COMPASS has run (before, there is no origin to show, and the
#' switch is not there).
#' @noRd
multiomics_origin_switch_ui <- function(
    ns,
    compass_exists,
    id,
    label = "Show genotype origin (native / imputed) ?"
) {
    if (!compass_exists) {
        return(NULL)
    }
    shiny::div(
        shinyWidgets::materialSwitch(
            inputId = ns(id),
            label = label,
            value = TRUE,
            status = "success"
        ),
        align = "left"
    )
}

#' Panel "Protein UMAP x SNV"
#' @noRd
multiomics_umap_panel_ui <- function(ns, ScIGMA_data, compass_exists) {
    bslib::nav_panel(
        title = "Protein UMAP x SNV",
        accordion(
            id = ns("ptnUMAP_DNA_acc"),
            open = FALSE,
            multiomics_umap_clones_ui(ns, compass_exists),
            multiomics_umap_variants_ui(ns, ScIGMA_data, compass_exists)
        )
    )
}

#' Clones on the protein UMAP: the controls and the figure
#' @noRd
multiomics_umap_clones_ui <- function(ns, compass_exists) {
    compass_switch_ui_ptnUMAP_DNA <- multiomics_compass_switch_ui(
        ns, compass_exists, "ptnUMAP_DNA_acc_gtMtx_choice"
    )

    accordion_panel(
        "DNA clones",
        shiny::fluidRow(
            shiny::column(
                3,
                bslib::card(
                    shiny::h3("Projection Controls"),
                    shiny::div(compass_switch_ui_ptnUMAP_DNA, align = "left"),
                    multiomics_origin_switch_ui(
                        ns, compass_exists,
                        "show_origin_clones", "Show the genotype origin behind the clones ?"
                    )
                )
            ),
            shiny::column(
                9,
                bslib::card(
                    shiny::h3("Orthogonal Projection"),
                    plotlyOutput(ns("ptnUMAP_DNA_acc_dnaClones_plot"), height = "600px")
                )
            )
        )
    )
}

#' Genotypes of one variant on the protein UMAP: the controls and the figure
#' @noRd
multiomics_umap_variants_ui <- function(ns, ScIGMA_data, compass_exists) {
    compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants <- multiomics_compass_switch_ui(
        ns, compass_exists, "use_compass_variant"
    )

    accordion_panel(
        "DNA Variants",
        shiny::fluidRow(
            shiny::column(
                3,
                bslib::card(
                    shiny::h4("Variant Projection"),
                    shinyWidgets::pickerInput(
                        inputId = ns("selected_variant"),
                        label = "Targeted Variant",
                        # choices = rownames(ScIGMA_data$mae[["dna_variants"]]),,
                        choices = ScIGMA_data$variants.filtered$label,
                        options = list(`live-search` = TRUE)
                    ),
                    shiny::div(compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants,
                        align = "left"
                    ),
                    multiomics_origin_switch_ui(ns, compass_exists, "show_origin_variant")
                )
            ),
            shiny::column(
                9,
                bslib::card(
                    plotly::plotlyOutput(ns("ptnUMAP_DNA_acc_dnaVariants_plot"), height = "600px")
                )
            )
        )
    )
}

#' Panel "UMAP Unsupervised Clusters x SNV"
#' @noRd
multiomics_clusters_panel_ui <- function(ns, ScIGMA_data, compass_exists) {
    compass_switch_ui_clusterPtn_DNA <- multiomics_compass_switch_ui(
        ns, compass_exists, "clusterPtn_DNA_compass_choice"
    )

    bslib::nav_panel(
        title = "UMAP Unsupervised Clusters x SNV",
        shiny::fluidRow(
            shiny::column(
                3,
                bslib::card(
                    shiny::h4("Controls"),
                    shinyWidgets::pickerInput(
                        inputId = ns("selected_clusters_multiomics"),
                        label = "Displayed Clusters",
                        choices = levels(ScIGMA_data$seurat_object$seurat_clusters),
                        selected = levels(ScIGMA_data$seurat_object$seurat_clusters),
                        multiple = TRUE,
                        options = list(`actions-box` = TRUE)
                    ),
                    shiny::div(compass_switch_ui_clusterPtn_DNA, align = "left"),
                    multiomics_origin_switch_ui(ns, compass_exists, "show_origin_cluster")
                )
            ),
            shiny::column(
                9,
                multiomics_clusters_figures_ui(ns)
            )
        )
    )
}

#' Accordion of the two figures per protein cluster: clones, genotypes of the variants
#' @noRd
multiomics_clusters_figures_ui <- function(ns) {
    accordion(
        id = ns("UMAPclusters_DNA_acc"),
        open = FALSE,
        # --- SUB-PANEL 1 : CLONES ---
        bslib::accordion_panel(
            title = "DNA clones",
            bslib::card(
                area = "main",
                shiny::h3("Clonal Distribution"),
                plotly::plotlyOutput(ns("plot_clust_clones"), height = "500px")
            )
        ),
        # --- SUB-PANEL 2 : VARIANTS ---
        bslib::accordion_panel(
            title = "DNA Variants",
            bslib::card(
                area = "main",
                shiny::h3("Variant Genotypes"),
                plotly::plotlyOutput(ns("plot_clust_variants"), height = "720px")
            )
        )
    )
}

#' Panel "scADT-seq Gating x SNV"
#' @noRd
multiomics_gates_panel_ui <- function(ns, ScIGMA_data, compass_exists) {
    compass_switch_ui_use_compass_biplot <- multiomics_compass_switch_ui(
        ns, compass_exists, "use_compass_biplot"
    )

    bslib::nav_panel(
        title = "scADT-seq Gating x SNV",
        shiny::fluidRow(
            shiny::column(
                3,
                bslib::card(
                    shiny::h4("Population Profiling"),
                    shinyWidgets::pickerInput(
                        inputId = ns("selected_biplot_pop"),
                        label = "Target Population (Variant Genotypes)",
                        # Unnamed: a named vector would show the internal ids of the gates as labels
                        choices = unname(vapply(
                            ScIGMA_data$protein_gating_tree$meta_list[names(ScIGMA_data$protein_gating_tree$gates_list)],
                            \(x) as.character(x$name), character(1)
                        )),
                        options = list(`live-search` = TRUE)
                    ),
                    shiny::div(compass_switch_ui_use_compass_biplot, align = "left"),
                    multiomics_origin_switch_ui(ns, compass_exists, "show_origin_biplot")
                )
            ),
            shiny::column(
                9,
                bslib::card(
                    shiny::h5("Variant Genotypes in Selected Target Population"),
                    plotly::plotlyOutput(ns("biplot_dna_distribution_plot"), height = "600px")
                ),
                multiomics_gate_clones_card_ui(ns, ScIGMA_data)
            )
        )
    )
}

#' Card of the clones per gate: the choice of the gates and the figure
#' @noRd
multiomics_gate_clones_card_ui <- function(ns, ScIGMA_data) {
    bslib::card(
        shiny::h5("DNA Clones Distribution across Selected Gating Populations"),
        shinyWidgets::pickerInput(
            inputId = ns("selected_gates_multiomics"),
            label = "Displayed Populations:",
            # Unnamed: a named vector would show the internal ids of the gates as labels
            choices = unname(vapply(
                ScIGMA_data$protein_gating_tree$meta_list[names(ScIGMA_data$protein_gating_tree$gates_list)],
                \(x) as.character(x$name), character(1)
            )),
            selected = unname(vapply(
                ScIGMA_data$protein_gating_tree$meta_list[names(ScIGMA_data$protein_gating_tree$gates_list)],
                \(x) as.character(x$name), character(1)
            )),
            multiple = TRUE,
            options = list(`actions-box` = TRUE)
        ),
        plotly::plotlyOutput(ns("biplot_dna_clone_distribution_plot"), height = "600px")
    )
}
