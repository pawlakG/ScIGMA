# Two gates never have the same name: the multi-omics tab looks for a gate by its name, and the figures
# and the exported tables tell them apart by it

test_that("a name that is taken gets the first free number", {
    expect_identical(unique_gate_name("B", character()), "B")
    expect_identical(unique_gate_name("B", c("All", "A")), "B")
    expect_identical(unique_gate_name("B", c("All", "B")), "B_2")
    expect_identical(unique_gate_name("B", c("B", "B_2", "B_4")), "B_3")
})

test_that("gates created with the same name are told apart, and each gives its cells to the multi-omics tab", {
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    obj$protein_gating_tree <- list()
    shown <- character()
    local_mocked_bindings(showNotification = function(ui, ...) shown <<- c(shown, as.character(ui)))
    withCallingHandlers(
        shiny::testServer(mod_analysis_Protein_server, args = list(ScIGMA_data = obj), {
            gargoyle::init(
                "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
                "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
            )
            session$flushReact()
            session$setInputs(xvar = "P1", yvar = "P2", logx = FALSE, logy = FALSE)
            press <- 0
            gate <- function(name, cells) {
                press <<- press + 1
                r_state$current_view <- "root"
                r_state$temp_selection <- cells
                session$setInputs(subset_name = name)
                session$setInputs(mk_subset = press)
            }
            gate("Blasts", 1:3)
            expect_length(shown, 0L)
            gate("Blasts", 4:6)
            gate("Blasts", 7:8)
            gate("All", 1:2) # the name of the root
            gate("Gate_5", 2:3)
            gate("", 3:4) # the default names do not collide either
            session$setInputs(save_to_r6 = 1)
        }),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
        }
    )
    names <- vapply(obj$protein_gating_tree$meta_list, function(m) m$name, character(1), USE.NAMES = FALSE)
    expect_identical(names, c("All", "Blasts", "Blasts_2", "Blasts_3", "All_2", "Gate_5", "Gate_6"))
    expect_match(shown[[1]], "already called 'Blasts': the new one is called 'Blasts_2'", fixed = TRUE)

    expect_identical(multiomics_gate_cells(obj, "Blasts"), paste0("c", 1:3))
    expect_identical(multiomics_gate_cells(obj, "Blasts_2"), paste0("c", 4:6))
    expect_identical(multiomics_gate_cells(obj, "Blasts_3"), paste0("c", 7:8))
    expect_identical(anyDuplicated(reproducibility_gate_tables(obj)$gates$gate), 0L)
})
