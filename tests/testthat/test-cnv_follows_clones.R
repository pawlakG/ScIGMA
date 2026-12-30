# The ploidy of the CNV tab is that of the clones and of the filters that are set: it was computed only
# when the name of the reference clone changed, so that the figure could show the former clones

cnv_flags <- c(
    "dnaVariant_selected", "dataLoaded", "dna_clones_renamed", "CNV_filtered", "compass_completed",
    "CNV_ploidy_computed", "CNV_ui_cnv_plot_parameters_rendered",
    "CNV_ui_cnv_plot_additionalParameters_rendered", "dnaVariant_filtered"
)

# The example dataset without COMPASS, its clones being those of the native genotypes
native_example <- function() {
    obj <- example_scigma_object()$clone() # shared by the session
    drop_compass_results(obj)
    obj$dna.clones <- obj$dna.clones_pre_compass
    obj
}

run_tab <- function(module, obj, code) {
    shown <- character()
    testthat::local_mocked_bindings(
        showNotification = function(ui, ...) {
            shown <<- c(shown, as.character(ui))
            invisible("id")
        },
        .package = "shiny"
    )
    suppressWarnings(suppressMessages(shiny::testServer(module, args = list(ScIGMA_data = obj), {
        do.call(gargoyle::init, as.list(cnv_flags))
        session$flushReact()
        code(environment())
    })))
    shown
}

# What the filter button does in a browser: the reference clone keeps its name, so its input is not sent again
press_filter <- function(session, completeness, press, depth = 10) {
    session$setInputs(
        cnv_use_compass_imputed = FALSE, cnv_ampCompleteness = completeness,
        cnv_ampReadDepth = depth, cnv_min_native_pct = 0
    )
    session$setInputs(cnv_filter_button = press)
}

expected_ploidy <- function(obj, reference) {
    process_cnv_to_clonal_profile(
        obj$cnv_dp_filtered, obj$cnv.active.clones,
        diploid_ref = reference, exclude_clone = "small"
    )
}

test_that("the ploidy follows the filters and the clones when the reference clone keeps its name", {
    run_tab(mod_analysis_CNV_server, native_example(), function(env) {
        with(env, {
            press_filter(session, 50, press = 1)
            session$setInputs(cnv_diploidClone = "clone_01", cnv_plotType = "Heatmap")
            first <- ScIGMA_data$ploidy.mtx
            expect_equal(first, expected_ploidy(ScIGMA_data, "clone_01"))

            # Another filter: fewer cells
            n_cells <- length(ScIGMA_data$cnv_dp_filtered$cell_selection)
            press_filter(session, 75, press = 2)
            expect_lt(length(ScIGMA_data$cnv_dp_filtered$cell_selection), n_cells)
            expect_equal(ScIGMA_data$ploidy.mtx, expected_ploidy(ScIGMA_data, "clone_01"))
            expect_false(isTRUE(all.equal(ScIGMA_data$ploidy.mtx, first)))

            # Other clones of the same names
            clones <- ScIGMA_data$dna.clones_pre_compass
            swapped <- clones
            swapped[clones %in% "clone_01"] <- "clone_02"
            swapped[clones %in% "clone_02"] <- "clone_01"
            ScIGMA_data$dna.clones <- swapped
            ScIGMA_data$dna.clones_pre_compass <- swapped
            press_filter(session, 50, press = 3)
            expect_equal(ScIGMA_data$ploidy.mtx, expected_ploidy(ScIGMA_data, "clone_01"))
            expect_false(isTRUE(all.equal(ScIGMA_data$ploidy.mtx, first)))
        })
    })
})

test_that("a reference clone that no longer exists waits for the choice of a new one", {
    run_tab(mod_analysis_CNV_server, native_example(), function(env) {
        with(env, {
            press_filter(session, 50, press = 1)
            session$setInputs(cnv_diploidClone = "clone_03", cnv_plotType = "Heatmap")
            expect_false(is.null(ScIGMA_data$ploidy.mtx))

            clones <- ScIGMA_data$dna.clones_pre_compass
            clones <- factor(ifelse(clones %in% "clone_01", "clone_01", "clone_02"))
            names(clones) <- names(ScIGMA_data$dna.clones_pre_compass)
            ScIGMA_data$dna.clones <- clones
            ScIGMA_data$dna.clones_pre_compass <- clones
            press_filter(session, 50, press = 2)
            expect_null(ScIGMA_data$ploidy.mtx)

            session$setInputs(cnv_diploidClone = "clone_01")
            expect_setequal(colnames(ScIGMA_data$ploidy.mtx), c("clone_01", "clone_02"))
        })
    })
})

test_that("filters that keep no cell give a message, no figure, and the session goes on", {
    shown <- run_tab(mod_analysis_CNV_server, native_example(), function(env) {
        with(env, {
            press_filter(session, 50, press = 1)
            session$setInputs(
                cnv_diploidClone = "clone_01", cnv_plotType = "Heatmap", cnv_xAxis_projection = "Position"
            )
            expect_match(as.character(output$dynamic_plot_container$html), "static_plot", fixed = TRUE)

            press_filter(session, 100, press = 2, depth = 1000)
            expect_length(ScIGMA_data$cnv_dp_filtered$cell_selection, 0L)
            expect_null(ScIGMA_data$ploidy.mtx)
            expect_null(output$dynamic_plot_container)
            session$setInputs(cnv_diploidClone = "clone_02") # it ended the session

            press_filter(session, 50, press = 3)
            expect_equal(ScIGMA_data$ploidy.mtx, expected_ploidy(ScIGMA_data, "clone_02"))
        })
    })
    expect_match(shown, "no cell passes the filters", fixed = TRUE, all = FALSE)
})

test_that("another selection of variants removes the copy numbers, the same clones keep them", {
    obj <- native_example()
    obj$dna.clones <- NULL
    run_tab(mod_analysis_DNA_server, obj, function(env) {
        with(env, {
            select <- function(rows, press) {
                session$setInputs(
                    heatmap_include_all_samples = FALSE, heatmap_use_compass_imputed = FALSE,
                    variant_selection_rows_selected = rows
                )
                session$setInputs(btn_filtrer = press)
            }
            select(1:3, press = 1)
            clones <- ScIGMA_data$dna.clones
            suppressMessages(run_cnv_analysis(ScIGMA_data, diploid_reference = "clone_01"))
            ploidy <- ScIGMA_data$ploidy.mtx
            expect_false(is.null(ploidy))

            select(1:3, press = 2)
            expect_identical(ScIGMA_data$dna.clones, clones)
            expect_identical(ScIGMA_data$ploidy.mtx, ploidy)
            expect_true(ScIGMA_data$is_cnv_filtered)

            select(1:2, press = 3)
            expect_false(identical(ScIGMA_data$dna.clones, clones))
            expect_null(ScIGMA_data$ploidy.mtx)
            expect_null(ScIGMA_data$cnv.active.clones)
            expect_null(ScIGMA_data$cnv_dp_filtered)
            expect_false(ScIGMA_data$is_cnv_filtered)
        })
    })
})

test_that("a renamed clone takes its new name in the ploidy", {
    run_tab(mod_analysis_CNV_server, native_example(), function(env) {
        with(env, {
            press_filter(session, 50, press = 1)
            session$setInputs(cnv_diploidClone = "clone_01", cnv_plotType = "Heatmap")
            expect_true("clone_02" %in% colnames(ScIGMA_data$ploidy.mtx))

            ScIGMA_data$update_dna_clone_names("clone_02", "Relapse")
            session$flushReact()
            expect_true("Relapse" %in% colnames(ScIGMA_data$ploidy.mtx))
            expect_false("clone_02" %in% colnames(ScIGMA_data$ploidy.mtx))
        })
    })
})
