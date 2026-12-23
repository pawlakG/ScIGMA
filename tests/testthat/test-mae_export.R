# The exported MultiAssayExperiment must not depend on the .h5 file it was read
# from: the application deletes the uploaded file at the end of the session. The
# export is read back in a new R session, which only knows the path of the archive,
# so that no object, cache or open file of this session can hide a broken link.

# Everything that the object holds, in memory
mae_values <- function(mae) {
    metadata <- S4Vectors::metadata(mae)
    delayed <- vapply(metadata, methods::is, logical(1), class2 = "DelayedArray")
    metadata[delayed] <- lapply(metadata[delayed], as.matrix)
    list(
        assays = lapply(as.list(MultiAssayExperiment::experiments(mae)), function(se) {
            assays <- SummarizedExperiment::assays(se)
            lapply(stats::setNames(names(assays), names(assays)), function(name) as.matrix(assays[[name]]))
        }),
        classes = lapply(as.list(MultiAssayExperiment::experiments(mae)), function(se) class(se)[[1]]),
        rowData = lapply(as.list(MultiAssayExperiment::experiments(mae)), function(se) {
            as.data.frame(SummarizedExperiment::rowData(se))
        }),
        colData = as.data.frame(SummarizedExperiment::colData(mae)),
        sampleMap = as.data.frame(MultiAssayExperiment::sampleMap(mae)),
        metadata = metadata
    )
}

# Reads `path` in a new R session, after the .h5 file is gone
in_new_session <- function(path, h5, reader) {
    callr::r(
        function(path, h5, reader, mae_values, dev_path) {
            if (is.null(dev_path)) loadNamespace("ScIGMA") else pkgload::load_all(dev_path, quiet = TRUE)
            stopifnot(!file.exists(h5))
            environment(mae_values) <- globalenv()
            read <- switch(reader, archive = asNamespace("ScIGMA")$load_scigma_mae, rds = readRDS)
            mae_values(read(path))
        },
        args = list(path = path, h5 = h5, reader = reader, mae_values = mae_values, dev_path = scigma_dev_path())
    )
}

temporary_h5 <- function() {
    h5 <- tempfile("upload_", fileext = ".h5")
    file.copy(system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA", mustWork = TRUE), h5)
    h5
}

test_that("an exported object is complete in a new session, without the file it was read from", {
    h5 <- temporary_h5()
    mae <- read_tapestri_h5(h5, "example")$mae
    expected <- mae_values(mae)
    # The five assays of the variants and the empty droplets are there to be lost
    expect_setequal(names(expected$assays$dna_variants), c("vaf", "gt", "dp", "gq", "variant_filter_mask"))
    expect_gt(length(expected$metadata$empty_drops_mtx), 0)

    archive <- tempfile(fileext = ".zip")
    expect_identical(basename(save_scigma_mae(mae, archive)), basename(archive))
    rds <- tempfile(fileext = ".rds")
    saveRDS(mae, rds)
    unlink(h5)
    expect_false(file.exists(h5))

    expect_identical(in_new_session(archive, h5, "archive"), expected)
    # What the application did until 0.99.22 fails here: the test can see the defect
    expect_error(in_new_session(rds, h5, "rds"))
})

test_that("an object that was filtered and imputed by COMPASS is exported with its results", {
    h5 <- temporary_h5()
    obj <- read_tapestri_h5(h5, "example")
    vep <- readRDS(system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA", mustWork = TRUE))
    obj <- filter_annotate_variants(obj, min_cell_pt = 50, min_mut_cell_pt = 1, annotation = vep)
    obj <- select_variants(obj, c(
        "TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T",
        "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG"
    ))
    utils::capture.output(obj <- run_compass_inference(obj, chains = 1L, chain_length = 50L, seed = 42L))
    expected <- mae_values(obj$mae)
    expect_true("compass_imputed" %in% names(expected$assays$dna_variants))
    expect_false(is.null(expected$metadata$compass))

    archive <- tempfile(fileext = ".zip")
    save_scigma_mae(obj$mae, archive)
    unlink(h5)
    expect_identical(in_new_session(archive, h5, "archive"), expected)
})

test_that("a DNA file without proteins is exported, NULL metadata included", {
    h5 <- temporary_h5()
    mae <- read_tapestri_h5(h5, "example", omic_type = "DNA")$mae
    expected <- mae_values(mae)
    expect_true("empty_drops_mtx" %in% names(expected$metadata))
    archive <- tempfile(fileext = ".zip")
    save_scigma_mae(mae, archive)
    unlink(h5)
    loaded <- load_scigma_mae(archive)
    expect_identical(mae_values(loaded), expected)
    expect_s4_class(loaded, "MultiAssayExperiment")
})

test_that("matrices without rows or columns are exported", {
    mae <- read_tapestri_h5(temporary_h5(), "example")$mae
    metadata <- S4Vectors::metadata(mae)
    metadata$empty_drops_mtx <- metadata$empty_drops_mtx[, 0, drop = FALSE]
    S4Vectors::metadata(mae) <- metadata
    mae[["dna_variants"]] <- mae[["dna_variants"]][0, , drop = FALSE]
    archive <- tempfile(fileext = ".zip")
    save_scigma_mae(mae, archive)
    expect_identical(mae_values(load_scigma_mae(archive)), mae_values(mae))
})

test_that("an extracted archive can be kept and opened again, and nothing is overwritten", {
    mae <- read_tapestri_h5(temporary_h5(), "example", omic_type = "DNA")$mae
    archive <- tempfile(fileext = ".zip")
    before <- list.files(tempdir(), pattern = "^scigma_mae_save_")
    save_scigma_mae(mae, archive)
    expect_identical(list.files(tempdir(), pattern = "^scigma_mae_save_"), before)

    kept <- tempfile("kept_")
    first <- load_scigma_mae(archive, dir = kept)
    unlink(archive)
    expect_identical(mae_values(load_scigma_mae(kept)), mae_values(first))

    save_scigma_mae(first, archive) # an object that was loaded can be saved again
    expect_error(load_scigma_mae(archive, dir = kept), "not empty")
    expect_identical(mae_values(load_scigma_mae(archive)), mae_values(mae))
})

test_that("a wrong input gives an error that says what is expected", {
    expect_error(save_scigma_mae(list(), tempfile()), "MultiAssayExperiment")
    mae <- origin_module_object()$mae
    expect_error(save_scigma_mae(mae, file.path(tempfile(), "a.zip")), "does not exist")
    expect_error(save_scigma_mae(mae, NA_character_), "path of the archive")
    expect_error(load_scigma_mae(tempfile()), "existing archive")
    rds <- tempfile(fileext = ".rds")
    saveRDS(1, rds)
    expect_error(load_scigma_mae(rds), "Not an archive of ScIGMA")
    empty <- tempfile()
    dir.create(empty)
    expect_error(load_scigma_mae(empty), "Not an archive of ScIGMA")
    saveRDS(list(format = 99, ScIGMA_version = "9.9.9"), file.path(empty, "mae.rds"))
    expect_error(load_scigma_mae(empty), "more recent version of ScIGMA \\(9.9.9\\)")
})

test_that("the Download tab gives an archive that does not need the uploaded file", {
    h5 <- temporary_h5()
    obj <- read_tapestri_h5(h5, "example")
    genotypes <- as.matrix(SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt"))
    wd <- getwd()
    archive <- tempfile(fileext = ".zip")
    run_download(obj, function(env) {
        downloads <- with(env, {
            session$setInputs(export_omics_selection = "metadata", export_use_compass_clones = FALSE)
            list(mae = output$btn_download_mae, csv = output$btn_download_csv)
        })
        expect_match(basename(downloads$mae), "^ScIGMA_MAE_[0-9]{8}_[0-9]{4}\\.zip$")
        expect_true("metadata_cells.csv" %in% list.files(unzip_export(downloads$csv)))
        file.copy(downloads$mae, archive)
    })
    expect_identical(getwd(), wd)
    unlink(h5)
    read <- in_new_session(archive, h5, "archive")
    expect_identical(read$assays$dna_variants$gt, genotypes)
    expect_identical(read$colData$DNA_Clone, rep("Unassigned", ncol(genotypes)))
    expect_false(is.null(read$metadata$ScIGMA_run$ScIGMA_version))
})
