# Portable copy of the MultiAssayExperiment of an analysis.
#
# The matrices read by read_tapestri_h5() stay in the .h5 file: an object saved
# with saveRDS() only holds the path of that file, which the application deletes
# at the end of the session. The functions below write the matrices themselves.
# `MultiAssayExperiment::saveHDF5MultiAssayExperiment()` is not used: it handles
# the first assay of each experiment only, and not the matrices of the metadata.

# Version of the layout of the archive, and its description file
mae_archive_format <- 1L
mae_archive_index <- "mae.rds"

#' Save the data of an analysis in a portable archive
#'
#' @description
#' Writes a `MultiAssayExperiment` of ScIGMA, with all its matrices, in one
#' `.zip` archive that does not depend on the `.h5` file the data were read from.
#' [load_scigma_mae()] reads it back. This is the archive that the Download tab
#' of the application gives.
#'
#' @details
#' `saveRDS()` is not enough for these objects: their matrices are read lazily
#' from the `.h5` file, and the `.rds` file only keeps the path of that file. The
#' archive holds every assay of every experiment and the matrices of the metadata
#' (the empty droplets) as HDF5 files, and the annotations of the cells and of
#' the features, the sample map and the other metadata as R data.
#'
#' The matrices are written block by block
#' (see [DelayedArray::setAutoBlockSize()]), so that they are never entirely in
#' memory. The files are prepared in the temporary directory of the session,
#' which needs the room for them.
#'
#' @param mae A `MultiAssayExperiment` whose experiments are
#'   `SummarizedExperiment` objects, such as `obj$mae`, see [ScIGMA_object].
#' @param file Path of the archive to write (`.zip`). An existing file is
#'   replaced.
#' @return The path of the archive, invisibly.
#' @seealso [load_scigma_mae()]
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' archive <- tempfile(fileext = ".zip")
#' save_scigma_mae(obj$mae, archive)
#'
#' mae <- load_scigma_mae(archive)
#' mae
#' @export
save_scigma_mae <- function(mae, file) {
    check_mae_to_save(mae, file)
    root <- tempfile("scigma_mae_save_")
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE), add = TRUE)

    # The experiments, one directory each
    experiments <- as.list(MultiAssayExperiment::experiments(mae))
    directories <- sprintf("experiment_%02d", seq_along(experiments))
    for (i in seq_along(experiments)) {
        HDF5Array::saveHDF5SummarizedExperiment(
            experiments[[i]],
            dir = file.path(root, directories[[i]]),
            verbose = FALSE
        )
    }

    # What is not a matrix
    metadata <- write_metadata_matrices(S4Vectors::metadata(mae), file.path(root, "metadata.h5"))
    saveRDS(
        list(
            format = mae_archive_format,
            ScIGMA_version = as.character(utils::packageVersion("ScIGMA")),
            experiments = stats::setNames(directories, names(experiments)),
            colData = SummarizedExperiment::colData(mae),
            sampleMap = MultiAssayExperiment::sampleMap(mae),
            metadata = metadata$metadata,
            metadata_datasets = metadata$datasets
        ),
        file.path(root, mae_archive_index)
    )

    # The HDF5 files are already compressed
    file <- file.path(normalizePath(dirname(file)), basename(file))
    zip::zip(file, files = list.files(root), root = root, compression_level = 1)
    invisible(file)
}

#' Check the arguments of save_scigma_mae()
#'
#' @param mae,file See [save_scigma_mae()].
#' @return `NULL`, invisibly; an error when an argument cannot be used.
#' @noRd
check_mae_to_save <- function(mae, file) {
    if (!inherits(mae, "MultiAssayExperiment")) {
        stop("`mae` must be a MultiAssayExperiment, such as `obj$mae`.", call. = FALSE)
    }
    if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
        stop("`file` must be the path of the archive to write.", call. = FALSE)
    }
    if (dir.exists(file)) {
        stop("`file` must be the path of the archive to write, not a directory: ", file, call. = FALSE)
    }
    if (!dir.exists(dirname(file))) {
        stop("The directory of `file` does not exist: ", dirname(file), call. = FALSE)
    }
    experiments <- as.list(MultiAssayExperiment::experiments(mae))
    supported <- vapply(experiments, methods::is, logical(1), class2 = "SummarizedExperiment")
    if (!all(supported)) {
        stop(
            "Only SummarizedExperiment experiments can be saved, not: ",
            paste(names(experiments)[!supported], collapse = ", "),
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Write the matrices of the metadata of a MultiAssayExperiment
#'
#' @param metadata List. The metadata.
#' @param h5_path Path of the HDF5 file to write (only when there is a matrix).
#' @return A list: `metadata`, in which the matrices are replaced by `NULL`, and
#'   `datasets`, the position in `metadata` of each dataset of the file, by name.
#' @noRd
write_metadata_matrices <- function(metadata, h5_path) {
    delayed <- which(vapply(metadata, methods::is, logical(1), class2 = "DelayedArray"))
    datasets <- list()
    for (i in delayed) {
        # HDF5 has no use for a matrix without values: it stays with the R data
        if (length(metadata[[i]]) == 0L) {
            metadata[[i]] <- as.matrix(metadata[[i]])
            next
        }
        dataset <- sprintf("metadata_%02d", i)
        HDF5Array::writeHDF5Array(
            metadata[[i]],
            filepath = h5_path,
            name = dataset,
            with.dimnames = TRUE,
            verbose = FALSE
        )
        datasets[[dataset]] <- i
        metadata[i] <- list(NULL) # keeps the place of the element
    }
    list(metadata = metadata, datasets = datasets)
}

#' Load the data saved by ScIGMA
#'
#' @description
#' Reads the `.zip` archive written by [save_scigma_mae()] or downloaded from the
#' Download tab of the application (MultiAssayExperiment). The archive is
#' extracted by the function, and the `.h5` file of the analysis is not needed.
#'
#' @details
#' The matrices are read lazily from the extracted files, as they are in the
#' application: `dir` must exist for as long as the object is used. By default it
#' is a temporary directory, deleted at the end of the R session; the archive
#' stays and can be loaded again. Give `dir` to keep the extracted files, and
#' give that directory as `file` to open them again without the archive.
#'
#' @param file Path of the archive (`.zip`), or of a directory in which an
#'   archive was extracted.
#' @param dir Directory in which the archive is extracted. It is created; an
#'   existing directory must be empty. Not used when `file` is a directory.
#' @return The `MultiAssayExperiment`, with HDF5-backed matrices.
#' @seealso [save_scigma_mae()]
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' archive <- tempfile(fileext = ".zip")
#' save_scigma_mae(obj$mae, archive)
#'
#' # The extracted files are kept in `extracted`, which can be opened again
#' extracted <- tempfile("my_analysis_")
#' mae <- load_scigma_mae(archive, dir = extracted)
#' same_mae <- load_scigma_mae(extracted)
#' SummarizedExperiment::assay(same_mae[["dna_variants"]], "gt")[1:3, 1:2]
#' @export
load_scigma_mae <- function(file, dir = tempfile("scigma_mae_")) {
    if (!is.character(file) || length(file) != 1L || is.na(file) || !file.exists(file)) {
        stop("`file` must be the path of an existing archive (.zip).", call. = FALSE)
    }
    root <- if (dir.exists(file)) file else extract_mae_archive(file, dir)
    root <- normalizePath(root)
    index <- read_mae_index(root, file)

    experiments <- lapply(index$experiments, function(directory) {
        HDF5Array::loadHDF5SummarizedExperiment(file.path(root, directory))
    })
    metadata <- index$metadata
    for (dataset in names(index$metadata_datasets)) {
        metadata[[index$metadata_datasets[[dataset]]]] <- HDF5Array::HDF5Array(
            file.path(root, "metadata.h5"),
            dataset
        )
    }
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = experiments,
        colData = index$colData,
        sampleMap = index$sampleMap,
        metadata = metadata
    )
}

#' Extract an archive of save_scigma_mae()
#'
#' @param file,dir See [load_scigma_mae()].
#' @return `dir`; an error when `file` is not an archive or `dir` is not empty.
#' @noRd
extract_mae_archive <- function(file, dir) {
    if (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir) || utils::file_test("-f", dir)) {
        stop("`dir` must be the path of a directory, new or empty.", call. = FALSE)
    }
    entries <- tryCatch(zip::zip_list(file)$filename, error = function(e) character())
    if (!mae_archive_index %in% entries) {
        stop_not_mae_archive(file)
    }
    if (dir.exists(dir) && length(list.files(dir, all.files = TRUE, no.. = TRUE)) > 0L) {
        stop(
            "The directory `dir` is not empty: ", dir,
            ". To open an archive that was extracted there, give it as `file`.",
            call. = FALSE
        )
    }
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    zip::unzip(file, exdir = dir)
    dir
}

#' Read the description file of an extracted archive
#'
#' @param root Directory of the extracted archive.
#' @param file Path given by the user, for the messages.
#' @return The list written by [save_scigma_mae()].
#' @noRd
read_mae_index <- function(root, file) {
    path <- file.path(root, mae_archive_index)
    if (!file.exists(path)) {
        stop_not_mae_archive(file)
    }
    index <- readRDS(path)
    if (!is.list(index) || !is.numeric(index$format)) {
        stop_not_mae_archive(file)
    }
    if (index$format > mae_archive_format) {
        stop(
            "This archive was written by a more recent version of ScIGMA (",
            index$ScIGMA_version, "): update the package to read it.",
            call. = FALSE
        )
    }
    index
}

#' Error of a file that is not an archive of save_scigma_mae()
#'
#' @param file Path given by the user.
#' @noRd
stop_not_mae_archive <- function(file) {
    stop(
        "Not an archive of ScIGMA: ", file,
        ". It must come from save_scigma_mae() or from the Download tab ",
        "(MultiAssayExperiment); an .rds file is read with readRDS().",
        call. = FALSE
    )
}
