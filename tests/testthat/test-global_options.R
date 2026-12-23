# ScIGMA leaves the options of the R session as it found them.

test_that("reading a file changes no option", {
    h5 <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA", mustWork = TRUE)
    before <- options()
    block_size <- DelayedArray::getAutoBlockSize()
    read_tapestri_h5(h5, "example")
    expect_identical(options()[names(before)], before)
    expect_null(getOption("DelayedArray.block.size"))
    expect_identical(DelayedArray::getAutoBlockSize(), block_size)
    expect_false("block.size" %in% names(formals(read_tapestri_h5)))
})

test_that("the NSP normalization restores the progress bar option, also after an error", {
    withr::defer(pbapply::pboptions(previous))
    previous <- pbapply::pboptions(type = "none")
    nsp <- NSP$new()
    signal_and_background <- nsp$.__enclos_env__$private$cell_signal_and_background
    set.seed(1)
    asinh_reads <- matrix(c(rnorm(40, 1, 0.2), rnorm(40, 5, 0.2)), nrow = 2, byrow = FALSE)
    utils::capture.output(signal_and_background(asinh_reads))
    expect_identical(pbapply::pboptions()$type, "none")
    utils::capture.output(expect_error(signal_and_background(matrix(Inf, 2, 4))))
    expect_identical(pbapply::pboptions()$type, "none")
})

# Starts the application, or another one, in a new process, stops it at once and gives
# the upload limit before, during and after
upload_limit_of_a_run <- function(user_limit = NULL, fail = FALSE) {
    callr::r(
        function(user_limit, fail, dev_path) {
            if (is.null(dev_path)) loadNamespace("ScIGMA") else pkgload::load_all(dev_path, quiet = TRUE)
            options(shiny.maxRequestSize = user_limit)
            limit <- function() getOption("shiny.maxRequestSize")
            during <- NULL
            on_start <- function() {
                during <<- limit()
                if (fail) stop("the function of the user fails")
                later::later(function() shiny::stopApp("stopped"), 0.2)
            }
            app <- asNamespace("ScIGMA")$run_app(onStart = on_start)
            built <- limit()
            result <- tryCatch(
                shiny::runApp(app, launch.browser = FALSE, quiet = TRUE),
                error = function(e) conditionMessage(e)
            )
            list(built = built, during = during, after = limit(), result = result)
        },
        args = list(user_limit = user_limit, fail = fail, dev_path = scigma_dev_path())
    )
}

test_that("the upload limit is raised while the application runs, and only then", {
    run <- upload_limit_of_a_run()
    expect_identical(run$result, "stopped")
    expect_null(run$built)
    expect_identical(run$during, 2048 * 1024^2)
    expect_null(run$after)
})

test_that("an upload limit set by the user is kept", {
    run <- upload_limit_of_a_run(user_limit = 1234)
    expect_identical(run[c("built", "during", "after")], list(built = 1234, during = 1234, after = 1234))
})

test_that("the upload limit is restored when the application fails to start", {
    run <- upload_limit_of_a_run(fail = TRUE)
    expect_match(run$result, "the function of the user fails")
    expect_identical(run$during, 2048 * 1024^2)
    expect_null(run$after)
})
