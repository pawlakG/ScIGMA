#' Run the Shiny Application
#'
#' @details
#' The application accepts files of up to 2 GB (Shiny accepts 5 MB by default).
#' Set `options(shiny.maxRequestSize = <bytes>)` before running it for another
#' limit: a value that is already set is kept. The option is only changed while
#' the application runs.
#'
#' @param ... arguments to pass to golem_opts.
#' See `?golem::get_golem_options` for more details.
#' @inheritParams shiny::shinyApp
#'
#' @return A `shiny.appobj` representing the ScIGMA application.
#' @examples
#' if (interactive()) {
#'     run_app()
#' }
#'
#' @export
#' @importFrom shiny shinyApp
#' @importFrom golem with_golem_options
run_app <- function(
    onStart = NULL,
    options = list(),
    enableBookmarking = NULL,
    uiPattern = "/",
    ...
) {
    with_golem_options(
        app = shinyApp(
            ui = app_ui,
            server = app_server,
            onStart = with_upload_limit(onStart),
            options = options,
            enableBookmarking = enableBookmarking,
            uiPattern = uiPattern
        ),
        golem_opts = list(...)
    )
}

#' Raise the upload limit of Shiny while the application runs
#'
#' The limit is an option of the R process (`shiny.maxRequestSize`), which other
#' applications of the same process read too: it is set when the application
#' starts, unless the user has set one, and removed when it stops.
#'
#' @param on_start Function without argument or `NULL`: the `onStart` of the user,
#'   called afterwards.
#' @param limit Numeric. Largest size of a file, in bytes.
#' @return A function for the `onStart` argument of [shiny::shinyApp()].
#' @noRd
with_upload_limit <- function(on_start = NULL, limit = 2048 * 1024^2) {
    function() {
        if (is.null(getOption("shiny.maxRequestSize"))) {
            previous <- options(shiny.maxRequestSize = limit)
            # Called by onStart, so when the application stops, not a session.
            # Registered before the function of the user, which may fail.
            shiny::onStop(function() options(previous))
        }
        if (!is.null(on_start)) {
            on_start()
        }
    }
}
