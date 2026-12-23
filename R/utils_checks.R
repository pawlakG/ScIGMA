# Checks of the arguments of the exported functions. They are made in the functions themselves, so that a
# script gets the same protection as the application, whose inputs are already restricted. Each check stops
# with a message that names the argument and says what it accepts, and returns the value invisibly.

#' Check that an argument is a ScIGMA object
#'
#' @param obj Value to check.
#' @param experiment Character or `NULL`. Name of an experiment that the object must hold.
#' @return `obj`, invisibly.
#' @noRd
check_scigma_object <- function(obj, experiment = NULL) {
    if (!inherits(obj, "ScIGMA_object")) {
        stop("`obj` must be a ScIGMA_object, as `read_tapestri_h5()` returns.", call. = FALSE)
    }
    if (!is.null(experiment) && (is.null(obj$mae) || !experiment %in% names(obj$mae))) {
        stop(sprintf("The object has no `%s` experiment.", experiment), call. = FALSE)
    }
    invisible(obj)
}

#' Check a number
#'
#' @param x Value to check.
#' @param name Character. Name of the argument, for the message.
#' @param min,max Numeric. Range of the values accepted, bounds included.
#' @param positive Logical. Refuse 0 (with `min = 0`).
#' @param infinite Logical. Accept `Inf`.
#' @return `x`, invisibly; an error unless it is a single number of the range.
#' @noRd
check_number <- function(x, name, min = 0, max = Inf, positive = FALSE, infinite = FALSE) {
    valid <- is.numeric(x) && length(x) == 1L && !is.na(x) && (infinite || is.finite(x)) &&
        x >= min && x <= max && (!positive || x > 0)
    if (!valid) {
        accepted <- if (positive) {
            "a single positive number"
        } else if (is.finite(max)) {
            sprintf("a single number from %s to %s", format(min), format(max))
        } else {
            sprintf("a single number, at least %s", format(min))
        }
        stop(sprintf("`%s` must be %s.", name, accepted), call. = FALSE)
    }
    invisible(x)
}

#' Check a count
#'
#' @param x,name See [check_number()].
#' @param max Integer. Largest value accepted.
#' @param min Integer. Smallest value accepted.
#' @return `x` as an integer; an error unless it is a single whole number of the range.
#' @noRd
check_count <- function(x, name, max = .Machine$integer.max, min = 1L) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < min || x > max || x != round(x)) {
        stop(sprintf("`%s` must be a single whole number from %d to %d.", name, min, max), call. = FALSE)
    }
    invisible(as.integer(x))
}

#' Check a switch
#'
#' Anything else than `TRUE` would otherwise be read as `FALSE`, or the reverse.
#'
#' @param x,name See [check_number()].
#' @return `x`, invisibly; an error unless it is `TRUE` or `FALSE`.
#' @noRd
check_flag <- function(x, name) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
        stop(sprintf("`%s` must be TRUE or FALSE.", name), call. = FALSE)
    }
    invisible(x)
}

#' Check a character string, or several
#'
#' @param x,name See [check_number()].
#' @param choices Character vector of the values accepted, or `NULL` for any.
#' @param several Logical. Accept more than one value.
#' @param what Character. What the values are, for the message about the unknown ones.
#' @return `x`, invisibly; an error unless it is made of (known) strings.
#' @noRd
check_strings <- function(x, name, choices = NULL, several = FALSE, what = "values") {
    if (!is.character(x) || length(x) == 0L || anyNA(x) || (!several && length(x) != 1L)) {
        accepted <- if (several) "a character vector, without missing value" else "a single character string"
        stop(sprintf("`%s` must be %s.", name, accepted), call. = FALSE)
    }
    unknown <- if (is.null(choices)) character(0) else setdiff(x, choices)
    if (length(unknown) > 0L) {
        stop(
            sprintf(
                "Unknown %s in `%s`: %s (available: %s).",
                what, name, shorten_list(unknown), shorten_list(choices)
            ),
            call. = FALSE
        )
    }
    invisible(x)
}

#' Write the first values of a list
#'
#' @param x Character vector.
#' @param n Integer. Number of values written.
#' @return A character string, which ends with "..." when values are left out.
#' @noRd
shorten_list <- function(x, n = 10L) {
    x <- unique(as.character(x))
    paste(c(utils::head(x, n), if (length(x) > n) "..."), collapse = ", ")
}

#' Check the arguments shared by the figures of the clones
#'
#' @param min_native_pct,use_compass,show_origin Arguments of the figure.
#' @return `NULL`, invisibly; an error when one is wrong.
#' @noRd
check_clone_figure <- function(min_native_pct = 0, use_compass = TRUE, show_origin = TRUE) {
    check_number(min_native_pct, "min_native_pct", max = 100)
    check_flag(use_compass, "use_compass")
    check_flag(show_origin, "show_origin")
    invisible(NULL)
}

#' Check the variants of a figure
#'
#' @param obj A `ScIGMA_object`.
#' @param x,name,several See [check_strings()].
#' @return `x`, invisibly; an error unless they are row names of the DNA assays, each given once.
#' @noRd
check_variants <- function(obj, x, name, several = FALSE) {
    check_strings(x, name, rownames(obj$mae[["dna_variants"]]), several = several, what = "variants")
    if (anyDuplicated(x)) {
        stop(sprintf("Each variant of `%s` must be given once.", name), call. = FALSE)
    }
    invisible(x)
}

#' Check a matrix of read counts, or the counts of one antibody
#'
#' @param x,name See [check_number()].
#' @param matrix Logical. A matrix is expected (a vector otherwise).
#' @return `x`, invisibly; an error unless it is numeric, not empty and without missing or infinite value.
#' @noRd
check_values <- function(x, name, matrix = FALSE) {
    if (!is.numeric(x) || length(x) == 0L || !all(is.finite(x)) || (matrix && !is.matrix(x))) {
        stop(
            sprintf(
                "`%s` must be a numeric %s, without missing or infinite value.",
                name, if (matrix) "matrix" else "vector"
            ),
            call. = FALSE
        )
    }
    invisible(x)
}
