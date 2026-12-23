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

#' Check the title of a figure
#'
#' @param x,name See [check_number()].
#' @return `x`, invisibly; an error when there are several labels.
#' @noRd
check_label <- function(x, name) {
    if (length(x) > 1L && !is.call(x)) {
        stop(sprintf("`%s` must be a single label.", name), call. = FALSE)
    }
    invisible(x)
}

#' Give the labels of a factor
#'
#' The clones of the object are a factor: used as an index, a clone taken from it would be read as its code.
#'
#' @param x Value of an argument that names clones.
#' @return The labels when `x` is a factor, `x` otherwise.
#' @noRd
factor_labels <- function(x) {
    if (is.factor(x)) as.character(x) else x
}

#' Check values typed in the application, before a step that is not run by scigma_run_step()
#'
#' @param checks Calls of the check functions. A numeric input can be empty, or out of its bounds when it is typed.
#' @return `TRUE`, or `FALSE` after a notification with the message of the first check that fails.
#' @noRd
input_accepted <- function(checks) {
    tryCatch(
        {
            force(checks)
            TRUE
        },
        error = function(e) {
            shiny::showNotification(conditionMessage(e), type = "error")
            FALSE
        }
    )
}

#' Run a step that changes the object, and undo the changes when it fails
#'
#' @param obj A `ScIGMA_object`, modified in place by `expr`.
#' @param fields Names of the fields that `expr` may change.
#' @param expr Expression, evaluated in the calling function.
#' @return The value of `expr`.
#' @noRd
undo_on_error <- function(obj, fields, expr) {
    saved <- mget(fields, envir = obj)
    done <- FALSE
    on.exit(if (!done) for (field in fields) assign(field, saved[[field]], envir = obj))
    value <- force(expr)
    done <- TRUE
    value
}

#' Check the thresholds of the filter of the variants
#'
#' The application calls it before it removes the results of the previous filter.
#'
#' @param min_dp,min_gq,vaf_ref,vaf_hom,vaf_het,min_cell_pt,min_mut_cell_pt See [filter_annotate_variants()].
#' @return `NULL`, invisibly; an error when one is wrong.
#' @noRd
check_filter_thresholds <- function(min_dp, min_gq, vaf_ref, vaf_hom, vaf_het, min_cell_pt, min_mut_cell_pt) {
    check_number(min_dp, "min_dp")
    check_number(min_gq, "min_gq")
    check_number(vaf_ref, "vaf_ref", max = 100)
    check_number(vaf_hom, "vaf_hom", max = 100)
    check_number(vaf_het, "vaf_het", max = 100)
    check_number(min_cell_pt, "min_cell_pt", max = 100)
    check_number(min_mut_cell_pt, "min_mut_cell_pt", max = 100)
    invisible(NULL)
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
#' @param use_compass Logical. The figure shows the genotypes of COMPASS (when it has been run).
#' @return `x`, invisibly; an error unless they are row names of the DNA assays, each given once, and
#'   variants for which COMPASS inferred a genotype when the figure shows them.
#' @noRd
check_variants <- function(obj, x, name, several = FALSE, use_compass = FALSE) {
    check_strings(x, name, rownames(obj$mae[["dna_variants"]]), several = several, what = "variants")
    if (anyDuplicated(x)) {
        stop(sprintf("Each variant of `%s` must be given once.", name), call. = FALSE)
    }
    # A variant that COMPASS was not given has no inferred genotype: every cell would be shown as missing
    inferred <- if (isTRUE(use_compass)) S4Vectors::metadata(obj$mae)$compass$target_variants
    if (!is.null(inferred) && !all(x %in% inferred)) {
        stop(
            sprintf("COMPASS was not given these variants of `%s`: %s. ", name, shorten_list(setdiff(x, inferred))),
            "`use_compass = FALSE` shows their native genotypes.",
            call. = FALSE
        )
    }
    invisible(x)
}

#' Check that the variants were annotated
#'
#' @param obj A `ScIGMA_object` with DNA assays.
#' @return `obj`, invisibly; an error when [filter_annotate_variants()] was not run.
#' @noRd
check_annotated_variants <- function(obj) {
    if (nrow(obj$mae[["dna_variants"]]) == 0L) {
        stop(
            "No variant is left after the filters: use less strict thresholds in `filter_annotate_variants()`.",
            call. = FALSE
        )
    }
    annotation <- colnames(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))
    if (!all(c("gene", "variant_id") %in% annotation)) {
        stop("Filter and annotate the variants first, see `filter_annotate_variants()`.", call. = FALSE)
    }
    invisible(obj)
}

#' Check that variants were selected
#'
#' @param obj A `ScIGMA_object`.
#' @return `obj`, invisibly; an error when [select_variants()] was not run.
#' @noRd
check_selected_variants <- function(obj) {
    if (is.null(obj$variants.filtered)) {
        stop("Select the variants first, see `select_variants()`.", call. = FALSE)
    }
    invisible(obj)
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
