# The DSB and NSP normalizations give negative abundances: log1p() is not defined at -1 and below, and
# the cells were missing from the biplot, and so from the gates drawn on it

test_that("the logarithm of the biplot is log1p() for the positive values and its mirror for the others", {
    x <- c(-3, -1, -0.5, 0, 0.5, 1, 10)
    y <- signed_log1p(x)
    expect_equal(y[x >= 0], log1p(x[x >= 0]))
    expect_equal(y[x < 0], -log1p(-x[x < 0]))
    expect_true(all(is.finite(y)))
    expect_false(is.unsorted(y, strictly = TRUE)) # the order of the cells is kept
    expect_identical(signed_log1p(NA_real_), NA_real_)
})

negative_object <- function() {
    obj <- origin_module_object()
    abundance <- rbind(P1 = c(-4, -1, -0.5, 0, 1, 2, 3, 4), P2 = c(5, 4, 3, 2, 1, 0, -1, -2), P3 = 1:8)
    colnames(abundance) <- paste0("c", 1:8)
    proteins <- obj$mae[["proteins"]]
    SummarizedExperiment::assay(proteins, "normalized") <- abundance
    mae <- obj$mae
    mae[["proteins"]] <- proteins
    obj$mae <- mae
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    obj
}

test_that("generate_protein_biplot() draws every cell with the log scales", {
    built <- plotly::plotly_build(generate_protein_biplot(negative_object(), "P1", "P2", logx = TRUE, logy = TRUE))
    points <- built$x$data[[1]]
    expect_equal(as.numeric(points$x), signed_log1p(c(-4, -1, -0.5, 0, 1, 2, 3, 4)))
    expect_equal(as.numeric(points$y), signed_log1p(c(5, 4, 3, 2, 1, 0, -1, -2)))
    expect_true(all(is.finite(unlist(built$x$layout$xaxis$range))))
})

test_that("the biplot of the application draws every cell with the log scales", {
    input <- list(xvar = "P1", yvar = "P2", logx = TRUE, logy = TRUE)
    drawn <- protein_biplot_data(input, negative_object(), 1:8)
    expect_identical(drawn$custom_id, 1:8)
    expect_true(all(is.finite(drawn$x)) && all(is.finite(drawn$y)))
    expect_equal(drawn$x[5:8], log1p(1:4)) # unchanged for the positive values
})
