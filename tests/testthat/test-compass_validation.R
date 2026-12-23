# The parameters of COMPASS are checked by the exported function, by the internal
# R function that the background job calls, and by the C++ interface.

wrong_counts <- list(
    zero = 0L, negative = -1L, missing = NA_integer_, not_a_number = NaN, infinite = Inf,
    fraction = 1.5, too_large = 2^31, several = 1:2, none = integer(), null = NULL,
    text = "2", logical = TRUE
)

test_that("a count is a single whole number within its range", {
    for (case in names(wrong_counts)) {
        expect_error(check_count(wrong_counts[[case]], "chains"), "`chains` must be a single whole number from 1 to", info = case)
    }
    expect_identical(check_count(3, "chains"), 3L)
    expect_identical(check_count(.Machine$integer.max, "chain_length"), .Machine$integer.max)
    expect_identical(check_count(1000, "chains", max_compass_chains), 1000L)
    expect_error(check_count(1001, "chains", max_compass_chains), "from 1 to 1000")
})

test_that("run_compass_inference() refuses wrong parameters before it reads the data", {
    # Not a ScIGMA_object: an error about it would mean that the check came too late
    for (case in names(wrong_counts)) {
        expect_error(run_compass_inference(NULL, chains = wrong_counts[[case]]), "`chains` must be", info = case)
        expect_error(run_compass_inference(NULL, chain_length = wrong_counts[[case]]), "`chain_length` must be", info = case)
    }
    expect_error(run_compass_inference(NULL, chains = 1e6), "`chains` must be")
    for (sex in list("Male", "f", "", NA_character_, NULL, 1, c("female", "male"), factor("male"))) {
        expect_error(run_compass_inference(NULL, patient_sex = sex), "`patient_sex` must be \"female\" or \"male\"")
    }
})

test_that("run_compass_mcmc() refuses them too, for the background job", {
    inputs <- synthetic_compass_inputs()
    run <- function(...) do.call(run_compass_mcmc, utils::modifyList(inputs, list(...)))
    expect_error(run(chains = 0L), "`chains` must be")
    expect_error(run(chain_length = 0L), "`chain_length` must be")
    expect_error(run(patient_sex = "unknown"), "`patient_sex` must be")
})

# Valid arguments of the C++ function
cpp_arguments <- function() {
    inputs <- synthetic_compass_inputs()
    list(
        ref_counts = inputs$variant_matrices$REF,
        alt_counts = inputs$variant_matrices$ALT,
        genotypes = inputs$variant_matrices$GT,
        locus_region_mapping = as.integer(inputs$locus_regions),
        region_counts = inputs$region_matrix,
        locus_names = inputs$locus_names,
        locus_chromosomes = inputs$locus_chromosomes,
        region_names = inputs$region_names,
        region_chromosomes = inputs$region_chromosomes,
        cell_names = colnames(inputs$variant_matrices$REF),
        output_prefix = tempfile("compass_cpp_"),
        n_chains = 1L, chain_length = 10L, use_cna = TRUE, sex = "female", seed = 1L
    )
}

# Direct call of the C++ function, with valid arguments except those given
call_cpp <- function(...) {
    args <- cpp_arguments()
    changed <- list(...)
    args[names(changed)] <- changed
    utils::capture.output(status <- do.call(run_compass_inference_cpp, args))
    status
}

test_that("the C++ interface gives an R error for a wrong parameter", {
    expect_identical(call_cpp(), 0L)
    expect_error(call_cpp(n_chains = 0L), "number of chains must be at least 1")
    expect_error(call_cpp(n_chains = -3L), "number of chains must be at least 1")
    expect_error(call_cpp(n_chains = NA_integer_), "number of chains must be at least 1")
    expect_error(call_cpp(chain_length = 0L), "length of the chains must be at least 1")
    expect_error(call_cpp(chain_length = NA_integer_), "length of the chains must be at least 1")
    expect_error(call_cpp(sex = "x"), "sex must be")
    expect_error(call_cpp(seed = -1L), "seed must be")
})

test_that("the C++ interface gives an R error for inputs that do not fit together", {
    inputs <- synthetic_compass_inputs()
    genotypes <- inputs$variant_matrices$GT
    cells <- colnames(inputs$variant_matrices$REF)
    regions <- as.integer(inputs$locus_regions)
    expect_error(call_cpp(genotypes = genotypes[, -1]), "genotype matrices")
    expect_error(call_cpp(genotypes = genotypes[-1, ]), "genotype matrices")
    expect_error(call_cpp(locus_region_mapping = regions[-1]), "One region index and one name")
    expect_error(call_cpp(locus_region_mapping = replace(regions, 1, NA)), "missing or negative")
    expect_error(call_cpp(locus_region_mapping = replace(regions, 1, -1L)), "missing or negative")
    expect_error(call_cpp(locus_names = inputs$locus_names[-1]), "One region index and one name")
    expect_error(call_cpp(locus_chromosomes = inputs$locus_chromosomes[-1]), "One chromosome is required per variant")
    expect_error(call_cpp(region_names = inputs$region_names[-1]), "per region")
    expect_error(call_cpp(region_chromosomes = inputs$region_chromosomes[-1]), "per region")
    expect_error(call_cpp(cell_names = cells[-1]), "One name is required per cell")
    none <- matrix(0L, nrow = 0, ncol = length(cells))
    expect_error(call_cpp(ref_counts = none, alt_counts = none, genotypes = none), "At least one variant")
})

test_that("the best chain is the one with the highest valid score, and there must be one", {
    expect_identical(select_best_chain(c(-30, -10, -20)), 1L)
    expect_identical(select_best_chain(c(-10, -10)), 0L) # the first of two equal scores
    expect_identical(select_best_chain(c(NaN, -Inf, -50, Inf, NA)), 2L)
    for (scores in list(numeric(), NaN, NA_real_, -Inf, Inf, c(NaN, -Inf))) {
        expect_error(select_best_chain(scores), "no chain gave a tree with a valid score")
    }
})

test_that("the shortest chain is accepted", {
    expect_identical(call_cpp(chain_length = 1L), 0L)
    expect_identical(call_cpp(chain_length = 1L, n_chains = 3L, sex = "male"), 0L)
})

test_that("a run does not change the OpenMP setting of the session, and respects it", {
    limit <- compass_threads(100000L) # the setting of the session; 1 without OpenMP
    expect_identical(compass_threads(1L), 1L)
    expect_identical(call_cpp(n_chains = 1L), 0L)
    expect_identical(compass_threads(100000L), limit)
    expect_identical(call_cpp(n_chains = 3L), 0L)
    expect_identical(compass_threads(100000L), limit)

    # In a process where the user allows one thread, several chains run in one thread
    threads <- callr::r(
        function(dev_path) {
            if (is.null(dev_path)) loadNamespace("ScIGMA") else pkgload::load_all(dev_path, quiet = TRUE)
            asNamespace("ScIGMA")$compass_threads(8L)
        },
        args = list(dev_path = scigma_dev_path()),
        env = c(callr::rcmd_safe_env(), OMP_NUM_THREADS = "1")
    )
    expect_identical(threads, 1L)
})

test_that("runs with more, then fewer chains follow each other in a session", {
    # OpenMP ends the threads that it no longer needs, which stopped R under Windows
    # (x86_64). In a new process, so that a crash is a failure of this test only.
    status <- callr::r(
        function(dev_path, args) {
            if (is.null(dev_path)) loadNamespace("ScIGMA") else pkgload::load_all(dev_path, quiet = TRUE)
            vapply(c(3L, 2L, 1L, 4L, 2L), function(n_chains) {
                args$n_chains <- n_chains
                utils::capture.output(status <- do.call(asNamespace("ScIGMA")$run_compass_inference_cpp, args))
                status
            }, integer(1))
        },
        args = list(dev_path = scigma_dev_path(), args = cpp_arguments())
    )
    expect_identical(status, rep(0L, 5))
})
