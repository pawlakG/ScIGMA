// File: src/compass_rcpp.cpp
#include <Rcpp.h>
#include <algorithm>
#include <cfloat>
#include <exception>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "Inference.h"
#include "Tree.h"
#include "Scores.h"
#include "Random.h"
#include "ChainLog.h"

// Declaration of global variables required by COMPASS
int n_cells;
int n_loci;
int n_regions;
std::vector<Cell> cells;
Data data;
Params parameters;

// NEW: Configuration of hyperparameters
void init_params() {
    parameters.sequencing_error_rate = 0.02;
    parameters.omega_hom = 50.0;
    parameters.omega_het = 8.0;
    parameters.sequencing_error_rate_indel = 0.06;
    parameters.omega_hom_indel = 15.0;
    parameters.omega_het_indel = 4.0;

    parameters.prior_dropoutrate_mean = 0.05;
    parameters.prior_dropoutrate_omega = 100.0;

    parameters.theta = 6.0;
    parameters.doublet_rate = 0.08;

    parameters.use_doublets = true;
    parameters.filter_regions = true;
    parameters.filter_regions_CNLOH = true;
    parameters.verbose = true;

    parameters.node_cost = 1.0;
    parameters.CNA_cost = 85.0;
    parameters.LOH_cost = 85.0;
    parameters.mut_notAtRoot_cost = 10.0;
    parameters.mut_notAtRoot_freq_cost = 100000.0;
}

void ingest_r_data(
        Rcpp::IntegerMatrix ref_counts,
        Rcpp::IntegerMatrix alt_counts,
        Rcpp::IntegerMatrix genotypes,
        Rcpp::IntegerVector locus_region_mapping,
        Rcpp::IntegerMatrix region_counts,
        Rcpp::StringVector locus_names, // NEW
        bool use_cna
) {
    n_loci = ref_counts.nrow();
    n_cells = ref_counts.ncol();

    if ( n_loci < 1 || n_cells < 1 ) {
        throw std::runtime_error("At least one variant and one cell are required.");
    }
    if ( alt_counts.nrow() != n_loci || alt_counts.ncol() != n_cells ) {
        throw std::runtime_error("Dimensions mismatch between REF and ALT matrices.");
    }
    if ( genotypes.nrow() != n_loci || genotypes.ncol() != n_cells ) {
        throw std::runtime_error("Dimensions mismatch between REF and genotype matrices.");
    }
    if ( locus_region_mapping.size() != n_loci || locus_names.size() != n_loci ) {
        throw std::runtime_error("One region index and one name are required per variant.");
    }

    int max_region = -1;
    for ( int i = 0; i < n_loci; i++ ) {
        if ( locus_region_mapping[i] < 0 ) { // NA included (the smallest integer)
            throw std::runtime_error("The region index of a variant is missing or negative.");
        }
        if ( locus_region_mapping[i] > max_region ) {
            max_region = locus_region_mapping[i];
        }
    }

    if ( use_cna ) {
        n_regions = region_counts.nrow();
        if ( n_regions <= max_region ) {
            throw std::runtime_error("Region matrix has fewer rows than required by locus mapping.");
        }
        if ( region_counts.ncol() != n_cells ) {
            throw std::runtime_error("Dimensions mismatch between variants and regions.");
        }
    } else {
        n_regions = max_region + 1;
    }

    cells.clear();
    cells.reserve(n_cells);

    for ( int j = 0; j < n_cells; j++ ) {
        Cell c;
        c.ref_counts.reserve(n_loci);
        c.alt_counts.reserve(n_loci);
        c.genotypes.reserve(n_loci);

        for ( int i = 0; i < n_loci; i++ ) {
            c.ref_counts.push_back(ref_counts(i, j));
            c.alt_counts.push_back(alt_counts(i, j));
            c.genotypes.push_back(genotypes(i, j));
        }

        c.name = "Cell_" + std::to_string(j);

        if ( use_cna ) {
            c.region_counts.reserve(n_regions);
            int total_count = 0;
            for ( int k = 0; k < n_regions; k++ ) {
                int count = region_counts(k, j);
                c.region_counts.push_back(count);
                total_count += count;
            }
            c.total_counts = total_count;
        } else {
            c.region_counts = std::vector<int>(n_regions, 0);
            c.total_counts = 0;
        }
        cells.push_back(c);
    }

    data.locus_to_region.clear();
    for ( int i = 0; i < n_loci; i++ ) {
        data.locus_to_region.push_back(locus_region_mapping[i]);
    }

    data.region_to_loci.clear();
    data.region_to_loci.resize(n_regions);
    for ( int i = 0; i < n_loci; i++ ) {
        data.region_to_loci[data.locus_to_region[i]].push_back(i);
    }

    data.locus_to_name.clear();
    data.locus_to_chromosome.clear();
    data.locus_to_freq.clear();
    for ( int i = 0; i < n_loci; i++ ) {
        // UPDATED : Ingestion directe du nom de variant R vers le std::string C++
        data.locus_to_name.push_back(Rcpp::as<std::string>(locus_names[i]));
        data.locus_to_chromosome.push_back("1");
        data.locus_to_freq.push_back(0.0);
    }

    data.region_to_name.clear();
    data.region_to_chromosome.clear();
    for ( int k = 0; k < n_regions; k++ ) {
        data.region_to_name.push_back("Region_" + std::to_string(k));
        data.region_to_chromosome.push_back("1");
    }

    data.variant_is_SNV = std::vector<bool>(n_loci, true);
    data.region_is_reliable = std::vector<bool>(n_regions, true);
}

// Index of the chain with the best score. A score that is not finite is never
// the best; without any valid score there is no tree to return, hence an error.
// [[Rcpp::export(rng = false)]]
int select_best_chain(std::vector<double> scores) {
    double best_score = -DBL_MAX;
    int best_score_index = -1;
    for ( std::size_t i = 0; i < scores.size(); i++ ) {
        if ( best_score < scores[i] && scores[i] <= DBL_MAX ) {
            best_score = scores[i];
            best_score_index = static_cast<int>(i);
        }
    }
    if ( best_score_index < 0 ) {
        throw std::runtime_error("no chain gave a tree with a valid score.");
    }
    return best_score_index;
}

// Number of threads that run n_chains chains: one per chain, within the limit
// that OpenMP has when the function is called (OMP_NUM_THREADS, or an earlier
// omp_set_num_threads() of the user). 1 without OpenMP.
// [[Rcpp::export(rng = false)]]
int compass_threads(int n_chains) {
#ifdef _OPENMP
    return std::max(1, std::min(n_chains, omp_get_max_threads()));
#else
    return 1;
#endif
}

// The chains use their own generators (see Random.h) and never touch R's RNG,
// hence rng = false.
// [[Rcpp::export(rng = false)]]
int run_compass_inference_cpp(
        Rcpp::IntegerMatrix ref_counts,
        Rcpp::IntegerMatrix alt_counts,
        Rcpp::IntegerMatrix genotypes,
        Rcpp::IntegerVector locus_region_mapping,
        Rcpp::IntegerMatrix region_counts,
        Rcpp::StringVector locus_names,
        Rcpp::StringVector locus_chromosomes,
        Rcpp::StringVector region_names,
        Rcpp::StringVector region_chromosomes,
        Rcpp::StringVector cell_names,          // <-- NEW : Les barcodes des cellules
        std::string output_prefix,
        int n_chains = 4,
        int chain_length = 5000,
        bool use_cna = true,
        std::string sex = "female",
        int seed = 42,
        std::string progress_prefix = ""   // "" = no progress report
) {
    try {
        if ( seed < 0 ) {
            throw std::runtime_error("seed must be a non-negative integer.");
        }
        // NA_integer_ is the smallest integer, so it is rejected here too
        if ( n_chains < 1 ) {
            throw std::runtime_error("the number of chains must be at least 1.");
        }
        if ( chain_length < 1 ) {
            throw std::runtime_error("the length of the chains must be at least 1.");
        }
        if ( sex != "female" && sex != "male" ) {
            throw std::runtime_error("sex must be \"female\" or \"male\".");
        }
        init_params();
        parameters.verbose = false;
        data.sex = sex;
        int burn_in = chain_length / 2;

        ingest_r_data(
            ref_counts, alt_counts, genotypes,
            locus_region_mapping, region_counts,
            locus_names, use_cna
        );
        if ( locus_chromosomes.size() != n_loci ) {
            throw std::runtime_error("One chromosome is required per variant.");
        }
        // Without CNA the last regions may hold no variant and are not used
        if ( region_names.size() < n_regions || region_chromosomes.size() != region_names.size() ) {
            throw std::runtime_error("One name and one chromosome are required per region.");
        }
        if ( cell_names.size() != n_cells ) {
            throw std::runtime_error("One name is required per cell.");
        }

        data.locus_to_name = Rcpp::as<std::vector<std::string>>(locus_names);
        data.locus_to_chromosome = Rcpp::as<std::vector<std::string>>(locus_chromosomes);
        data.region_to_name = Rcpp::as<std::vector<std::string>>(region_names);
        data.region_to_chromosome = Rcpp::as<std::vector<std::string>>(region_chromosomes);

        for (int i = 0; i < n_cells; i++) {
            cells[i].name = Rcpp::as<std::string>(cell_names[i]);
        }

        double betabin_overdisp = parameters.omega_het;

        parameters.omega_het = std::min(parameters.omega_het, betabin_overdisp);
        parameters.omega_het_indel = std::min(
            parameters.omega_het_indel,
            betabin_overdisp
        );
        parameters.omega_het = std::min(parameters.omega_het, betabin_overdisp);
        parameters.omega_het_indel = std::min(
            parameters.omega_het_indel,
            betabin_overdisp
        );

        std::vector<double> results{};
        results.resize(n_chains);
        std::vector<Tree> best_trees{};
        best_trees.resize(n_chains);
        // Messages of each chain, printed by the main thread after the loop (see ChainLog.h)
        std::vector<std::string> chain_messages(n_chains);

        // An exception must not leave the OpenMP region (the process would end):
        // each chain keeps its own, thrown again by the main thread
        std::vector<std::exception_ptr> chain_errors(n_chains);

        Rcpp::Rcout << "Starting " << n_chains << " MCMC chains" << std::endl;

#ifdef _OPENMP
        // The clause applies to this region only: the setting of the session is not changed
        const int n_threads = compass_threads(n_chains);
#pragma omp parallel for num_threads(n_threads)
#endif
        for ( int i = 0; i < n_chains; i++ ) {
            ChainLog log; // receives the messages of this chain
            try {
                // Seed the generator of the thread running this chain. This must come
                // before the Inference constructor, which already draws random numbers.
                scigma_seed(
                    static_cast<std::uint32_t>(seed),
                    static_cast<std::uint32_t>(i)
                );
                Inference infer{"", 10.0, i};
                // One report file per chain: the chains never share a file
                if (!progress_prefix.empty()) {
                    infer.set_progress(
                        progress_prefix + "_progress_" + std::to_string(i) + ".txt"
                    );
                }
                best_trees[i] = infer.find_best_tree(use_cna, chain_length, burn_in);
                results[i] = best_trees[i].log_score;
            } catch ( ... ) {
                chain_errors[i] = std::current_exception();
            }
            chain_messages[i] = log.text();
        }

        for ( int i = 0; i < n_chains; i++ ) {
            Rcpp::Rcout << chain_messages[i];
        }

        for ( int i = 0; i < n_chains; i++ ) {
            if ( chain_errors[i] ) {
                std::rethrow_exception(chain_errors[i]);
            }
        }

        const int best_score_index = select_best_chain(results);

        {
            ChainLog log;
            best_trees[best_score_index].to_dot(output_prefix, true);
            Rcpp::Rcout << log.text();
        }

        // Score of the best tree of each chain (total, likelihood, prior): the convergence
        // of the chains can be judged from it; the selected chain gave the files above
        {
            std::ofstream scores_file(output_prefix + "_chain_scores.tsv");
            scores_file.precision(12);
            scores_file << "chain\tlog_score\tlog_likelihood\tlog_prior\tselected\n";
            for ( int i = 0; i < n_chains; i++ ) {
                scores_file << i << "\t" << best_trees[i].log_score << "\t"
                            << best_trees[i].log_likelihood << "\t"
                            << best_trees[i].log_prior_score << "\t"
                            << (i == best_score_index ? "yes" : "no") << "\n";
            }
        }
        Rcpp::Rcout << "Completed! Output written to " << output_prefix << std::endl;

    } catch ( const std::exception& e ) {
        Rcpp::stop(e.what());
    } catch ( ... ) {
        Rcpp::stop("Fatal unknown C++ error during COMPASS execution.");
    }

    return 0;
}
