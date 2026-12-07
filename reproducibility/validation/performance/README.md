# Performance: time and memory of the filter step, version reviewed against the current version

Reviewer 2 ran version 0.99.3 on a ~6,000-cell file: the step "Filter cells and DNA variants" had not
finished after 24 h, with a 13 GB peak. This benchmark measures the same step on real files with the
version reviewed and with the current version.

Analysis mode: **exploratory, descriptive** (no test). Comparisons made: 2 versions x 2 datasets, on
time (filtering, VEP annotation, whole step) and peak memory (loading only, loading + step).

## Design

| Item | Choice |
|---|---|
| Versions | 0.99.3 (commit `9097d08`, `main`, the version reviewed) and the current version (commit in `filter_benchmark.yml`), each installed from its commit into the output folder (`R CMD INSTALL`, compiled code optimised as in a user installation), dependencies from the renv library. |
| Datasets | 4 cell lines (Zenodo 20818440, 1,313 cells x 27,719 variants) and an AML patient (local file, not under git; path read from `data/patient_dew_diag.yml`; 13,133 cells x 39,656 variants, `FILTER_MASK` stored as an HDF5 enum as written by h5py). |
| Step | As the module of each version calls it: 0.99.3 `filter_and_annotate_variants()` then `sanitize_mae_strings()`; current `filter_annotate_variants()` without pre-selection of variants. The profiling report `ScIGMA_profile()` is not run (it crashed on Linux in 0.99.3 and only prints). |
| Filters | The same for both versions: defaults of the 0.99.3 panel (`filter_benchmark.yml`). |
| Annotation | Ensembl VEP online (grch37.rest.ensembl.org), as in the application; the identifiers of the variants kept are sent to the service (agreed by the user for the patient on 2026-12-06). |
| Time | Inside the process: loading, whole step, and the two internal functions that both versions share (`filter_variant_ScIGMA_mae()`, `fetch_clinical_vep_annotations()`), timed by wrappers placed in the namespace. The checksum of the filtered genotypes, computed in the wrapper, is subtracted from the step time. |
| Memory | Peak resident set size of the whole R process (`/usr/bin/time -l` on macOS, `-v` on Linux). A process that only loads the file gives the reference peak. |
| Replicates | 3 per condition, one process each, run one after the other, in interleaved order (replicate, dataset, version, mode). |
| Input file | Both versions open the h5 file in read-write mode (`rhdf5::H5Fopen()` default in `.h5_has_path()`): a file the process may not write cannot be loaded ("HDF5. File accessibility. Unable to open file", checked with a `chmod 444` copy of the Zenodo file in 0.99.17; fixed in 0.99.18). macOS refused that mode on the original patient file, so the patient runs read a writable, byte-identical copy (`--file_patient=`; MD5 in `provenance.txt`). |
| Equivalence | MD5 of the filtered genotypes and allele frequencies (variants, cells, `gt`, `vaf`) in every run: `filtered_identity.txt`. |

## Run

From `reproducibility/`:

```sh
Rscript validation/performance/R/run_filter_benchmark.R                      # new dated folder
Rscript validation/performance/R/run_filter_benchmark.R --out=<folder>       # resume
Rscript validation/performance/R/run_filter_benchmark.R --datasets=zenodo --replicates=1   # pilot
Rscript validation/performance/R/run_filter_benchmark.R --file_patient=<writable copy of the h5>
```

Output in `results/performance/filter/<date>/`: `runs.csv` (one row per process), `provenance.txt`
(machine, R, repository HEAD), `runs/sessioninfo_<version>.txt`, `filtered_identity.txt`, `logs/`, `libs/`.
Figure: section "Time and memory of the filter step" of `R/fig_recall_by_genotype_compass.qmd`.

## Limits

- One machine (macOS arm64); Linux memory accounting differs (section 11 of the decision log: lower RSS on Linux).
- VEP time depends on the network and on the Ensembl server at the time of the run.
- The reviewer's 24 h was not reproduced by either version on these files; the benchmark shows the cost
  of the step, not the cause of that report.
