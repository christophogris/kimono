# KiMONo method benchmark

Benchmark of the KiMONo methods on simulated multi-omics data with a known network.

![Benchmark of the KiMONo methods](benchmark_comparison.png)

## Files

* [run_benchmark.R](run_benchmark.R) - simulates the data, runs all methods and writes `benchmark_results.csv` (about one hour on one core)
* [plot_benchmark.R](plot_benchmark.R) - creates `benchmark_comparison.png` and `benchmark_summary.md` from the results
* [benchmark_results.csv](benchmark_results.csv) - one row per scenario, replicate and method
* [benchmark_summary.md](benchmark_summary.md) - means over the replicates (runtime: median)

Run from the `docs/` directory:

```sh
Rscript benchmark/run_benchmark.R 10   # replicates [cores]
Rscript benchmark/plot_benchmark.R
```

## Setup

* 150 samples, 20 genes, 20 proteins and 2 phenotypes. Genes depend on 0-2 other genes, proteins on 1-2 genes and each phenotype on 2 genes or proteins.
* The prior contains 80% of the true gene-gene and gene-protein relations plus the same number of false relations. The phenotypes have no prior (`infer_missing_prior = TRUE`).
* Scenarios, 10 replicates each:
  * **linear**: all relations are linear, complete data
  * **nonlinear**: quadratic, sine, absolute value or step functions, complete data
  * **missing**: linear relations, 10% of the gene and protein values missing at random

## Evaluation

All pairs of features are scored with the largest absolute effect size of the two directions (random forest: the positive part of the importance; never tested pairs get 0). From this ranking the area under the precision-recall curve (AUPR) and the ROC curve (AUROC) are computed. A random ranking has an AUPR of about 0.06 (the fraction of true pairs). Precision and recall refer to the edges a method reports.

## Results

| scenario | method | AUPR | AUROC | precision | recall | edges | runtime_s |
|---|---|---|---|---|---|---|---|
| linear | SGL | 0.86 | 0.92 | 0.37 | 0.85 | 123 | 2.2 |
| linear | SGL (stability) | 0.86 | 0.91 | 0.32 | 0.85 | 141 | 18.9 |
| linear | RF | 0.82 | 0.90 | 0.17 | 0.85 | 274 | 3.5 |
| nonlinear | RF | 0.80 | 0.89 | 0.16 | 0.84 | 295 | 3.8 |
| nonlinear | SGL (stability) | 0.42 | 0.74 | 0.40 | 0.52 | 74 | 15.9 |
| nonlinear | SGL | 0.38 | 0.69 | 0.47 | 0.42 | 50 | 2.0 |
| missing | ngMice + GALasso | 0.86 | 0.92 | 0.52 | 0.84 | 87 | 218.4 |
| missing | ngMice + SALasso | 0.86 | 0.92 | 0.44 | 0.85 | 104 | 70.9 |
| missing | kNN + SGL | 0.85 | 0.91 | 0.38 | 0.84 | 119 | 2.2 |
| missing | kNN + RF | 0.81 | 0.90 | 0.17 | 0.85 | 274 | 3.6 |
| missing | SGL | 0.17 | 0.53 | 0.35 | 0.07 | 15 | 1.2 |
| missing | RF | 0.14 | 0.49 | 0.05 | 0.08 | 78 | 2.0 |

* **Linear relations:** the sparse group lasso ranks the true relations best and is fast. The random forest comes close; stability selection does not improve the ranking and takes about 9 times longer.
* **Nonlinear relations:** the random forest is clearly better than the linear models, in every replicate.
* **Missing values:** without imputation, SGL and RF drop almost every feature (each has some missing value) and fail. With imputation all methods reach nearly the AUPR of complete data. ngMice + GALasso reports the most precise edges, but takes about 100 times longer than kNN + SGL.
