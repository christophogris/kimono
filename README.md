# KiMONo

Knowledge guided multi-level network inference.

The tutorial can be found at [https://christophogris.github.io/kimono/](https://christophogris.github.io/kimono/).

## About
KiMONo is a network inference tool for multi-omics datasets.
The multi-omics network is calculated by sparse-group-LASSO regression and can incorporate prior biological information such as protein-protein interactions.

For each feature (node) of the prior network, KiMONo trains one regression model that predicts the feature from the features connected to it in the prior network. All models are then combined into one network.

Reference: [Ogris et al., 2021, Scientific Reports](https://www.nature.com/articles/s41598-021-85544-4)

## Installation

KiMONo depends on the Bioconductor package `impute`. Install it first:

```R
install.packages("BiocManager")
BiocManager::install("impute")
```

### GitHub installation

```R
install.packages("remotes")
remotes::install_github("cellmapslab/kimono")
library(kimono)
```

### Local installation

1. Clone the repository:
```sh
git clone https://github.com/cellmapslab/kimono.git
```

2. Install KiMONo in R and load the package:
```R
install.packages("yourpath/kimono/", repos = NULL, type = "source")
library(kimono)
```

### CentOS: oem
CentOS needs a different version of RcppArmadillo:
```R
install.packages("RcppArmadillo", repos = "https://rcppcore.github.io/drat")
```

## Quick start

```R
library(kimono)

# one data.table per layer: samples in rows (same order in every layer), features in columns
input_data <- list(gene = gene_expression, protein = proteome, phenotype = phenotype)

# prior knowledge: each row is a pair of features known to be related
prior_network <- create_prior_network(rbind(gene_protein_mapping, gene_gene_mapping))

network <- kimono(input_data, prior_network, core = 2, infer_missing_prior = TRUE)

to_igraph(network) %>% plot_kimono(title = "KiMONo network")
```

The prior mapping needs the columns `A`, `B`, `layer_A` and `layer_B`. Use `load_mapping()` to add the layer columns to a two column mapping.

## Methods

| `method` | description | input |
|---|---|---|
| `sgl` (default) | sparse group lasso, features grouped by layer | complete data (samples / features with missing values are removed per model) |
| `rf` | random forest (`ranger`), captures nonlinear relations and interactions; `value` is the permutation importance (unsigned, reported for every predictor, filter it yourself), `r_squared` / `mse` are out-of-bag estimates. Parameters via `model_params = list(num_trees = 500, mtry = NULL, min_node_size = 5, seed = 1234)` | complete data (samples / features with missing values are removed per model) |
| `galasso` | grouped adaptive lasso over multiply imputed data | `imputed_data` from `ngMice()` |
| `salasso` | stacked adaptive elastic net over multiply imputed data | `imputed_data` from `ngMice()` |

`knn_imputation()` imputes missing values with k nearest neighbours; its output can be used with `sgl` or `rf`.
With `sel_iterations > 0`, `kimono()` runs stability selection with the sparse group lasso.

## Output

`kimono()` returns one row per target and predictor:

* **target** / **target_layer** - the feature predicted by the model and its layer
* **predictor** / **predictor_layer** - a feature used in the model and its layer (`(Intercept)` for the intercept)
* **value** - effect size of the predictor on the target
* **r_squared** - model performance
* **mse** - model error

## Method comparison

All methods were benchmarked on simulated multi-omics data with a known network: 150 samples, 20 genes, 20 proteins and 2 phenotypes, a prior with 80% of the true relations plus as many false ones, and 10 replicates per scenario. Edges are ranked by absolute effect size (random forest: importance) and scored by the area under the precision-recall curve (AUPR; random ranking about 0.06). Details are in the [tutorial](https://christophogris.github.io/kimono/#method-comparison) and in [docs/benchmark](docs/benchmark).

![Benchmark of the KiMONo methods](docs/benchmark/benchmark_comparison.png)

| scenario | method | AUPR | precision | recall | runtime [s] |
|---|---|---|---|---|---|
| linear | SGL | **0.86** | 0.37 | 0.85 | 2.2 |
| linear | SGL (stability) | 0.86 | 0.32 | 0.85 | 18.9 |
| linear | RF | 0.82 | 0.17 | 0.85 | 3.5 |
| nonlinear | RF | **0.80** | 0.16 | 0.84 | 3.8 |
| nonlinear | SGL (stability) | 0.42 | 0.40 | 0.52 | 15.9 |
| nonlinear | SGL | 0.38 | 0.47 | 0.42 | 2.0 |
| 10% missing | ngMice + GALasso | **0.86** | 0.52 | 0.84 | 218.4 |
| 10% missing | ngMice + SALasso | 0.86 | 0.44 | 0.85 | 70.9 |
| 10% missing | kNN + SGL | 0.85 | 0.38 | 0.84 | 2.2 |
| 10% missing | kNN + RF | 0.81 | 0.17 | 0.85 | 3.6 |
| 10% missing | SGL (no imputation) | 0.17 | 0.35 | 0.07 | 1.2 |
| 10% missing | RF (no imputation) | 0.14 | 0.05 | 0.08 | 2.0 |

Precision and recall refer to the edges a method reports (random forest: all edges with positive importance). Recall stays below 100% because 20% of the true relations are missing from the prior. Runtimes are medians on one core and include the imputation.

* **Linear relations:** the sparse group lasso (default) is best and fast.
* **Nonlinear relations:** the random forest (`method = "rf"`) is clearly better; filter its importances (e.g. `value > 0.05`).
* **Missing values:** always impute. `knn_imputation()` + SGL is a fast default; ngMice + GALasso reports the most precise edges but takes about 100 times longer.

## Development

Run the tests with

```R
devtools::test()
```

or `R CMD check`. The test that runs `kimono()` on several cores loads the installed version of the package; when testing with `devtools::test()` it is skipped unless `KIMONO_TEST_PARALLEL=true` is set after installing the current version.
