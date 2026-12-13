# Benchmark of the KiMONo methods on simulated multi-omics data with a known network.
#
# Run from the docs/ directory (takes a while):
#   Rscript benchmark/run_benchmark.R [replicates] [cores]
# Results are written to benchmark/benchmark_results.csv and used by the tutorial (index.Rmd).
#
# Scenarios
#   linear     relations are linear, complete data
#   nonlinear  relations are nonlinear (quadratic, sine, absolute value, step), complete data
#   missing    linear relations, 10% of the gene and protein values missing at random
#
# Each replicate simulates 20 genes, 20 proteins and 2 phenotypes for 150 samples:
#   - genes depend on 0-2 other genes, proteins on 1-2 genes, phenotypes on 2 genes or proteins
#   - the prior contains 80% of the true gene-gene and gene-protein relations plus as many
#     false relations; phenotypes have no prior (infer_missing_prior = TRUE)
#
# Evaluation on all pairs of features (undirected): a pair scores the largest |effect| of the two
# directions (random forest: the positive part of the importance), 0 if it was never tested.

suppressPackageStartupMessages(library(kimono))

args <- commandArgs(trailingOnly = TRUE)
n_replicates <- if (length(args) >= 1) as.integer(args[1]) else 5
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 1
out_file <- "benchmark/benchmark_results.csv"

# ---------------------------------------------------------------------------------------------
# simulation

nonlinear_functions <- list(
  quadratic = function(x) x^2,
  sine      = function(x) sin(2 * x),
  absolute  = function(x) abs(x),
  step      = function(x) as.numeric(x > 0)
)

# child = scaled sum of (possibly nonlinear) parent effects + noise, explained variance r2
simulate_child <- function(parents, nonlinear, r2 = 0.6){
  n <- nrow(parents)
  signal <- rep(0, n)
  for (j in seq_len(ncol(parents))) {
    x <- as.vector(scale(parents[, j]))
    effect <- if (nonlinear) nonlinear_functions[[sample(length(nonlinear_functions), 1)]](x) else x
    signal <- signal + sample(c(-1, 1), 1) * stats::runif(1, 0.5, 1) * as.vector(scale(effect))
  }
  signal <- as.vector(scale(signal))
  sqrt(r2) * signal + sqrt(1 - r2) * stats::rnorm(n)
}

simulate_benchmark <- function(seed, nonlinear = FALSE, missing = 0, n = 150, n_genes = 20, n_proteins = 20,
                               prior_recall = 0.8){
  set.seed(seed)
  genes <- sprintf("G%02d", seq_len(n_genes))
  proteins <- sprintf("P%02d", seq_len(n_proteins))
  phenotypes <- c("Z1", "Z2")

  gene <- matrix(NA_real_, n, n_genes, dimnames = list(NULL, genes))
  truth <- list()
  for (j in seq_len(n_genes)) {
    n_parents <- if (j == 1) 0 else sample(0:min(2, j - 1), 1, prob = c(0.2, 0.5, 0.3)[seq_len(min(2, j - 1) + 1)])
    if (n_parents == 0) {
      gene[, j] <- stats::rnorm(n)
    } else {
      parents <- sample(genes[seq_len(j - 1)], n_parents)
      gene[, j] <- simulate_child(gene[, parents, drop = FALSE], nonlinear)
      truth[[length(truth) + 1]] <- data.frame(A = parents, B = genes[j], layer_A = "gene", layer_B = "gene")
    }
  }

  protein <- matrix(NA_real_, n, n_proteins, dimnames = list(NULL, proteins))
  for (j in seq_len(n_proteins)) {
    parents <- sample(genes, sample(1:2, 1))
    protein[, j] <- simulate_child(gene[, parents, drop = FALSE], nonlinear)
    truth[[length(truth) + 1]] <- data.frame(A = parents, B = proteins[j], layer_A = "gene", layer_B = "protein")
  }

  phenotype <- matrix(NA_real_, n, 2, dimnames = list(NULL, phenotypes))
  all_features <- cbind(gene, protein)
  feature_layer <- c(rep("gene", n_genes), rep("protein", n_proteins))
  for (j in 1:2) {
    idx <- sample(ncol(all_features), 2)
    phenotype[, j] <- simulate_child(all_features[, idx, drop = FALSE], nonlinear)
    truth[[length(truth) + 1]] <- data.frame(A = colnames(all_features)[idx], B = phenotypes[j],
                                             layer_A = feature_layer[idx], layer_B = "phenotype")
  }
  truth <- do.call(rbind, truth)

  # prior: part of the true gene-gene / gene-protein relations plus the same number of false ones
  prior_true <- truth[truth$layer_B != "phenotype", ]
  prior_true <- prior_true[sample(nrow(prior_true), round(prior_recall * nrow(prior_true))), ]
  true_keys <- pair_key(truth$layer_A, truth$A, truth$layer_B, truth$B)
  false_edges <- list()
  while (length(false_edges) < nrow(prior_true)) {
    a <- sample(genes, 1)
    if (stats::runif(1) < 0.5) { b <- sample(genes, 1); layer_b <- "gene" } else { b <- sample(proteins, 1); layer_b <- "protein" }
    key <- pair_key("gene", a, layer_b, b)
    if (a != b && !key %in% true_keys && !key %in% names(false_edges))
      false_edges[[key]] <- data.frame(A = a, B = b, layer_A = "gene", layer_B = layer_b)
  }
  prior_map <- rbind(prior_true, do.call(rbind, unname(false_edges)))

  input_data <- list(gene = data.table::as.data.table(gene),
                     protein = data.table::as.data.table(protein),
                     phenotype = data.table::as.data.table(phenotype))
  if (missing > 0) {
    for (layer in c("gene", "protein")) {
      dat <- as.matrix(input_data[[layer]])
      dat[sample(length(dat), round(missing * length(dat)))] <- NA
      input_data[[layer]] <- data.table::as.data.table(dat)
    }
  }

  features <- c(paste0("gene___", genes), paste0("protein___", proteins), paste0("phenotype___", phenotypes))
  list(input_data = input_data, prior_network = create_prior_network(prior_map),
       truth_keys = unique(true_keys), features = features)
}

# ---------------------------------------------------------------------------------------------
# evaluation

pair_key <- function(layer_a, a, layer_b, b){
  first <- paste0(layer_a, "___", a)
  second <- paste0(layer_b, "___", b)
  ifelse(first < second, paste(first, second, sep = "|"), paste(second, first, sep = "|"))
}

# average precision (area under the precision recall curve)
average_precision <- function(scores, labels){
  ord <- order(scores, decreasing = TRUE)
  labels <- labels[ord]
  precision <- cumsum(labels) / seq_along(labels)
  sum(precision[labels]) / sum(labels)
}

auroc <- function(scores, labels){
  ranks <- rank(scores)
  n_pos <- sum(labels)
  n_neg <- sum(!labels)
  (sum(ranks[labels]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

evaluate_network <- function(network, sim, method){
  universe <- utils::combn(sim$features, 2)
  universe_keys <- ifelse(universe[1, ] < universe[2, ], paste(universe[1, ], universe[2, ], sep = "|"),
                          paste(universe[2, ], universe[1, ], sep = "|"))
  labels <- universe_keys %in% sim$truth_keys
  scores <- rep(0, length(universe_keys))
  selected <- rep(FALSE, length(universe_keys))

  if (!is.null(network) && nrow(network) > 0) {
    network <- as.data.frame(network)
    network <- network[network$predictor != "(Intercept)" & !is.na(network$value), ]
    keys <- pair_key(network$target_layer, network$target, network$predictor_layer, network$predictor)
    edge_score <- if (method_family(method) == "rf") pmax(network$value, 0) else abs(network$value)
    best <- tapply(edge_score, keys, max)
    idx <- match(names(best), universe_keys)
    scores[idx[!is.na(idx)]] <- best[!is.na(idx)]
    selected <- scores > 0
  }

  tp <- sum(selected & labels)
  data.frame(aupr = average_precision(scores, labels),
             auroc = auroc(scores, labels),
             precision = if (any(selected)) tp / sum(selected) else NA_real_,
             recall = tp / sum(labels),
             n_selected = sum(selected),
             prevalence = mean(labels))
}

method_family <- function(method) if (grepl("rf", method)) "rf" else "linear"

# ---------------------------------------------------------------------------------------------
# methods

run_method <- function(method, sim){
  input_data <- sim$input_data
  prior <- sim$prior_network
  run <- function(...) {
    res <- NULL
    utils::capture.output(res <- suppressWarnings(suppressMessages(
      kimono(..., core = n_cores, infer_missing_prior = TRUE))))
    res
  }
  quiet <- function(expr) { res <- NULL; utils::capture.output(res <- suppressWarnings(suppressMessages(expr))); res }

  start <- Sys.time()
  network <- switch(method,
    "SGL"               = run(input_data, prior),
    "RF"                = run(input_data, prior, method = "rf"),
    "SGL (stability)"   = run(input_data, prior, sel_iterations = 10),
    "kNN + SGL"         = run(quiet(knn_imputation(input_data, seed = 1)), prior),
    "kNN + RF"          = run(quiet(knn_imputation(input_data, seed = 1)), prior, method = "rf"),
    "ngMice + GALasso"  = run(input_data, prior, method = "galasso", ADW_calculation = TRUE,
                              imputed_data = quiet(ngMice(input_data, prior, m = 5, printFlag = FALSE, seed = 1))),
    "ngMice + SALasso"  = run(input_data, prior, method = "salasso", ADW_calculation = TRUE,
                              imputed_data = quiet(ngMice(input_data, prior, m = 5, printFlag = FALSE, seed = 1)))
  )
  if (method == "SGL (stability)" && !is.null(network)) {
    # use the mean effect size of the stability selection as edge value
    network$value <- network$mean_value
  }
  runtime <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  cbind(evaluate_network(network, sim, method), runtime_s = runtime)
}

scenarios <- list(
  linear    = list(nonlinear = FALSE, missing = 0,   methods = c("SGL", "SGL (stability)", "RF")),
  nonlinear = list(nonlinear = TRUE,  missing = 0,   methods = c("SGL", "SGL (stability)", "RF")),
  missing   = list(nonlinear = FALSE, missing = 0.1, methods = c("SGL", "RF", "kNN + SGL", "kNN + RF",
                                                                 "ngMice + GALasso", "ngMice + SALasso"))
)

# ---------------------------------------------------------------------------------------------
# run

results <- list()
for (scenario in names(scenarios)) {
  config <- scenarios[[scenario]]
  for (replicate in seq_len(n_replicates)) {
    sim <- simulate_benchmark(seed = 1000 + replicate, nonlinear = config$nonlinear, missing = config$missing)
    for (method in config$methods) {
      cat(format(Sys.time(), "%H:%M:%S"), scenario, "replicate", replicate, method, "\n")
      res <- tryCatch(run_method(method, sim), error = function(e) {
        cat("  failed:", conditionMessage(e), "\n")
        NULL
      })
      if (!is.null(res))
        results[[length(results) + 1]] <- cbind(scenario = scenario, replicate = replicate, method = method, res)
    }
  }
}

results <- do.call(rbind, results)
utils::write.csv(results, out_file, row.names = FALSE)
cat("written", out_file, "\n")
