simulate_nonlinear <- function(n = 200, seed = 6){
  set.seed(seed)
  x <- data.table::data.table(gene___a = stats::rnorm(n), gene___b = stats::rnorm(n),
                              protein___c = stats::rnorm(n))
  # quadratic effect: no linear correlation between a and the target
  y <- data.table::data.table(target = x$gene___a^2 + stats::rnorm(n, sd = 0.3))
  list(x = data.table::as.data.table(scale(x)), y = data.table::as.data.table(scale(y)))
}

importance_of <- function(fit) setNames(fit$value, fit$predictor)

test_that("train_kimono_rf returns one row per predictor plus the intercept", {
  d <- simulate_nonlinear()
  fit <- train_kimono_rf(d$y, d$x, num_trees = 200)

  expect_equal(colnames(fit), c("predictor", "value", "r_squared", "mse", "predictor_layer"))
  expect_equal(fit$predictor, c("(Intercept)", "a", "b", "c"))
  expect_equal(fit$predictor_layer, c("(Intercept)", "gene", "gene", "protein"))
  expect_equal(fit$value[1], 0)
  expect_length(unique(fit$r_squared), 1)
})

test_that("random forest finds a nonlinear relation that the sparse group lasso misses", {
  d <- simulate_nonlinear()

  rf <- train_kimono_rf(d$y, d$x)
  importance <- importance_of(rf)
  expect_gt(importance[["a"]], 5 * max(importance[c("b", "c")]))
  expect_gt(rf$r_squared[1], 0.5)

  sgl <- train_kimono_sgl(d$y, d$x)
  expect_true(is.null(sgl) || sgl$r_squared[1] < 0.2)
})

test_that("train_kimono_rf is reproducible and uses its parameters", {
  d <- simulate_nonlinear()
  expect_identical(train_kimono_rf(d$y, d$x, num_trees = 100, seed = 1),
                   train_kimono_rf(d$y, d$x, num_trees = 100, seed = 1))
  expect_false(identical(train_kimono_rf(d$y, d$x, num_trees = 100, seed = 1)$value,
                         train_kimono_rf(d$y, d$x, num_trees = 100, seed = 2)$value))
  # mtry larger than the number of predictors is capped
  expect_s3_class(train_kimono_rf(d$y, d$x, num_trees = 50, mtry = 10), "tbl_df")
})

test_that("train_kimono_rf returns NULL without enough predictors or a constant target", {
  d <- simulate_nonlinear()
  expect_null(train_kimono_rf(d$y, d$x[, 1, with = FALSE]))
  expect_null(train_kimono_rf(data.table::data.table(t = rep(0, 200)), d$x))
})

test_that("kimono runs random forests", {
  ex <- make_example()
  network <- quietly(kimono(ex$input_data, ex$prior_network, method = "rf",
                            model_params = list(num_trees = 200)))

  expect_equal(colnames(network), c("target", "predictor", "value", "r_squared", "mse",
                                    "predictor_layer", "target_layer"))
  m_model <- network[network$target == "m" & network$predictor != "(Intercept)", ]
  expect_equal(m_model$predictor[which.max(m_model$value)], "gene_A")
  expect_gt(m_model$r_squared[1], 0.5)
  expect_s3_class(to_igraph(network[network$value > 0.05, ]), "igraph")
})

test_that("kimono with random forests infers the models of layers without prior", {
  ex <- make_example()
  network <- quietly(kimono(ex$input_data, ex$prior_network, method = "rf", infer_missing_prior = TRUE,
                            model_params = list(num_trees = 200)))
  expect_true("phenotype" %in% network$target_layer)
})

test_that("edges_to_prior only keeps positive importances for random forests", {
  network <- data.frame(target = "t", predictor = c("(Intercept)", "a", "b", "c"),
                        value = c(0, 0.5, -0.1, 0), target_layer = "gene", predictor_layer = "gene")
  expect_equal(edges_to_prior(network, "rf")$B, "a")
  expect_equal(edges_to_prior(network, "sgl")$B, c("a", "b"))
})

test_that("kimono checks the random forest arguments", {
  ex <- make_example()
  expect_error(kimono(ex$input_data, ex$prior_network, method = "rf", sel_iterations = 2), "stability selection")
  expect_error(kimono(ex$input_data, ex$prior_network, method = "rf", model_params = list(1)), "model_params")
})

test_that("kimono runs random forests in parallel", {
  skip_on_cran()
  skip_if("pkgload" %in% loadedNamespaces() && !identical(Sys.getenv("KIMONO_TEST_PARALLEL"), "true"),
          "set KIMONO_TEST_PARALLEL=true after installing the current version")
  ex <- make_example()
  params <- list(num_trees = 100)
  sequential <- quietly(kimono(ex$input_data, ex$prior_network, method = "rf", model_params = params))
  parallel <- quietly(kimono(ex$input_data, ex$prior_network, method = "rf", model_params = params, core = 2))
  expect_equal(parallel, sequential)
})
