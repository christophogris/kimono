#' Train a random forest for one target
#'
#' Nonlinear alternative to the sparse group lasso (similar to GENIE3, with the predictors chosen by
#' the prior network). Every predictor gets its permutation importance; there is no selection, filter
#' the result by \code{value} afterwards.
#'
#' @param y data.table - feature to predict (scaled, without missing values)
#' @param x data.table - input features with prior names attached to features (scaled, without missing values)
#' @param num_trees number of trees
#' @param mtry number of features tried at each split; NULL uses the ranger default (sqrt of the number of features)
#' @param min_node_size minimal node size
#' @param seed seed for reproducible forests
#' @param ... ignored
#' @return edge list: value is the permutation importance (increase of the out-of-bag mse when the
#'   predictor is permuted), r_squared and mse are out-of-bag estimates. NULL if no model can be trained.
#' @noRd
train_kimono_rf <- function(y, x, num_trees = 500, mtry = NULL, min_node_size = 5, seed = 1234, ...){

  y <- as.numeric(as.matrix(y))
  x <- as.matrix(x)

  if (ncol(x) < 2 || !isTRUE(stats::sd(y) > 0))
    return(NULL)

  args <- list(x = x, y = y, num.trees = num_trees, min.node.size = min_node_size,
               importance = "permutation", num.threads = 1, seed = seed)
  if (!is.null(mtry)) args$mtry <- min(mtry, ncol(x))
  fit <- do.call(ranger::ranger, args)

  importance <- fit$variable.importance[colnames(x)]
  predictors <- parsing_name(colnames(x))

  tibble("predictor" = c("(Intercept)", predictors$id),
         "value" = c(0, unname(importance)),
         "r_squared" = fit$r.squared,
         "mse" = fit$prediction.error,
         "predictor_layer" = c("(Intercept)", predictors$prefix)
  )
}
