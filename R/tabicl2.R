tabiclLearner <- function(type, model_params) {
  if (!"vimpute_spec" %in% getNamespaceExports("VIM") ||
      !"tabicl2" %in% VIM::vimpute_methods()) {
    stop("Please install a version of VIM with TabICL2 support.")
  }
  if (!requireNamespace("mlr3", quietly = TRUE)) {
    stop("Please install mlr3 to use method 'tabicl2'.")
  }
  if (!is.null(model_params) && (!is.list(model_params) ||
      (length(model_params) && (is.null(names(model_params)) ||
       anyNA(names(model_params)) || any(!nzchar(names(model_params))) ||
       anyDuplicated(names(model_params)))))) {
    stop("model_params must be a named list with unique names.")
  }
  # VIM registers its mlr3 learners when preparing the method specification.
  VIM::vimpute_spec("tabicl2")
  learner <- mlr3::lrn(paste0(type, ".tabicl2"))
  if (type == "classif") learner$predict_type <- "prob"
  if (length(model_params)) learner$param_set$set_values(.values = model_params)
  learner
}

# TabICL returns monotone quantiles at j / (m + 1), j = 1, ..., m.
# Interpolate the inverse CDF and cap draws outside the available grid.
tabiclDraw <- function(q, u) {
  if (!is.matrix(q) || !is.numeric(q) || nrow(q) != length(u) ||
      ncol(q) < 2L || any(!is.finite(q))) {
    stop("Invalid TabICL2 predictive quantiles.")
  }
  pos <- pmax(1, pmin(ncol(q), u * (ncol(q) + 1)))
  lo <- floor(pos)
  i <- seq_along(u)
  left <- q[cbind(i, lo)]
  right <- q[cbind(i, ceiling(pos))]
  left + (pos - lo) * (right - left)
}

tabiclPredict <- function(learner, sample, population, target, draw = FALSE) {
  features <- names(population)
  train <- as.data.frame(sample)[c(features, target)]
  test <- as.data.frame(population)
  for (nm in features) {
    if (is.character(train[[nm]])) train[[nm]] <- factor(train[[nm]])
    if (is.factor(train[[nm]])) {
      test[[nm]] <- factor(as.character(test[[nm]]), levels = levels(train[[nm]]),
                           ordered = is.ordered(train[[nm]]))
    }
  }
  classif <- learner$task_type == "classif"
  task <- if (classif) mlr3::as_task_classif(train, target = target) else
    mlr3::as_task_regr(train, target = target)
  learner$train(task)
  if (draw) {
    # VIM's regression learner calls predict(x) for a single response per row.
    # Adapt that call for this prediction only, retaining VIM's input encoding.
    estimator <- learner$model$estimator
    u <- runif(nrow(test))
    on.exit(learner$state$model$estimator <- estimator)
    learner$state$model$estimator <- list(predict = function(x) {
      tabiclDraw(estimator$predict(x, output_type = "raw_quantiles"), u)
    })
  }
  prediction <- learner$predict_newdata(test)
  if (classif) prediction$prob[, levels(train[[target]]), drop = FALSE] else
    prediction$response
}

# TabICL 2.2 has no sample_weight argument. Systematic resampling gives
# each row either floor or ceiling of its expected number of copies.
tabiclTrainingRows <- function(data, weight, target) {
  if (is.null(weight)) return(data)
  w <- data[[weight]]
  if (!is.numeric(w) || any(!is.finite(w)) || any(w < 0)) {
    stop("TabICL2 survey weights must be finite and non-negative.")
  }
  rows <- which(w > 0)
  n <- length(rows)
  if (!n) stop("TabICL2 requires a positive survey weight in each fitting group.")
  if (all(w[rows] == w[rows[1L]])) return(data[rows])

  # Adjacent outcomes share rounding errors, limiting variation in class
  # totals and quantiles. Restore the original row order before fitting.
  ord <- order(data[[target]][rows])
  cumulative <- cumsum(w[rows[ord]] / max(w))
  counts <- diff(floor(c(0, cumulative / cumulative[n] * n) + runif(1)))
  data[rep(rows, counts[order(ord)])]
}

tabiclRegression <- function(train, test, params) {
  y <- train[[params$name]]
  if (all(y == y[1L])) return(rep(y[1L], nrow(test)))
  tabiclPredict(params$learner, train, test, params$name, draw = params$residuals)
}

# Count original observations, not copies produced by survey resampling.
tabiclNegativeRows <- function(data, params) {
  y <- data[[params$name]]
  eligible <- is.finite(y) & y < 0
  if (!is.null(params$weight)) {
    w <- data[[params$weight]]
    eligible <- eligible & is.finite(w) & w > 0
  }
  which(eligible)
}

tabiclMagnitude <- function(train, test, params) {
  train[[params$name]] <- abs(train[[params$name]])
  magnitude <- tabiclRegression(train, test, params)
  magnitude[magnitude <= 0] <- min(train[[params$name]])
  magnitude
}

# Defer sparse negative predictions until the population is back in row order.
# This fits one pooled model for rows already assigned a loss locally.
tabiclRunContinuous <- function(dataS, dataP, params) {
  if (params$negatives && params$min_negative > 0 && params$by != "none") {
    pool <- tabiclNegativeRows(dataS, params)
    if (length(unique(dataS[[params$strata]][pool])) > 1L) {
      params$pool_negative <- TRUE
    }
  }
  values <- runModel(dataS, dataP, params, typ = "tabicl2")
  if (!isTRUE(params$pool_negative)) return(values)
  pending <- which(is.nan(values))
  if (length(pending)) {
    train <- tabiclTrainingRows(dataS[pool], params$weight, params$name)
    # tabiclPredict selects its training features from the test columns.
    # Include the grouping variable once, even for an explicit formula.
    features <- union(params$predNames, params$strata)
    test <- dataP[pending, features, with = FALSE]
    values[pending] <- -tabiclMagnitude(train, test, params)
  }
  values
}

tabiclContinuous <- function(dataSample, dataPop, params) {
  n <- nrow(dataPop)
  if (!n) return(numeric())
  target <- params$name
  observed <- is.finite(dataSample[[target]])
  if (!any(observed)) stop("No finite TabICL2 responses in this group.")
  train <- tabiclTrainingRows(dataSample[observed], params$weight, target)
  test <- dataPop[, params$predNames, with = FALSE]
  is_zero <- train[[target]] == 0
  if (all(is_zero)) return(numeric(n))

  values <- numeric(n)
  keep <- rep(TRUE, n)
  if (!is.null(params$classifier) && any(is_zero)) {
    binary <- copy(train)
    binary[[target]] <- factor(ifelse(is_zero, "zero", "nonzero"))
    prob <- tabiclPredict(params$classifier, binary, test, target)
    keep <- runif(n) >= prob[, "zero"]
    if (!any(keep)) return(values)
    train <- train[!is_zero]
  }

  if (!params$negatives) {
    values[keep] <- tabiclRegression(train, test[keep], params)
    return(values)
  }

  # Conditional on a nonzero response, draw the sign only if both occur.
  negative <- train[[target]] < 0
  rows <- which(keep)
  if (all(negative) || !any(negative)) {
    loss <- rep(negative[1L], length(rows))
  } else {
    binary <- copy(train)
    binary[[target]] <- factor(ifelse(negative, "negative", "positive"))
    prob <- tabiclPredict(params$classifier, binary, test[keep], target)
    loss <- runif(length(rows)) < prob[, "negative"]
  }

  # Regress absolute values separately by sign. Keep the assigned sign
  # even when the predicted quantile extrapolates through zero.
  for (neg in c(FALSE, TRUE)) {
    idx <- rows[loss == neg]
    if (!length(idx)) next
    part_rows <- which(negative == neg)
    if (neg && isTRUE(params$pool_negative) &&
        length(tabiclNegativeRows(dataSample, params)) < params$min_negative) {
      values[idx] <- NaN  # filled by tabiclRunContinuous after unsplit()
      next
    }
    magnitude <- tabiclMagnitude(train[part_rows], test[idx], params)
    values[idx] <- if (neg) -magnitude else magnitude
  }
  values
}
