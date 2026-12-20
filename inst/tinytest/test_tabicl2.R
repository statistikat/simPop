library(simPop)

q <- matrix(rep(c(10, 20, 40), each = 5), nrow = 5)
expect_equal(simPop:::tabiclDraw(q, c(0.01, 0.375, 0.5, 0.625, 0.99)),
             c(10, 15, 20, 30, 40))
expect_equal(simPop:::tabiclDraw(q[1, , drop = FALSE], 0.5), 20)
expect_error(simPop:::tabiclDraw(q, 0.5), "quantiles")
expect_error(simPop:::tabiclDraw(matrix(c(1, NA_real_), 1), 0.5), "quantiles")

rows <- simPop:::tabiclTrainingRows
tiny <- data.table::data.table(y = c(2, 1, 3), w = c(1, 1, 0))
expect_equal(rows(tiny, "w", "y")$y, c(2, 1))
for (bad in c(-1, NA, Inf, 0)) {
  tiny$w <- c(0, bad, 0)
  expect_error(rows(tiny, "w", "y"), "weight")
}

# Eligibility counts distinct training rows before weighted resampling.
donors <- data.table::data.table(y = c(-1, -2, -Inf, NA, -5, 0, 7),
                                 w = c(0, 1, 1, 1, 10, 1, 1))
expect_identical(simPop:::tabiclNegativeRows(donors, list(name = "y", weight = "w")),
                 c(2L, 5L))
expect_identical(simPop:::tabiclNegativeRows(donors, list(name = "y")), c(1L, 2L, 5L))

# Empty population strata need no fit. A populated stratum needs training data.
empty <- data.table::data.table(x = numeric(), y = numeric())
target <- data.table::data.table(x = 1:2)
opts <- list(method = "tabicl2", name = "y", cur.var = "y", predNames = "x")
expect_identical(simPop:::generateValues(empty, empty, opts), character())
expect_error(simPop:::generateValues(empty, target, opts), "No complete TabICL2 training rows")
expect_identical(simPop:::tabiclContinuous(empty, empty, opts), numeric())
missing_y <- data.table::data.table(x = 1:3, y = c(NA_real_, Inf, -Inf))
expect_error(simPop:::tabiclContinuous(missing_y, target, opts), "No finite TabICL2 responses")

# Exercise VIM's real learners without loading Python or downloading weights.
deps <- c("mlr3", "mlr3learners", "mlr3pipelines", "mlr3tuning", "paradox", "R6", "future")
if ("vimpute_spec" %in% getNamespaceExports("VIM") &&
    "tabicl2" %in% VIM::vimpute_methods() &&
    all(vapply(deps, requireNamespace, logical(1), quietly = TRUE))) {
  d <- data.frame(hh = 1:80, size = 1L, region = factor(rep(c("a", "b"), 40)),
                  age = rep(1:20, 4), sex = factor(rep(c("f", "f", "m", "m"), 20)),
                  group = factor(rep(c("z", "x", "y", "z", "x"), 16)),
                  income = as.numeric(1:80))
  inp <- specifyInput(data = d, hhid = "hh", hhsize = "size", strata = "region",
                      population = TRUE)
  s <- simStructure(inp, method = "direct", basicHHvars = c("age", "sex"))
  backend <- list(
    TabICLClassifier = function(n_estimators, ...) {
      stopifnot(n_estimators == 2L)
      list(fit = function(x, y) stopifnot(is.factor(x$sex)),
           classes_ = c("z", "y", "x"),
           predict_proba = function(x) cbind(as.numeric(x$age <= 10), 0,
                                               as.numeric(x$age > 10)))
    },
    TabICLRegressor = function(...) {
      list(fit = function(x, y) stopifnot(is.numeric(y)),
           predict = function(x, output_type = "mean") {
             if (output_type == "mean") return(x$age + 0.5)
             stopifnot(output_type == "raw_quantiles")
             cbind(x$age, x$age + 0.5, x$age + 1)
           })
    })
  params <- list(tabicl_module = backend, n_estimators = 2L)
  a <- simCategorical(s, "group", method = "tabicl2", model_params = params)
  expect_equal(as.character(popData(a)$group),
               ifelse(popData(a)$age <= 10, "z", "x"))
  for (by in c("strata", "none")) {
    b <- simContinuous(a, "income", method = "tabicl2", model_params = params, by = by,
                       residuals = FALSE)
    expect_equal(popData(b)$income, popData(a)$age + 0.5)
  }
  drawIncome <- function(seed, by = "strata") {
    popData(simContinuous(a, "income", method = "tabicl2", model_params = params,
                          seed = seed, by = by))$income
  }
  expect_identical(drawIncome(3), drawIncome(3))
  expect_false(identical(drawIncome(3), drawIncome(4)))
  for (by in c("strata", "none")) {
    delta <- drawIncome(3, by) - popData(a)$age
    expect_true(all(delta >= 0 & delta <= 1) && any(delta > 0 & delta < 1))
  }
  # One unique predictor combination per stratum still yields one row
  # of three probabilities. Character predictors must reach VIM as factors.
  one_grid <- s
  one_grid@sample@data$sex <- as.character(sampleData(s)$sex)
  one_grid@pop@data$sex <- rep("f", nrow(popData(s)))
  one_grid@pop@data$age <- ifelse(popData(s)$region == "a", 1L, 20L)
  single <- simCategorical(one_grid, "group", method = "tabicl2", model_params = params)
  expect_equal(as.character(popData(single)$group),
               ifelse(popData(single)$region == "a", "z", "x"))
  expect_identical(levels(popData(single)$group), levels(d$group))

  # An entire stratum can lose its training rows after missing-value filtering.
  incomplete <- s
  incomplete@sample@data$group[d$region == "a"] <- NA
  incomplete@sample@data$income[d$region == "a"] <- NA_real_
  expect_error(simCategorical(incomplete, "group", method = "tabicl2", model_params = params),
               "No complete TabICL2 training rows")
  expect_error(simContinuous(incomplete, "income", method = "tabicl2", model_params = params),
               "No finite TabICL2 responses")

  # Constant responses within a group need no estimator.
  d$group <- d$region
  d$income <- as.numeric(d$region)
  inp <- specifyInput(data = d, hhid = "hh", hhsize = "size", strata = "region",
                      population = TRUE)
  constant <- simStructure(inp, method = "direct", basicHHvars = c("age", "sex"))
  a <- simCategorical(constant, "group", method = "tabicl2", model_params = params)
  b <- simContinuous(a, "income", method = "tabicl2", model_params = params)
  expect_equal(as.character(popData(a)$group), as.character(popData(a)$region))
  expect_equal(popData(b)$income, as.numeric(popData(b)$region))

  params$tabicl_module$TabICLClassifier <- function(...) {
    list(fit = function(x, y) NULL, classes_ = c("x", "y", "z"),
         predict_proba = function(x) matrix(1 / 3, nrow(x), 3))
  }
  draw <- function(seed) {
    popData(simCategorical(s, "group", method = "tabicl2",
                           model_params = params, seed = seed))$group
  }
  limited <- simCategorical(s, "group", method = "tabicl2", model_params = params,
                            limit = list(sex = list(f = "y", m = "x")))
  expect_equal(as.character(popData(limited)$group),
               ifelse(popData(limited)$sex == "f", "y", "x"))
  expect_identical(draw(4), draw(4))
  expect_false(identical(draw(4), draw(5)))
  expect_error(simCategorical(s, "group", method = "tabicl2", model_params = list(2L)),
               "named list")

  # Within both strata the two outcomes have equal counts and weights 1:3.
  d$w <- rep(c(1, 1, 3, 3), 20)
  d$group <- factor(ifelse(d$w == 1, "low", "high"))
  d$income <- ifelse(d$w == 1, 0, 100)
  inp <- specifyInput(data = d, hhid = "hh", hhsize = "size", strata = "region",
                      weight = "w")
  weighted <- simStructure(inp, method = "direct", basicHHvars = c("age", "sex"))
  params$tabicl_module <- list(
    TabICLClassifier = function(...) {
      list(classes_ = c("low", "high"),
           fit = function(x, y) {
             stopifnot(!"w" %in% names(x), length(y) == 40, sum(y == "high") == 30)
           },
           predict_proba = function(x) matrix(c(0.25, 0.75), nrow(x), 2, byrow = TRUE))
    },
    TabICLRegressor = function(...) {
      average <- NULL
      list(fit = function(x, y) {
             stopifnot(!"w" %in% names(x))
             average <<- mean(y)
           },
           predict = function(x, output_type) {
             stopifnot(output_type == "raw_quantiles")
             matrix(average, nrow(x), 3)
           })
    })
  a <- simCategorical(weighted, "group", method = "tabicl2", model_params = params)
  expect_false(anyNA(popData(a)$group))
  for (by in c("strata", "none")) {
    b <- simContinuous(weighted, "income", method = "tabicl2", model_params = params,
                       by = by, seed = 12, zeros = FALSE)
    expect_true(all(popData(b)$income == 75))
  }
  # Both stages use the weighted training rows. Only the classifier sees zeros.
  params$model_path <- "regression"
  params$zero_model_path <- "classification"
  params$tabicl_module$TabICLClassifier <- function(model_path, ...) {
    stopifnot(model_path == "classification")
    list(classes_ = c("zero", "nonzero"),
         fit = function(x, y) {
           stopifnot(!"w" %in% names(x), mean(y == "zero") == 0.25)
         },
         predict_proba = function(x) cbind(as.numeric(x$age <= 10),
                                             as.numeric(x$age > 10)))
  }
  twoStage <- function(obj, by = "strata", seed = 8, residuals = TRUE) {
    popData(simContinuous(obj, "income", method = "tabicl2", model_params = params,
                          by = by, seed = seed, residuals = residuals))$income
  }
  age <- popData(weighted)$age
  expect_equal(twoStage(weighted), ifelse(age <= 10, 0, 100))

  # A variable nonzero response exercises the regressor and row alignment.
  d$income <- ifelse(d$w == 1, 0, d$age - 12.5)
  inp <- specifyInput(data = d, hhid = "hh", hhsize = "size", strata = "region",
                      weight = "w")
  mixed <- simStructure(inp, method = "direct", basicHHvars = c("age", "sex"))
  params$tabicl_module$TabICLRegressor <- function(model_path, ...) {
    stopifnot(model_path == "regression")
    list(fit = function(x, y) {
           stopifnot(all(y != 0), any(y < 0), all(y == x$age - 12.5))
         },
         predict = function(x, output_type = "mean") {
           stopifnot(all(x$age > 10))
           if (output_type == "mean") return(x$age)
           cbind(x$age - 1, x$age, x$age + 1)
         })
  }
  age <- popData(mixed)$age
  for (by in c("strata", "none")) {
    expect_equal(twoStage(mixed, by, residuals = FALSE), ifelse(age <= 10, 0, age))
    y <- twoStage(mixed, by)
    expect_equal(y == 0, age <= 10)
    expect_true(all(abs(y[age > 10] - age[age > 10]) <= 1))
  }
  # Even with variable training responses, an all-zero draw must skip regression.
  params$tabicl_module$TabICLClassifier <- function(...) {
    list(classes_ = c("nonzero", "zero"), fit = function(x, y) NULL,
         predict_proba = function(x) cbind(rep(0, nrow(x)), rep(1, nrow(x))))
  }
  expect_identical(twoStage(mixed), numeric(nrow(popData(mixed))))

  # Random classification is seed-controlled even with constant nonzero values.
  params$tabicl_module$TabICLClassifier <- function(...) {
    list(classes_ = c("nonzero", "zero"), fit = function(x, y) NULL,
         predict_proba = function(x) matrix(0.5, nrow(x), 2))
  }
  expect_identical(twoStage(weighted), twoStage(weighted))
  expect_false(identical(twoStage(weighted), twoStage(weighted, seed = 9)))
  # No estimator is needed for strata containing only one distinct value.
  d$income <- ifelse(d$region == "a", 0, -10)
  inp <- specifyInput(data = d, hhid = "hh", hhsize = "size", strata = "region",
                      population = TRUE)
  simple <- simStructure(inp, method = "direct", basicHHvars = c("age", "sex"))
  expect_equal(twoStage(simple), ifelse(popData(simple)$region == "a", 0, -10))

  # Stage two must only see nonzeros. Return reversed class orders to
  # check that sign probabilities are selected by name.
  params$tabicl_module$TabICLClassifier <- function(model_path, ...) {
    stopifnot(model_path == "classification")
    model <- new.env()
    model$fit <- function(x, y) {
      if ("zero" %in% y) {
        model$classes_ <- c("zero", "nonzero")
        stopifnot(mean(y == "zero") == 0.25)
      } else {
        model$classes_ <- c("positive", "negative")
        stopifnot(all((y == "negative") == (x$age < 12.5)))
      }
    }
    model$predict_proba <- function(x) {
      if ("zero" %in% model$classes_) {
        first <- x$age <= 5
      } else {
        stopifnot(all(x$age > 5))
        first <- x$age > 12.5
      }
      cbind(as.numeric(first), as.numeric(!first))
    }
    model
  }
  params$tabicl_module$TabICLRegressor <- function(...) {
    negative <- NULL
    list(fit = function(x, y) {
           negative <<- all(x$age < 12.5)
           stopifnot(all(y == abs(x$age - 12.5)), negative || all(x$age > 12.5))
         },
         predict = function(x, output_type = "mean") {
           stopifnot(all((x$age < 12.5) == negative))
           if (output_type == "mean") return(x$age)
           # Force extrapolation through zero for both signs.
           matrix(-1, nrow(x), 3)
         })
  }
  threeStage <- function(obj, by = "strata", residuals = TRUE) {
    popData(simContinuous(obj, "income", method = "tabicl2", model_params = params,
                          negatives = TRUE, by = by, seed = 8, residuals = residuals))$income
  }
  expected <- ifelse(age <= 5, 0, ifelse(age < 12.5, -age, age))
  for (by in c("strata", "none")) {
    expect_equal(threeStage(mixed, by, FALSE), expected)
    expect_equal(sign(threeStage(mixed, by)), sign(expected))
  }
  expect_equal(threeStage(simple), ifelse(popData(simple)$region == "a", 0, -10))
  expect_error(simContinuous(mixed, "income", method = "tabicl2",
                             zeros = FALSE, negatives = TRUE), "zeros = TRUE")
  expect_error(simContinuous(mixed, "income", method = "lm", negatives = TRUE),
               "tabicl2")
  expect_error(simContinuous(mixed, "income", method = "tabicl2", negatives = NA),
               "TRUE or FALSE")

  # No observed zeros. One negative donor and one positive magnitude
  # must bypass both regressions, even if the classifier sees both signs.
  d$income <- 7
  d$income[1] <- -11
  inp <- specifyInput(data = d, hhid = "hh", hhsize = "size", strata = "region",
                      population = TRUE)
  sparse <- simStructure(inp, method = "direct", basicHHvars = c("age", "sex"))
  params$tabicl_module$TabICLClassifier <- function(...) {
    list(classes_ = c("negative", "positive"),
         fit = function(x, y) stopifnot(sum(y == "negative") == 1L),
         predict_proba = function(x) matrix(0.5, nrow(x), 2))
  }
  params$tabicl_module$TabICLRegressor <- function(...) stop("unexpected fit")
  y <- threeStage(sparse, "none")
  expect_equal(sort(unique(y)), c(-11, 7))
  expect_identical(y, threeStage(sparse, "none"))
  expect_true(all(threeStage(sparse)[popData(sparse)$region == "b"] == 7))

  # Two sparse groups use a single pool. A group at the threshold fits
  # locally, and a group with no loss never receives a negative sign.
  d <- data.frame(hh = 1:32, size = 1L, region = factor(rep(letters[1:4], 8)),
                  age = rep(1:8, each = 4), w = 1, income = 9)
  d$income[c(1, 2, 3, 7, 11)] <- -c(10, 20, 30, 40, 50)
  d$income[5] <- -999
  d$w[5] <- 0
  train <- specifyInput(d, hhid = "hh", hhsize = "size", strata = "region", weight = "w")
  pop <- specifyInput(d[c("hh", "size", "region", "age")], hhid = "hh",
                      hhsize = "size", strata = "region", population = TRUE)
  grouped <- new("simPopObj", sample = train, pop = pop, basicHHvars = "age")
  fits <- list()
  params$tabicl_module$TabICLClassifier <- function(...) {
    list(classes_ = c("positive", "negative"), fit = function(x, y) NULL,
         predict_proba = function(x) cbind(as.numeric(x$age > 2), as.numeric(x$age <= 2)))
  }
  params$tabicl_module$TabICLRegressor <- function(...) {
    avg <- NULL
    list(fit = function(x, y) {
           fits[[length(fits) + 1L]] <<- sort(y)
           avg <<- mean(y)
         },
         predict = function(x, output_type = "mean") {
           if (output_type == "mean") return(rep(avg, nrow(x)))
           matrix(avg, nrow(x), 3)
         })
  }
  pooled <- function(min_negative, residuals = FALSE) {
    popData(simContinuous(grouped, "income", method = "tabicl2", negatives = TRUE,
                          min_negative = min_negative, model_params = params,
                          residuals = residuals, seed = 12))$income
  }
  expect_identical(formals(simContinuous)$min_negative, 2L)
  expect_equal(pooled(3), c(rep(c(-30, -30, -40, 9), 2), rep(9, 24)))
  expect_equal(fits, list(c(30, 40, 50), c(10, 20, 30, 40, 50)))
  expect_equal(pooled(0), c(rep(c(-10, -20, -40, 9), 2), rep(9, 24)))
  expect_equal(pooled(5, TRUE), c(rep(c(-30, -30, -30, 9), 2), rep(9, 24)))
  expect_equal(sampleData(grouped)$income, d$income)
  # Only the pooled magnitude model gets the grouping variable automatically.
  # Make predictions depend on its actual values to check row alignment.
  original_backend <- params$tabicl_module$TabICLRegressor
  params$tabicl_module$TabICLRegressor <- function(...) {
    local_fit <- FALSE
    list(fit = function(x, y) {
           local_fit <<- length(y) == 3L
           if (local_fit) {
             stopifnot(!"region" %in% names(x))
           } else {
             stopifnot(is.factor(x$region), sum(names(x) == "region") == 1L,
                       identical(as.character(x$region), c("a", "b", "c", "c", "c")))
           }
         },
         predict = function(x) {
           if (local_fit) return(rep(40, nrow(x)))
           stopifnot(is.factor(x$region), sum(names(x) == "region") == 1L)
           10 * as.numeric(x$region)
         })
  }
  expect_equal(pooled(2), c(rep(c(-10, -20, -40, 9), 2), rep(9, 24)))
  default_fit <- simContinuous(grouped, "income", method = "tabicl2", negatives = TRUE,
                               model_params = params, residuals = FALSE, seed = 12)
  expect_equal(popData(default_fit)$income, pooled(2))
  explicit <- simContinuous(grouped, "income", method = "tabicl2", negatives = TRUE,
                            min_negative = 5L, regModel = ~ age + region, model_params = params,
                            residuals = FALSE, seed = 12)
  expect_equal(popData(explicit)$income, c(rep(c(-10, -20, -30, 9), 2), rep(9, 24)))
  # A custom grouping column replaces the default strata in the pooled fit.
  other <- grouped
  other@sample@data$district <- other@sample@data$region
  other@pop@data$district <- other@pop@data$region
  other@sample@strata <- other@pop@strata <- "district"
  custom <- simContinuous(other, "income", method = "tabicl2", negatives = TRUE,
                          min_negative = 5L, by = "region", model_params = params,
                          residuals = FALSE, seed = 12)
  expect_equal(popData(custom)$income, popData(explicit)$income)
  params$tabicl_module$TabICLRegressor <- original_backend
  fits <- list()
  # The largest survey weight gives the last loss three of five pooled rows.
  d$w[c(1, 2, 3, 7, 11)] <- c(1, 1, 1, 1, 6)
  grouped@sample <- specifyInput(d, hhid = "hh", hhsize = "size", strata = "region",
                                 weight = "w")
  fits <- list()
  weighted_values <- pooled(5)
  expect_equal(length(fits), 1L)
  expect_equal(sum(fits[[1]] == 50), 3L)
  expect_equal(length(fits[[1]]), 5L)
  expect_equal(unique(weighted_values[weighted_values < 0]), -mean(fits[[1]]))
  for (bad in list(-1, NA, Inf, 1.5, c(1, 2))) {
    expect_error(pooled(bad), "min_negative")
  }
}
