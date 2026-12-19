# Run separately for each method, then source the scoring script.
# Rscript inst/benchmarks/eusilc.R xgboost results
# Rscript inst/benchmarks/eusilc.R tabicl2 results
# Append income to both commands to run only the continuous comparisons.
# Set RETICULATE_PYTHON and optionally TABICL_CLASSIFIER / TABICL_REGRESSOR
# (local checkpoint paths). Each process starts with a fresh R session.
args <- commandArgs(TRUE)
method <- match.arg(args[1], c("xgboost", "tabicl2"))
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
library(simPop)
data(eusilcS)
d <- subset(eusilcS, age >= 16)
stopifnot(!anyNA(d))
set.seed(20261218)
hh <- unique(d[c("db030", "db040")])
hh$fold <- ave(hh$db030, hh$db040, FUN = function(x) sample(rep(1:3, length.out = length(x))))
fold <- hh$fold[match(d$db030, hh$db030)]
params <- function(cat) {
  if (method == "xgboost") {
    if (cat) return(list(nthread = 1L))
    # simContinuous replaces the entire parameter list when supplied.
    return(list(nthread = 1L, learning_rate = 0.1, max_depth = 32L,
                min_child_weight = 0, min_split_loss = 0, subsample = 1,
                lambda = 0, objective = "reg:squarederror", eval_metric = "rmse"))
  }
  path <- Sys.getenv(if (cat) "TABICL_CLASSIFIER" else "TABICL_REGRESSOR")
  p <- list(device = "cpu", n_jobs = 1L, n_estimators = 8L)
  if (nzchar(path)) {
    p$model_path <- path
    p$allow_auto_download <- FALSE
  }
  p
}
for (k in 1:3) {
  test <- d[fold == k, ]
  train <- specifyInput(d[fold != k, ], hhid = "db030", hhsize = "hsize",
                        strata = "db040", weight = "rb050")
  # Supply the same held-out covariates to both functions, without either outcome.
  pop <- specifyInput(test[c("db030", "hsize", "db040", "age", "rb090")],
                      hhid = "db030", hhsize = "hsize", strata = "db040", population = TRUE)
  obj <- new("simPopObj", sample = train, pop = pop, basicHHvars = c("age", "rb090"))
  stopifnot(identical(test$db030, pop@data$db030), identical(test$age, pop@data$age),
            identical(test$rb090, pop@data$rb090))
  tasks <- c("pl030", "netIncome", if (method == "xgboost") "residuals" else "predictive")
  if (method == "tabicl2") tasks <- c(tasks, "two_stage", "three_stage", "pooled")
  if (identical(args[3], "income")) tasks <- tasks[-1]
  if (method == "tabicl2" && args[3] %in% c("two_stage", "three_stage", "pooled")) tasks <- args[3]
  for (task in tasks) {
    cat("Starting", method, k, task, format(Sys.time()), "\n")
    categorical <- task == "pl030"
    p <- params(categorical)
    staged <- task %in% c("two_stage", "three_stage", "pooled")
    if (staged) p$zero_model_path <- params(TRUE)$model_path
    elapsed <- system.time({
      fit <- if (categorical) {
        simCategorical(obj, "pl030", method = method, model_params = p, seed = 41 + k, nr_cpus = 1)
      } else {
        simContinuous(obj, "netIncome", method = method, model_params = p,
                      log = FALSE, alpha = NULL, zeros = staged,
                      negatives = task %in% c("three_stage", "pooled"),
                      min_negative = if (task == "pooled") 5L else 0L,
                      residuals = staged || task %in% c("residuals", "predictive"),
                      seed = 41 + k, nr_cpus = 1)
      }
    })[["elapsed"]]
    y <- popData(fit)[[if (categorical) "pl030" else "netIncome"]]
    stopifnot(length(y) == nrow(test), !anyNA(y), categorical || all(is.finite(y)))
    saveRDS(list(idx = which(fold == k), y = y, seconds = elapsed),
            file.path(out, paste(method, task, k, "rds", sep = ".")))
    cat("Elapsed", elapsed, "\n")
  }
}
