# Rscript inst/benchmarks/eusilc-household.R tabicl2 results
# Rscript inst/benchmarks/eusilc-household.R xgboost results
# Set RETICULATE_PYTHON and optionally TABICL_CLASSIFIER and TABICL_REGRESSOR.
# Optional third argument is the repetition index (1 reproduces the original).
# Use the same index and a separate output directory per pair of methods.
args <- commandArgs(TRUE)
rep_id <- if (length(args) >= 3L) as.integer(args[3]) else 1L
stopifnot(is.finite(rep_id), rep_id >= 1L)
offset <- rep_id - 1L
method <- match.arg(args[1], c("tabicl2", "xgboost"))
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
library(simPop)
data(eusilc13puf)
s <- eusilc13puf
s$age <- as.numeric(as.character(s$age))
vars <- c("db030", "db040", "hsize", "rb050", "hgrossminus")
d <- unique(s[vars])
stopifnot(!anyDuplicated(d$db030))
# All household members contribute to the demographic predictors.
d <- merge(d, aggregate(list(mean_age = s$age, female_share = as.numeric(s$rb090 == "female")),
                        list(db030 = s$db030), mean), by = "db030")
d$hsize <- as.numeric(as.character(d$hsize))
stopifnot(!anyNA(d), nrow(d) == length(unique(s$db030)))
set.seed(20261218 + offset)
d$fold <- ave(d$db030, d$db040, FUN = function(x) sample(rep(1:3, length.out = length(x))))
saveRDS(d, file.path(out, paste0(method, "-households.rds")))
if (method == "tabicl2") {
  p <- list(device = "cpu", n_jobs = 1L, n_estimators = 8L)
  if (nzchar(Sys.getenv("TABICL_REGRESSOR"))) {
    p$model_path <- Sys.getenv("TABICL_REGRESSOR")
    p$zero_model_path <- Sys.getenv("TABICL_CLASSIFIER")
    p$allow_auto_download <- FALSE
  }
  modes <- c(local = 0L, singleton = 2L, pooled = 5L)
} else {
  p <- list(nthread = 1L, learning_rate = 0.1, max_depth = 32L, min_child_weight = 0,
            min_split_loss = 0, subsample = 1, lambda = 0,
            objective = "reg:squarederror", eval_metric = "rmse")
  modes <- c(direct = 0L, residuals = 0L)
}
for (k in 1:3) {
  test <- d[d$fold == k, ]
  predictors <- c("mean_age", "female_share")
  train <- specifyInput(d[d$fold != k, ], hhid = "db030", hhsize = "hsize",
                        strata = "db040", weight = "rb050")
  pop <- specifyInput(test[c("db030", "db040", "hsize", predictors)],
                      hhid = "db030", hhsize = "hsize", strata = "db040", population = TRUE)
  obj <- new("simPopObj", sample = train, pop = pop, basicHHvars = predictors)
  stopifnot(identical(test$db030, pop@data$db030))
  # Rotate which method runs first in each fold.
  order_k <- (seq_along(modes) + k - 2L) %% length(modes) + 1L
  for (mode in names(modes)[order_k]) {
    cat(format(Sys.time()), k, mode, "starting\n")
    elapsed <- system.time({
      fit <- simContinuous(obj, "hgrossminus", method = method, model_params = p,
                           zeros = method == "tabicl2", negatives = method == "tabicl2",
                           min_negative = modes[[mode]],
                           residuals = mode != "direct", log = FALSE, alpha = NULL,
                           seed = 41 + k + 3L * offset, nr_cpus = 1)
    })[["elapsed"]]
    y <- popData(fit)$hgrossminus
    stopifnot(length(y) == nrow(test), all(is.finite(y)))
    saveRDS(list(id = test$db030, y = y, seconds = elapsed),
            file.path(out, paste(mode, k, "rds", sep = ".")))
    cat("Elapsed", elapsed, "losses", sum(y < 0), "\n")
  }
}
