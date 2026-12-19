# Rscript inst/benchmarks/eusilc-loss-diagnostic.R results
# Conditional diagnostic only: assume the sign is known, and predict the
# magnitude of actual losses in eligible regions using training losses alone.
out <- commandArgs(TRUE)[1]
library(simPop)
d <- readRDS(file.path(out, "tabicl2-households.rds"))
d <- d[d$hgrossminus < 0, ]
p <- list(device = "cpu", n_jobs = 1L, n_estimators = 8L)
if (nzchar(Sys.getenv("TABICL_REGRESSOR"))) {
  p$model_path <- Sys.getenv("TABICL_REGRESSOR")
  p$allow_auto_download <- FALSE
}
thresholds <- c(local = 0L, singleton = 2L, pooled = 5L)
result <- list()
for (k in 1:3) {
  tr <- d[d$fold != k, ]
  n <- table(tr$db040)
  test <- d[d$fold == k & d$db040 %in% names(n)[n > 0 & n < 5], ]
  if (!nrow(test)) next
  train <- specifyInput(tr, hhid = "db030", hhsize = "hsize",
                        strata = "db040", weight = "rb050")
  predictors <- c("mean_age", "female_share")
  pop <- specifyInput(test[c("db030", "db040", "hsize", predictors)],
                      hhid = "db030", hhsize = "hsize", strata = "db040", population = TRUE)
  obj <- new("simPopObj", sample = train, pop = pop, basicHHvars = predictors)
  stopifnot(identical(test$db030, pop@data$db030))
  # The same test cases are used even if a threshold pools none of them.
  for (mode in names(thresholds)) {
    fit <- simContinuous(obj, "hgrossminus", method = "tabicl2", model_params = p,
                         zeros = TRUE, negatives = TRUE, residuals = FALSE,
                         min_negative = thresholds[[mode]], seed = 41 + k)
    pred <- popData(fit)$hgrossminus
    stopifnot(all(is.finite(pred)), all(pred < 0))
    result[[length(result) + 1L]] <- data.frame(mode, fold = k, region = test$db040,
      weight = test$rb050, observed = -test$hgrossminus, estimated = -pred)
  }
}
scores <- do.call(rbind, result)
summary_rows <- function(x) {
  with(x, data.frame(mode = mode[1], n = nrow(x),
    mean_loss = weighted.mean(observed, weight),
    estimated_mean_loss = weighted.mean(estimated, weight),
    mae = weighted.mean(abs(estimated - observed), weight),
    rmse = sqrt(weighted.mean((estimated - observed)^2, weight))))
}
overall <- do.call(rbind, lapply(split(scores, scores$mode), summary_rows))
overall$region <- "All"
groups <- do.call(rbind, lapply(split(scores, list(scores$mode, scores$region), drop = TRUE),
                                function(x) cbind(summary_rows(x), region = x$region[1])))
summary_table <- rbind(overall, groups)
summary_table$min_negative <- thresholds[summary_table$mode]
print(summary_table)
write.csv(summary_table, file.path(out, "loss-diagnostic.csv"), row.names = FALSE)
