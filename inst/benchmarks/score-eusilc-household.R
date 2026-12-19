# Rscript inst/benchmarks/score-eusilc-household.R results
out <- commandArgs(TRUE)[1]
d <- readRDS(file.path(out, "tabicl2-households.rds"))
stopifnot(identical(d, readRDS(file.path(out, "xgboost-households.rds"))))
thresholds <- c(local = 0L, singleton = 2L, pooled = 5L)
modes <- c("direct", "residuals", names(thresholds))
read_mode <- function(mode) {
  parts <- lapply(1:3, function(k) {
    part <- readRDS(file.path(out, paste(mode, k, "rds", sep = ".")))
    stopifnot(identical(part$id, d$db030[d$fold == k]), all(is.finite(part$y)))
    data.frame(id = part$id, y = part$y, seconds = part$seconds)
  })
  dat <- do.call(rbind, parts)
  dat[match(d$db030, dat$id), ]
}
runs <- setNames(lapply(modes, read_mode), modes)
runs$survey <- data.frame(y = d$hgrossminus, seconds = NA_real_)
x <- d$hgrossminus
loss_counts <- table(d$db040[x < 0], factor(d$fold[x < 0], levels = 1:3))
training_counts <- rowSums(loss_counts) - loss_counts
d$loss_train_n <- training_counts[cbind(as.integer(d$db040), d$fold)]
d$sparse <- d$loss_train_n > 0 & d$loss_train_n < 5
# Weighted 1-Wasserstein distance between distributions, including when
# the two negative subsets contain different numbers of households.
w1 <- function(x, y, wx, wy) {
  if (!length(x) || !length(y)) return(NA_real_)
  z <- c(x, y)
  i <- order(z)
  mass <- c(wx / sum(wx), -wy / sum(wy))
  sum(diff(z[i]) * abs(head(cumsum(mass[i]), -1)))
}
score <- function(mode, k) {
  run <- runs[[mode]]
  i <- which(k == 0 | d$fold == k)
  a <- x[i]
  b <- run$y[i]
  w <- d$rb050[i] / sum(d$rb050[i])
  j <- order(b)
  q <- function(p) b[j][which(cumsum(w[j]) >= p)[1]]
  g <- d$db040[i]
  rdist <- sum(vapply(split(seq_along(w), g), function(r) {
    sum(w[r]) * w1(a[r], b[r], w[r], w[r])
  }, numeric(1)))
  rate_mae <- function(y, z) 100 * sum(abs(tapply(w * (y - z), g, sum)))
  tm <- run$seconds[i][!duplicated(d$fold[i])]
  data.frame(mode, min_negative = unname(thresholds[mode]), fold = k, n = length(i), seconds = median(tm),
    mean = sum(b * w), sd = sqrt(sum(w * (b - sum(b * w))^2)),
    p10 = q(.1), p50 = q(.5), p95 = q(.95),
    negative_n = sum(b < 0), negative_pct = 100 * sum(w[b < 0]),
    zero_pct = 100 * sum(w[b == 0]), positive_pct = 100 * sum(w[b > 0]),
    mean_loss = if (any(b < 0)) weighted.mean(-b[b < 0], w[b < 0]) else NA_real_,
    loss_w1 = w1(-a[a < 0], -b[b < 0], w[a < 0], w[b < 0]),
    overall_w1 = w1(a, b, w, w), region_w1 = rdist,
    region_loss_rate_mae_pp = rate_mae(a < 0, b < 0),
    region_zero_rate_mae_pp = rate_mae(a == 0, b == 0))
}
tab <- do.call(rbind, lapply(names(runs), function(mode)
  do.call(rbind, lapply(0:3, function(k) score(mode, k)))))
write.csv(tab, file.path(out, "household-results.csv"), row.names = FALSE)
print(tab[tab$fold == 0, ], digits = 5)
region <- do.call(rbind, lapply(split(seq_len(nrow(d)), list(d$db040, d$fold)), function(i) {
  z <- data.frame(region = d$db040[i[1]], fold = d$fold[i[1]], n = length(i),
                  train_losses = d$loss_train_n[i[1]], sparse = d$sparse[i[1]])
  training <- x[d$fold != z$fold & x < 0]
  for (mode in names(runs)) {
    y <- runs[[mode]]$y[i]
    z[[paste0(mode, "_n")]] <- sum(y < 0)
    z[[paste0(mode, "_mean_loss")]] <- if (any(y < 0))
      weighted.mean(-y[y < 0], d$rb050[i][y < 0]) else NA_real_
    if (mode != "survey") z[[paste0(mode, "_matches")]] <-
      sum(round(y[y < 0], 2) %in% round(training, 2))
  }
  z
}))
write.csv(region, file.path(out, "household-regions.csv"), row.names = FALSE)
print(region[region$sparse, ])
# Separate eligibility from actual use: only simulated losses enter a pooled fit.
activity <- do.call(rbind, lapply(names(thresholds), function(mode) {
  limit <- thresholds[[mode]]
  eligible <- region$train_losses > 0 & region$train_losses < limit
  count <- region[[paste0(mode, "_n")]]
  data.frame(mode, min_negative = limit, eligible_region_folds = sum(eligible),
             active_region_folds = sum(eligible & count > 0),
             eligible_households = sum(region$n[eligible]),
             observed_losses_in_eligible = sum(region$survey_n[eligible]),
             simulated_losses_pooled = sum(count[eligible]),
             matches_all = sum(region[[paste0(mode, "_matches")]]),
             matches_pooled = sum(region[[paste0(mode, "_matches")]][eligible]),
             changed_sign_vs_local = sum(sign(runs$local$y) != sign(runs[[mode]]$y)))
}))
print(activity)
write.csv(activity, file.path(out, "pooling-activity.csv"), row.names = FALSE)
sparse <- do.call(rbind, lapply(names(runs), function(mode) {
  y <- runs[[mode]]$y
  a <- which(d$sparse & x < 0)
  b <- which(d$sparse & y < 0)
  data.frame(mode, min_negative = unname(thresholds[mode]), n = sum(d$sparse), losses = length(b),
             mean_loss = if (length(b)) weighted.mean(-y[b], d$rb050[b]) else NA_real_,
             loss_w1 = w1(-x[a], -y[b], d$rb050[a], d$rb050[b]),
             cent_matches = if (mode == "survey") NA else
               sum(region[[paste0(mode, "_matches")]][region$sparse]))
}))
print(sparse)
write.csv(sparse, file.path(out, "sparse-regions.csv"), row.names = FALSE)

# Plot the loss distribution separately from the full household outcome.
if (requireNamespace("ragg", quietly = TRUE)) {
  colours <- c(local = "#2164A3", singleton = "#BD810B", pooled = "#008469", survey = "#233650",
               direct = "#BE5D22", residuals = "#945293")
  labels <- c(local = "TabICL2 (0)", singleton = "TabICL2 (2)", pooled = "TabICL2 (5)", survey = "Survey",
              direct = "XGBoost direct", residuals = "XGBoost + residuals")
  ragg::agg_png(file.path(out, "household.png"), width = 1750, height = 880,
                res = 160, background = "white")
  par(mfrow = c(1, 2), oma = c(3, 0, 4, 1), family = "sans", las = 1,
      fg = colours["survey"], col.axis = colours["survey"], col.main = colours["survey"], tcl = 0)
  bars <- tab[tab$fold == 0 & tab$mode != "survey", ]
  bars <- bars[order(bars$overall_w1, decreasing = TRUE), ]
  par(mar = c(4, 10.3, 3, 1.5))
  at <- barplot(bars$overall_w1, horiz = TRUE, col = colours[bars$mode],
                border = NA, axes = FALSE, xlim = c(0, 1.32 * max(bars$overall_w1)))
  axis(2, at = at[, 1], labels = labels[bars$mode], lwd = 0, cex.axis = .82)
  text(bars$overall_w1, at[, 1], format(round(bars$overall_w1, 2), big.mark = ",", nsmall = 2),
       pos = 4, col = colours["survey"], cex = .9)
  title("Overall distribution error", adj = 0, line = 1, cex.main = 1.06)
  mtext("Wasserstein distance (lower is better)", 1, line = 2.2, cex = .78)
  par(mar = c(4, 4, 3, 1))
  probs <- seq(0.01, .99, .001)
  show <- c(names(thresholds), "survey")
  q <- sapply(runs[show], function(run) {
    i <- which(run$y < 0)
    i <- i[order(-run$y[i])]
    -run$y[i][findInterval(probs, cumsum(d$rb050[i]) / sum(d$rb050[i])) + 1L]
  })
  plot(NA, xlim = c(0, 100), ylim = range(0, q), axes = FALSE, xlab = "", ylab = "")
  abline(h = axTicks(2), col = "#E6EBEF")
  axis(1, lwd = 0, cex.axis = .85)
  axis(2, lwd = 0, cex.axis = .85)
  for (nm in show) lines(100 * probs, q[,nm], col = colours[nm], lwd = 2.8,
                        lty = if (nm == "survey") 2 else 1)
  title("Loss amounts only", adj = 0, line = 1, cex.main = 1.06)
  mtext("Percentile of absolute loss", 1, line = 2.2, cex = .78)
  legend("topleft", legend = labels[show], col = colours[show], lty = c(1,1,1,2), lwd = 2.8,
         bty = "n", cex = .82, text.col = colours["survey"])
  mtext("EU-SILC 2013  |  Household income simulation", side = 3, outer = TRUE,
        adj = .04, line = 1.1, font = 2, cex = 1.22, col = colours["survey"])
  mtext("5,977 households   •   175 observed losses   •   Three folds   •   Numbers in parentheses give min_negative",
        side = 1, outer = TRUE, adj = .04, line = .55, cex = .77, col = "#495F72")
  dev.off()
}
