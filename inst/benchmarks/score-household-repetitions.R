# From the package root, with the environment from eusilc-household.R:
# for i in {1..10}; do
#   for m in xgboost tabicl2; do
#     Rscript inst/benchmarks/eusilc-household.R "$m" "results/$i" "$i"
#   done
# done
# Rscript inst/benchmarks/score-household-repetitions.R results 10
args <- commandArgs(TRUE)
root <- args[1]
n <- as.integer(args[2])
stopifnot(n >= 2L)
folders <- file.path(root, seq_len(n))
splits <- lapply(folders, function(path) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("inst/benchmarks/score-eusilc-household.R", shQuote(path)),
                    stdout = file.path(path, "scores.log"))
  stopifnot(status == 0L)
  readRDS(file.path(path, "tabicl2-households.rds"))$fold
})
stopifnot(!anyDuplicated(splits))
collect <- function(name) {
  do.call(rbind, lapply(seq_len(n), function(i) {
    data.frame(repetition = i, read.csv(file.path(folders[i], paste0(name, ".csv"))))
  }))
}
save_table <- function(x, name) write.csv(x, file.path(root, paste0(name, ".csv")), row.names = FALSE)
scores <- collect("household-results")
save_table(scores, "folds-and-totals")
activity <- collect("pooling-activity")
save_table(activity, "pooling")
sparse <- collect("sparse-regions")
totals <- subset(scores, fold == 0)
stopifnot(identical(totals$mode, sparse$mode), identical(totals$repetition, sparse$repetition))
totals$sparse_w1 <- sparse$loss_w1
totals$sparse_losses <- sparse$losses
save_table(totals, "repetitions")
metrics <- c("overall_w1", "loss_w1", "sparse_w1", "region_w1", "negative_pct",
             "zero_pct", "mean_loss", "negative_n", "seconds")
summarize <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(data.frame(n = 0, mean = NA, sd = NA, median = NA, min = NA, max = NA))
  data.frame(n = length(x), mean = mean(x), sd = sd(x), median = median(x), min = min(x), max = max(x))
}
by_mode <- split(totals, totals$mode)
stats <- do.call(rbind, lapply(by_mode, function(z) {
  do.call(rbind, lapply(metrics, function(m) data.frame(mode = z$mode[1], metric = m, summarize(z[[m]]))))
}))
save_table(stats, "stability")
# Positive differences favour the reference. Exclude undefined distances
# when a repetition has no observed or no simulated sparse losses.
pairs <- combn(c("direct", "residuals", "local", "singleton", "pooled"), 2, simplify = FALSE)
paired <- do.call(rbind, lapply(pairs, function(pair) {
  do.call(rbind, lapply(c("overall_w1", "loss_w1", "sparse_w1"), function(m) {
    delta <- by_mode[[pair[2]]][[m]] - by_mode[[pair[1]]][[m]]
    delta <- delta[is.finite(delta)]
    data.frame(reference = pair[1], method = pair[2], metric = m, summarize(delta),
               wins = sum(delta < -1e-6), ties = sum(abs(delta) <= 1e-6), worse = sum(delta > 1e-6))
  }))
}))
save_table(paired, "paired")
print(stats, digits = 4)
print(paired, digits = 4)

# Show paired differences because the variation between splits can dwarf
# the changes caused by switching the pooling threshold.
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(file.path(root, "pooling-stability.png"), width = 1800, height = 960,
                res = 170, background = "white")
  ink <- "#193147"
  accent <- c("#126EAE", "#B24C1D")
  par(mfrow = c(1, 3), oma = c(4, 4, 5, 1), mar = c(3, 1, 3, 1.5),
      family = "sans", las = 1, col.axis = ink, col.main = ink, tcl = 0)
  panels <- c(overall_w1 = "All income", loss_w1 = "Losses only", sparse_w1 = "Losses in sparse strata")
  for (m in names(panels)) {
    delta <- sapply(c("singleton", "pooled"), function(mode)
      by_mode[[mode]][[m]] - by_mode$local[[m]])
    lim <- max(abs(delta), 1e-4, na.rm = TRUE) * 1.08
    plot(NA, xlim = c(-lim, lim), ylim = c(.45, n + .55), axes = FALSE, xlab = "", ylab = "")
    abline(h = seq_len(n), col = "#E6EBF0")
    abline(v = 0, col = "#8394A2", lwd = 1.5)
    axis(1, lwd = 0, cex.axis = .85)
    if (m == "overall_w1") axis(2, at = n:1, labels = seq_len(n), lwd = 0)
    for (j in 1:2) {
      y <- n:1 + c(.14, -.14)[j]
      segments(0, y, delta[,j], y, col = accent[j], lwd = 2)
      points(delta[,j], y, col = accent[j], pch = c(16, 17)[j], cex = 1.15)
    }
    title(panels[m], cex.main = 1.1)
  }
  mtext("How pooling changes distribution error", side = 3, outer = TRUE,
        adj = .01, line = 2.8, font = 2, cex = 1.25, col = ink)
  mtext("Change in weighted Wasserstein distance from min_negative = 0. Left of zero is better. Each row is one repetition.",
        side = 3, outer = TRUE, adj = .01, line = .95, cex = .85, col = ink)
  mtext("Repetition", side = 2, outer = TRUE, las = 0, line = 1.6, col = ink, cex = .85)
  mtext("Blue circles   min_negative = 2", side = 1, outer = TRUE, adj = .01,
        line = .7, col = accent[1], font = 2, cex = .84)
  mtext("Orange triangles   min_negative = 5", side = 1, outer = TRUE, adj = .49,
        line = .7, col = accent[2], font = 2, cex = .84)
  mtext("Sparse strata have 1–4 training losses.", side = 1, outer = TRUE, adj = .99,
        line = .7, col = ink, cex = .8)
  dev.off()
}
