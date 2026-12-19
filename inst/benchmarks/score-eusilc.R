# Rscript inst/benchmarks/score-eusilc.R results
out <- commandArgs(TRUE)[1]
data("eusilcS", package = "simPop")
d <- subset(eusilcS, age >= 16)
d$ageSex <- interaction(cut(d$age, c(16, 25, 35, 45, 55, 65, 75, Inf),
                            right = FALSE), d$rb090)
read_task <- function(method, task) {
  parts <- lapply(1:3, function(k) {
    part <- readRDS(file.path(out, paste(method, task, k, "rds", sep = ".")))
    data.frame(i = part$idx, y = part$y, fold = k, seconds = part$seconds)
  })
  x <- do.call(rbind, parts)
  stopifnot(identical(sort(x$i), seq_len(nrow(d))))
  x[order(x$i), ]
}
# Integrated absolute difference between the two weighted empirical CDFs.
distance <- function(x, y, w) {
  z <- c(x, y)
  i <- order(z)
  sum(diff(z[i]) * abs(head(cumsum(c(w, -w)[i]), -1))) / sum(w)
}
stats_for <- function(dat, y, categorical) {
  w <- dat$rb050 / sum(dat$rb050)
  if (categorical) {
    shares <- function(x, group) tapply(w, list(group, x), sum, default = 0)
    tv <- function(g) 50 * sum(abs(shares(y, g) - shares(dat$pl030, g)))
    return(c(tv_pp = tv(rep(1, length(y))), age_sex_tv_pp = tv(dat$ageSex),
             region_tv_pp = tv(dat$db040),
             setNames(100 * as.numeric(shares(y, rep(1, length(y)))), paste0("status", 1:7))))
  }
  x <- dat$netIncome
  mean_err <- function(g) sum(abs(tapply(w * (y - x), g, sum)), na.rm = TRUE)
  zero_err <- function(g) {
    100 * sum(abs(tapply(w * ((y == 0) - (x == 0)), g, sum)), na.rm = TRUE)
  }
  group_distance <- function(g) {
    sum(vapply(split(seq_along(w), g, drop = TRUE), function(j) {
      sum(w[j]) * distance(x[j], y[j], w[j])
    }, numeric(1)))
  }
  i <- order(y)
  q <- function(p) y[i][which(cumsum(w[i]) >= p)[1]]
  c(wasserstein = distance(x, y, w),
    age_sex_wasserstein = group_distance(dat$ageSex),
    region_wasserstein = group_distance(dat$db040),
    age_sex_mae = mean_err(dat$ageSex),
    region_mae = mean_err(dat$db040), mean = sum(y * w),
    sd = sqrt(sum(w * (y - sum(w * y))^2)), p10 = q(.1), p50 = q(.5), p95 = q(.95),
    negative_n = sum(y < 0), zero_n = sum(y == 0), positive_n = sum(y > 0),
    negative_pct = 100 * sum(w[y < 0]), zero_pct = 100 * sum(w[y == 0]),
    positive_pct = 100 * sum(w[y > 0]),
    age_sex_zero_mae_pp = zero_err(dat$ageSex),
    region_zero_mae_pp = zero_err(dat$db040),
    individual_rmse = sqrt(sum(w * (x - y)^2)))
}
has_status <- file.exists(file.path(out, "tabicl2.pl030.3.rds"))
for (task in c(if (has_status) "pl030", "netIncome")) {
  cat_task <- task == "pl030"
  runs <- list(xgboost = read_task("xgboost", task), tabicl2 = read_task("tabicl2", task))
  if (!cat_task && file.exists(file.path(out, "xgboost.residuals.3.rds"))) {
    runs$xgb_residuals <- read_task("xgboost", "residuals")
  }
  if (!cat_task) {
    runs$tabicl_draws <- read_task("tabicl2", "predictive")
    runs$tabicl_two_stage <- read_task("tabicl2", "two_stage")
    runs$tabicl_three_stage <- read_task("tabicl2", "three_stage")
    runs$tabicl_pooled <- read_task("tabicl2", "pooled")
  }
  folds <- runs$xgboost$fold
  stopifnot(all(vapply(runs, function(x) identical(folds, x$fold), logical(1))))
  runs$reference <- data.frame(y = d[[task]], seconds = NA_real_)
  if (!cat_task) {
    # Compare each simulated loss only with the data used to train its model.
    match_counts <- lapply(setdiff(names(runs), "reference"), function(name) {
      y <- runs[[name]]$y
      do.call(rbind, lapply(1:3, function(k) {
        i <- which(folds == k & y < 0)
        train <- d[folds != k & d$netIncome < 0, ]
        local <- vapply(i, function(j) {
          any(train$netIncome == y[j] & train$db040 == d$db040[j])
        }, logical(1))
        data.frame(method = name, fold = k, training_losses = nrow(train),
                   training_regions = length(unique(train$db040)),
                   simulated_losses = length(i), local_matches = sum(local),
                   any_region_matches = sum(y[i] %in% train$netIncome),
                   cent_matches = sum(round(y[i], 2) %in% round(train$netIncome, 2)))
      }))
    })
    write.csv(do.call(rbind, match_counts), file.path(out, "loss-matches.csv"), row.names = FALSE)
    groups <- list(age_sex = d$ageSex, region = d$db040)
    rates <- lapply(names(groups), function(name) {
      g <- groups[[name]]
      shares <- sapply(runs, function(run) {
        100 * tapply(d$rb050 * (run$y == 0), g, sum) / tapply(d$rb050, g, sum)
      })
      data.frame(group = name, level = rownames(shares), shares, row.names = NULL)
    })
    write.csv(do.call(rbind, rates), file.path(out, "zero-rates.csv"), row.names = FALSE)
  }
  rows <- lapply(names(runs), function(name) {
    run <- runs[[name]]
    do.call(rbind, lapply(0:3, function(k) {
      i <- which(k == 0 | folds == k)
      s <- stats_for(d[i, ], run$y[i], cat_task)
      data.frame(method = name, fold = k, n = length(i),
                 elapsed = if (k) run$seconds[i[1]] else NA_real_, t(s))
    }))
  })
  tab <- do.call(rbind, rows)
  print(tab, digits = 5, row.names = FALSE)
  write.csv(tab, file.path(out, paste0(task, ".csv")), row.names = FALSE)
}

# Optional visual summary with held-out predictions pooled across all folds.
if (requireNamespace("ragg", quietly = TRUE)) {
  cols <- c(reference = "#233650", xgboost = "#C45518", tabicl2 = "#4683AF",
            tabicl_draws = "#8B7621", tabicl_two_stage = "#A04B78",
            tabicl_three_stage = "#526371", tabicl_pooled = "#00796E",
            xgb_residuals = "#7655A3")
  labs <- c(reference = "Survey", xgboost = "XGBoost direct", tabicl2 = "TabICL2 mean",
            tabicl_draws = "TabICL2 one-stage", tabicl_two_stage = "TabICL2 two-stage",
            tabicl_three_stage = "TabICL2 local", tabicl_pooled = "TabICL2 pooled",
            xgb_residuals = "XGBoost + residuals")
  ragg::agg_png(file.path(out, "comparison.png"), width = 1680, height = 840,
                res = 160, background = "white")
  par(mfrow = c(1, 2), oma = c(2.4, 0, 3.8, 1), family = "sans", las = 1,
      fg = cols[1], col.axis = cols[1], col.main = cols[1], tcl = 0)
  if (has_status) {
    status <- read.csv(file.path(out, "pl030.csv"))
    status <- status[status$fold == 0, ]
    par(mar = c(4, 8.5, 3, 1.5))
    shares <- as.matrix(status[paste0("status", 1:7)])
    delta <- sweep(shares, 2, shares[status$method == "reference", ])
    bound <- max(2, ceiling(max(abs(delta))))
    plot(NA, xlim = c(-bound, bound), ylim = c(.5, 8.15), axes = FALSE,
         xlab = "", ylab = "")
    abline(h = 1:7, col = "#E6EBEF")
    abline(v = 0, col = "#788899", lwd = 1.5)
    axis(1, at = pretty(c(-bound, bound)), lwd = 0, cex.axis = .85)
    axis(2, at = 7:1, labels = c("Full time", "Part time", "Unemployed",
         "Education¹", "Retired", "Other inactive", "Domestic care"), lwd = 0,
         cex.axis = .84)
    for (j in 1:2) {
      points(delta[j, ], 7:1 + c(.10, -.10)[j], pch = c(17, 16)[j],
             col = cols[status$method[j]], cex = 1.22)
    }
    legend("top", legend = c("XGBoost", "TabICL2"), pch = c(17, 16),
           col = cols[c("xgboost", "tabicl2")], bty = "n", horiz = TRUE,
           cex = .8, text.col = cols[1])
    title("Economic status", adj = 0, line = 1, cex.main = 1.08)
    mtext("Simulated minus survey share (pp)", 1, line = 2.2, cex = .79)
  } else {
    tab <- read.csv(file.path(out, "netIncome.csv"))
    tab <- subset(tab, fold == 0 & method != "reference")
    tab <- tab[order(tab$wasserstein, decreasing = TRUE), ]
    par(mar = c(4, 11, 3, 1))
    bars <- barplot(tab$wasserstein, horiz = TRUE, col = cols[tab$method],
                    border = NA, axes = FALSE, xlim = c(0, 1.26 * max(tab$wasserstein)))
    axis(2, at = bars[, 1], labels = labs[tab$method], lwd = 0, cex.axis = .8)
    text(tab$wasserstein, bars[, 1], format(round(tab$wasserstein), big.mark = ","),
         pos = 4, col = cols[1], cex = .85)
    title("Distribution error", adj = 0, line = 1, cex.main = 1.08)
    mtext("Wasserstein distance (lower is better)", 1, line = 2.2, cex = .79)
  }
  par(mar = c(4, 4, 3, 1.5))
  probs <- seq(0.01, .99, .001)
  quantiles <- sapply(runs, function(run) {
    i <- order(run$y)
    run$y[i][findInterval(probs, cumsum(d$rb050[i]) / sum(d$rb050)) + 1L]
  })
  plot(NA, xlim = c(0, 100), ylim = range(0, quantiles / 1000), axes = FALSE,
       xlab = "", ylab = "")
  abline(h = axTicks(2), col = "#E6EBEF")
  axis(1, lwd = 0, cex.axis = .85)
  axis(2, lwd = 0, cex.axis = .85)
  for (nm in names(runs)) {
    lines(100 * probs, quantiles[, nm] / 1000, col = cols[nm], lwd = 2.6,
          lty = if (nm == "reference") 2 else 1)
  }
  title("Net income (thousands)", adj = 0, line = 1, cex.main = 1.08)
  mtext("Percentile", 1, line = 2.2, cex = .79)
  legend("topleft", legend = labs[names(runs)], col = cols[names(runs)],
         lty = ifelse(names(runs) == "reference", 2, 1), lwd = 2.5,
         bty = "n", cex = .78, text.col = cols[1])
  mtext("EU-SILC  |  Simulations on held-out households", side = 3, outer = TRUE,
        adj = .04, line = 1.1, font = 2, cex = 1.22, col = cols[1])
  note <- if (has_status) "¹ Includes training and compulsory service" else "Net income, percentiles 1–99"
  mtext(paste("9,522 people aged 16+  •  Three folds weighted by rb050  • ", note),
        side = 1, outer = TRUE, adj = .04, line = .55, cex = .72, col = "#495F72")
  dev.off()
}

# Compare subgroup zero rates with the survey. The other simulations
# have no separate zero model, so report their rates in zero-rates.csv.
if (requireNamespace("ragg", quietly = TRUE)) {
  rates <- read.csv(file.path(out, "zero-rates.csv"))
  rates <- subset(rates, group == "age_sex")
  cap <- 5 * ceiling(max(rates$reference, rates$tabicl_two_stage, rates$tabicl_pooled) / 5)
  ragg::agg_png(file.path(out, "zero-rates.png"), width = 1560, height = 750,
                res = 160, background = "white")
  par(mfrow = c(1, 2), oma = c(2.4, 0, 3.8, 1), family = "sans", las = 1,
      fg = cols[1], col.axis = cols[1], col.main = cols[1], tcl = 0,
      mar = c(3, 5, 2.5, 1))
  for (sex in levels(d$rb090)) {
    z <- rates[endsWith(rates$level, paste0(".", sex)), ]
    plot(NA, xlim = c(0, cap), ylim = c(.5, 7.5), axes = FALSE,
         xlab = "", ylab = "")
    abline(h = 1:7, col = "#E6EBEF")
    axis(1, at = seq(0, cap, 5), labels = paste0(seq(0, cap, 5), "%"),
         lwd = 0, cex.axis = .8)
    axis(2, at = 7:1, labels = c("16–24", "25–34", "35–44", "45–54", "55–64",
                                "65–74", "75+"), lwd = 0, cex.axis = .86)
    points(z$tabicl_two_stage, 7:1 + 0.12, col = cols["tabicl_two_stage"], pch = 17, cex = .95)
    points(z$reference, 7:1, col = cols[1], pch = 1, lwd = 2, cex = 1.4)
    points(z$tabicl_pooled, 7:1 - 0.12, col = cols["tabicl_pooled"], pch = 16, cex = .95)
    title(if (sex == "male") "Men" else "Women", adj = 0, cex.main = 1.05)
  }
  mtext("EU-SILC  |  Share with zero net income", side = 3, outer = TRUE,
        adj = .04, line = 1.1, font = 2, cex = 1.22, col = cols[1])
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
  plot.new()
  legend("bottom", legend = c("Survey", "TabICL2 two-stage", "TabICL2 pooled"), horiz = TRUE,
         col = cols[c("reference", "tabicl_two_stage", "tabicl_pooled")], pch = c(1, 17, 16),
         pt.cex = c(1.4, 1, 1), pt.lwd = 2, bty = "n", text.col = cols[1])
  dev.off()
}
