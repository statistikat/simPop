library(simPop)

if (!requireNamespace("riskutility", quietly = TRUE)) {
  expect_error(privacyReport(NULL, "key"), "install.packages")
} else {
  x <- data.frame(id = 1:40, size = 1L, region = factor(rep(c("a", "b"), 20)),
                  age = rep(1:4, 10), outcome = rep(c(0, 1), 20))
  y <- x[40:1, ]
  selected <- c("kanonymity", "ims", "repu", "suda", "information")
  r <- privacyReport(x, "age", "outcome", synthetic = y, compute = selected,
                     details = TRUE)
  expect_true(inherits(r, "privacyReport"))
  expect_equal(nrow(r$summary), 23L)
  expect_equal(r$results$kanonymity$k_level, 10)
  expect_equal(r$results$ims$ims, 1)
  expect_equal(r$results$repu$ims, 0)
  expect_equal(r$results$suda$n_msu, 0)
  expect_equal(r$results$mutualInformation$MI, 1)
  expect_equal(unname(r$results$ConditionalEntropy), 0)
  expect_equal(r$results$positive_information_disclosure, 1)
  expect_equal(r$results$JSDiv, 0)
  expect_equal(r$results$KLDiv, 0)
  expect_equal(r$results$CumulativeEntropy, riskutility::CumulativeEntropy(y$outcome))
  expect_false(any(r$summary$status %in% c("SKIPPED", "ERROR")))
  expect_true(any(grepl("Privacy report", capture.output(print(r)))))

  # The same report is available directly on a simPopObj. Neither its
  # household IDs nor other columns enter the default distance calculation.
  to_obj <- function(z) specifyInput(z, hhid = "id", hhsize = "size",
                                    strata = "region", population = TRUE)
  obj <- new("simPopObj", sample = to_obj(x), pop = to_obj(y))
  from_obj <- privacyReport(obj, "age", "outcome", compute = selected)
  expect_equal(from_obj$summary, r$summary)
  expect_identical(from_obj$parameters$distance_vars, c("age", "outcome"))
  expect_true(is.null(from_obj$results))

  need <- c("dcap", "recordLinkage", "privacy_score", "systemAnonymityLevel")
  skipped <- privacyReport(obj, "age", compute = need)
  expect_equal(nrow(skipped$summary), length(need))
  expect_true(all(skipped$summary$status == "SKIPPED"))
  linked <- privacyReport(obj, "age", "outcome", compute = need[-1],
                          linkage_id = "id", sensitivity = c(age = 2),
                          visibility = c(age = 0.3), anonymity_matrix = diag(2),
                          details = TRUE)
  expect_equal(linked$results$privacy_score, 0.6)
  expect_equal(linked$results$systemAnonymityLevel, 0)
  expect_equal(linked$results$recordLinkage$overall$mean_risk, 0.1)

  # Duplicated synthetic keys, mixed targets, an incorrect prediction and
  # an unmatched original give different denominators for each rate.
  a <- data.frame(k = c("a","a","b","b","c","d","e","f","g"),
                  t = c("x","y","y","y","x","x","y","x","y"))
  b <- data.frame(k = c("a","b","c","d","d","f","f","g","z","z"),
                  t = c("x","y","y","x","x","x","y","y","y","x"))
  before <- serialize(list(a,b), NULL)
  rates <- privacyReport(a, "k", "t", b,
                         compute = c("repu","disco","disdio","tcap","dcap"))
  expect_identical(before, serialize(list(a,b), NULL))
  expect_true(is.null(rates$results))
  values <- setNames(as.numeric(rates$summary$value), rates$summary$metric)
  expect_equal(unname(values[c("repU","Singleton copies","DiSCO","DiSDiO","DiSCO - DiSDiO")]),
               round(c(2/9,6/10,5/9,4/9,1/9), 6))
  expect_equal(unname(values[c("TCAP conditional","TCAP matched","TCAP certain","CAP","DCAP")]),
               round(c(5/7,5/8,4/8,5.5/8,5.5/8 - 0.5), 6))
  expect_equal(rates$summary$reference[rates$summary$metric == "TCAP matched"], "5/8")
  one <- privacyReport(a, "k", "t", b, compute = "disdio")
  expect_equal(one$summary$metric, "DiSDiO")
  keys <- privacyReport(a, "k", synthetic = b, compute = "repu", details = TRUE)
  expect_equal(keys$results$repu$n_repu, 2)
  none <- privacyReport(a, "k", "t", transform(b, k = "z"), compute = "tcap")
  expect_equal(none$summary$status[none$summary$metric == "TCAP conditional"], "N/A")
  num <- data.frame(k = 1:50, t = as.numeric(1:50))
  near <- privacyReport(num, "k", "t", transform(num, t = t + 0.01),
                        compute = c("disco", "disdio"))
  expect_equal(as.numeric(near$summary$value), c(0,0,0))

  # Three synthetic rows match original key-target pairs. Only a gives
  # an unambiguous prediction. b is mixed and c has no synthetic match.
  old <- data.frame(k = c("a","b","c"), t = c("yes","yes","no"))
  syn <- data.frame(k = c("a","a","b","b","d"), t = c("yes","yes","yes","no","no"))
  expect_equal(riskutility::disco(old, syn, "k", "t")$n_disco, 3)
  migration <- privacyReport(old, "k", "t", syn, compute = c("repu","disco","disdio","dcap"))
  refs <- setNames(migration$summary$reference, migration$summary$metric)
  expect_equal(unname(refs[c("repU","Singleton copies","DiSCO","DiSDiO")]),
               c("0/3","4/5","1/3","1/3"))
  caps <- setNames(as.numeric(migration$summary$value), migration$summary$metric)
  expect_equal(unname(caps[c("CAP","DCAP")]), c(0.75,0.15))

  # Exercise the complete report on unequal original and synthetic sizes.
  # The independent holdout has the same size as the training data.
  set.seed(17)
  make_data <- function(n) data.frame(
    age = sample(20:25, n, replace = TRUE), score = runif(n),
    group = factor(sample(letters[1:2], n, replace = TRUE)),
    outcome = factor(sample(c("low", "high"), n, replace = TRUE)))
  original <- make_data(120)
  synthetic <- make_data(150)
  holdout <- make_data(120)
  full <- privacyReport(original, c("age", "group"), "outcome",
                        synthetic = synthetic, holdout = holdout,
                        distance_vars = c("age", "score"))
  expect_equal(nrow(full$summary), 56L)
  expect_identical(full$parameters$n_holdout, 120L)
  expect_false(full$parameters$internal_split)
  expect_equal(sort(full$summary$metric[full$summary$status == "SKIPPED"]),
               sort(c("CumulativeEntropy", "recordLinkage", "privacy_score",
                      "systemAnonymityLevel")))
  expect_true(all(c("CAP", "DCR", "IMS", "k-Anonymity", "mia_classifier") %in%
                    full$summary$metric[full$summary$status != "ERROR"]))
  exploratory <- privacyReport(original, "age", "outcome", synthetic,
                                distance_vars = c("age", "score"), compute = "dcr")
  expect_true(exploratory$parameters$internal_split)
  expect_true(any(grepl("internal split", capture.output(print(exploratory)))))

  sampled <- function() privacyReport(obj, "age", "outcome", compute = "ims",
                                      max_synthetic = 15, seed = 12)
  expect_equal(sampled()$parameters$n_evaluated, 15)
  expect_equal(sampled()$summary, sampled()$summary)
  expect_equal(nrow(popData(obj)), 40L)
  expect_error(privacyReport(obj, "absent"), "lacks columns")
  expect_error(privacyReport(x, "age"), "Synthetic data")
  expect_error(privacyReport(obj, "age", "age"), "distinct")
  expect_error(privacyReport(obj, "age", compute = "unknown"), "compute")
  expect_error(privacyReport(obj, "age", max_synthetic = -1), "positive integer")
  expect_error(privacyReport(obj, "age", synthetic = y), "already contains")

  # Optional disclosure-view extensions are forwarded only when requested and
  # only when riskutility exports disclosure_views. Old behavior is preserved
  # without these arguments.
  expect_false("views" %in% names(r))
  expect_false(any(grepl("Disclosure views", capture.output(print(r)))))
  if (!"disclosure_views" %in% getNamespaceExports("riskutility")) {
    expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                               survey_weights = rep(1, nrow(x))), "disclosure_views")
    expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                               known = rep(TRUE, nrow(x))), "disclosure_views")
    expect_error(privacyReport(x, "age", "outcome", synthetic = y, by_key = TRUE),
                 "disclosure_views")
  } else {
    w <- rep(1, nrow(x))
    k <- rep(TRUE, nrow(x))
    expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                               survey_weights = replace(rep(1, nrow(x)), 1, Inf)),
                 "survey_weights")
    expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                               survey_weights = c(-1, rep(1, nrow(x) - 1))),
                 "survey_weights")
    expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                               known = c(TRUE, rep(NA, nrow(x) - 1))), "known")
    measures <- c("repu","disco","disdio","tcap","dcap")
    ext <- privacyReport(transform(x, w = w, public = k), "age", "outcome", y,
                         compute = measures, survey_weights = "w", known = "public", by_key = TRUE)
    plain <- privacyReport(x, "age", "outcome", y, compute = measures)
    expect_equal(ext$summary, plain$summary)
    expect_equal(nrow(ext$views), 41L)
    expect_true(all(ext$views$status[ext$views$adjusted] == "N/A"))
    expect_true(is.null(ext$results))
    expect_false(any(c("survey_weights","known","w","public") %in% names(ext$parameters)))
    expect_true(any(grepl("Disclosure views", capture.output(print(ext)))))
    from_obj <- privacyReport(obj, "age", "outcome", compute = measures,
                              survey_weights = w, known = k, by_key = TRUE)
    expect_equal(from_obj$views, ext$views)
    expect_error(privacyReport(x, "age", "outcome", y, survey_weights = "age"), "distinct")
    expect_error(privacyReport(x, "age", "outcome", y, known = "missing"), "original")
    expect_error(privacyReport(x, "age", "outcome", y, known = TRUE), "aligned")
    key_only <- privacyReport(obj, "age", compute = "repu", by_key = TRUE)
    expect_equal(key_only$views$unit, "key")
    no_target <- privacyReport(obj, "age", compute = "disco", by_key = TRUE)
    expect_equal(no_target$summary$status, "SKIPPED")
  }

  # Invalid extension arguments are rejected with clear errors.
  expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                             by_key = NA), "by_key")
  expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                             survey_weights = rep(0, nrow(x))), "survey_weights")
  expect_error(privacyReport(x, "age", "outcome", synthetic = y,
                             known = rep("yes", nrow(x))), "known")
}
