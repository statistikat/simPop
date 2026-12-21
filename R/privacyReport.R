#' Assess disclosure risk in a synthetic population
#'
#' Run the disclosure measures in the optional package \pkg{riskutility}
#' and summarize additional privacy and information measures in one table.
#'
#' @param x A \code{\linkS4class{simPopObj}} or the original data frame.
#' @param key_vars Column names of quasi-identifiers known to an attacker.
#' @param target_var Name of one sensitive column, distinct from the keys.
#'   With \code{NULL}, measures requiring a target are marked as skipped.
#' @param synthetic Synthetic data frame, required when \code{x} is a data frame.
#' @param holdout Independent original records excluded from synthesis. Without
#'   these, holdout measures use a random half of the original data as a
#'   diagnostic only. This split cannot establish non-membership. Use equally
#'   sized training and holdout sets to avoid skewing distance comparisons.
#' @param distance_vars Columns for distance and membership comparisons.
#'   Defaults to the keys and target. Only these and the keys and target
#'   enter the disclosure report. Specify other released columns explicitly.
#' @param compute Character vector of measure names or groups listed below.
#' @param seed Integer seed for random sampling and model fitting.
#' @param max_synthetic Optional positive integer limiting the synthetic rows
#'   by uniform sampling without replacement. This changes the estimand,
#'   particularly uniqueness and match rates. No sampling by default.
#' @param linkage_id Name of a unique, non-missing column linking each original
#'   record to its synthetic counterpart. Only used for record linkage.
#'   Leave unset for fully synthetic populations with no such correspondence.
#' @param sensitivity,visibility Named numeric vectors of item sensitivities
#'   and visibility scores for \code{privacy_score}.
#' @param anonymity_matrix Square binary matrix of possible assignments for
#'   \code{systemAnonymityLevel}. At most ten rows, since the package
#'   can allocate one element per permutation.
#' @param details Include individual measure outputs. These may contain
#'   confidential records. The default retains only aggregate summaries.
#' @param distance_method Distance used for nearest neighbours.
#' @param rapid_model Attacker model passed to the RAPID measure.
#' @param survey_weights Original survey weights as a numeric vector or column
#'   name. Values must be finite and nonnegative with positive total.
#' @param known Logical vector or original column name. TRUE flags a target
#'   already known by logical inference. Missing flags are invalid.
#' @param by_key Include distinct original key proportions for repU, DiSCO
#'   and DiSDiO. Each key contributes once if any eligible row qualifies.
#' @details
#' These options require a version of riskutility exporting
#' \code{disclosure_views}. Vectors follow original row order, including
#' \code{sampleData(x)} for simPopObj inputs. The optional \code{views}
#' table supplements the unweighted summary. Survey weights apply only to
#' original record contributions. Synthetic predictions and singleton counts
#' use observed rows. Known targets leave the adjusted attribution scoring
#' set after determining class homogeneity. Key proportions give each
#' distinct eligible original key equal weight. Unmatched keys remain in
#' the denominators of DiSCO and DiSDiO. Undefined rates have status N/A.
#'
#' \code{compute = "all"} requests all groups. Individual names can be mixed
#' with groups. The first four groups use \code{riskutility::disclosure_report}.
#' \describe{
#'   \item{attribution}{dcap, tcap, weap, disco, disdio, rapid.}
#'   \item{distance}{dcr, nndr, ims, drisk, hitting_rate, rf_privacy,
#'     epsilon_identifiability.}
#'   \item{privacy}{kanonymity, ldiversity, tcloseness, individual_risk,
#'     population_uniqueness, attacker_risk, delta_presence.}
#'   \item{membership}{singling_out, linkability, nnaa, domias.}
#'   \item{additional}{repu (replicated unique keys), suda (minimal sample uniques), mia_classifier (recall),
#'     recordLinkage (mean deterministic linkage risk), privacy_score and
#'     systemAnonymityLevel.}
#'   \item{information}{mutualInformation, max_info_leakage,
#'     positive_information_disclosure, information_surprisal (maximum in bits),
#'     ConditionalEntropy, RenyiEntropy, MaxEntropy, MinEntropy, NormalizedEntropy,
#'     CumulativeEntropy, KLDiv, KLDiv_bayes, JSDiv, JSDiv_bayes and CrossEntropy.}
#' }
#' The following rates are proportions. Their references show counts.
#' Using complete keys alone, repU counts keys unique in both files divided
#' by original size. UiO and UiS give uniqueness in each file. UiOiS counts
#' original singletons seen in the release divided by original size.
#' Singleton copies counts all their copies divided by synthetic size.
#' With complete keys and target, DiSCO counts original rows whose keys
#' determine the correct synthetic target. DiSDiO additionally requires
#' that the keys determine the original target. Both use all eligible
#' original rows. Their difference describes originally mixed classes.
#'
#' In riskutility 0.2.0 the DiSCO row of \code{disclosure_report()} counted
#' synthetic rows matching any original key and target. Here DiSCO is a
#' proportion of original rows. Recompute historical results from the data
#' to compare rates. Dividing the old count by sample size does not account
#' for duplicate copies or mixed synthetic targets. The default summary
#' gives each eligible record equal weight and applies no logical exclusions.
#'
#' TCAP conditional divides correct unambiguous predictions by all
#' unambiguous predictions. TCAP matched uses all matched original rows.
#' TCAP certain also requires a unique target in the original key class
#' and divides by matched originals. Undefined rates are marked N/A.
#' CAP averages the synthetic probability of the true target over matched
#' originals. Its reference is the synthetic modal share. DCAP subtracts
#' this share from CAP. CAP and TCAP group numeric targets by pooled quantiles.
#' DiSCO and DiSDiO always use exact matches. With older riskutility versions,
#' these rates use the standalone measures with encoded keys and the detailed
#' DiSCO result contains aggregate counts and percentages only.
#'
#' Information measures use empirical, unweighted target frequencies.
#' Joint measures condition the synthetic target on observed key combinations
#' using complete cases. Positive disclosure is the largest relative increase
#' over the synthetic marginal probability. Divergences compare the original
#' target distribution to the synthetic one on common support without smoothing.
#' Cumulative entropy uses numeric synthetic values. Other entropy measures
#' treat distinct values as categories. Consider grouping continuous variables
#' before use. Joint tables over ten million cells are skipped.
#'
#' dRisk uses the numeric distance columns and reports the larger of interval
#' and robust Mahalanobis risks. With one numeric column only the interval
#' method is available. Individual risk uses the sample method if the
#' combined model fails. The reference column identifies this fallback.
#' The standard summary is unweighted. Large populations can make pairwise distances
#' expensive. Use \code{compute} to select measures. Status flags from
#' \pkg{riskutility} are diagnostics, not a guarantee of anonymity.
#' @return A \code{privacyReport} list with a printable \code{summary} data
#'   frame, input sizes and settings in \code{parameters}, diagnostic
#'   \code{messages}, optional aggregate \code{views}, and optionally
#'   individual measure \code{results}. Additional measures
#'   without a pass threshold are labelled \code{INFO}. Missing inputs are
#'   marked \code{SKIPPED} and failed computations \code{ERROR}.
#' @examples
#' if (requireNamespace("riskutility", quietly = TRUE)) {
#'   original <- data.frame(age = rep(1:4, 5), outcome = rep(c("a", "b"), 10))
#'   synthetic <- original[rep(1:10, 3), ]
#'   privacyReport(original, "age", "outcome", synthetic = synthetic,
#'                 compute = c("kanonymity", "ims", "repu", "mutualInformation"))
#'   if ("disclosure_views" %in% getNamespaceExports("riskutility")) {
#'     original$w <- rep(c(1, 2), 10)
#'     report <- privacyReport(original, "age", "outcome", synthetic,
#'                             compute = c("disco", "disdio"), by_key = TRUE,
#'                             survey_weights = "w")
#'     report$views
#'   }
#' }
#' @export
privacyReport <- function(x, key_vars, target_var = NULL, synthetic = NULL,
                          holdout = NULL, distance_vars = NULL, compute = "all",
                          seed = 1L, max_synthetic = NULL, linkage_id = NULL,
                          sensitivity = NULL, visibility = NULL,
                          anonymity_matrix = NULL, details = FALSE,
                          distance_method = c("gower", "euclidean"), rapid_model = "rf",
                          survey_weights = NULL, known = NULL, by_key = FALSE) {
  distance_method <- match.arg(distance_method)
  if (!requireNamespace("riskutility", quietly = TRUE) ||
      utils::packageVersion("riskutility") < "0.2.0") {
    stop("Install the optional package with install.packages('riskutility') to use privacyReport().")
  }
  if (!is.logical(details) || length(details) != 1L || is.na(details))
    stop("details must be TRUE or FALSE.")
  if (!is.logical(by_key) || length(by_key) != 1L || is.na(by_key))
    stop("by_key must be TRUE or FALSE.")
  if (inherits(x, "simPopObj")) {
    if (!is.null(synthetic)) stop("A simPopObj already contains the synthetic population.")
    synthetic <- popData(x)
    x <- sampleData(x)
  }
  extensions <- !is.null(survey_weights) || !is.null(known) || isTRUE(by_key)
  views_supported <- "disclosure_views" %in% getNamespaceExports("riskutility")
  if (extensions && !views_supported) {
    stop("Installed riskutility does not support disclosure views. ",
         "Install a riskutility version exporting disclosure_views to use ",
         "survey_weights, known or by_key.")
  }
  if (is.null(distance_vars)) distance_vars <- c(key_vars, target_var)
  check_names <- function(v, arg, single = FALSE) {
    if (!is.character(v) || !length(v) || anyNA(v) || any(!nzchar(v)) ||
        anyDuplicated(v) || (single && length(v) != 1L)) {
      stop("Invalid column specification for ", arg, ".")
    }
  }
  check_names(key_vars, "key_vars")
  if (!is.null(target_var)) check_names(target_var, "target_var", TRUE)
  if (any(target_var %in% key_vars)) stop("target_var must be distinct from key_vars.")
  check_names(distance_vars, "distance_vars")
  vars <- unique(c(key_vars, target_var, distance_vars))
  if (!is.null(linkage_id)) {
    check_names(linkage_id, "linkage_id", TRUE)
    if (linkage_id %in% vars) stop("Exclude linkage_id from the analysis variables.")
  }
  check_frame <- function(z, name) {
    if (!is.data.frame(z) || !nrow(z) || anyDuplicated(names(z))) {
      stop(name, " must be a non-empty data frame with unique column names.")
    }
    missing <- setdiff(vars, names(z))
    if (length(missing)) stop(name, " lacks columns: ", paste(missing, collapse = ", "))
  }
  check_frame(x, "Original data")
  check_frame(synthetic, "Synthetic data")
  if (!is.null(holdout)) check_frame(holdout, "Holdout")
  if (extensions) {
    resolve <- function(z, arg) {
      if (is.null(z)) return(NULL)
      if (is.character(z)) {
        check_names(z, arg, TRUE)
        if (!z %in% names(x) || z %in% c(vars, linkage_id))
          stop(arg, " must name an original column distinct from the analysis and linkage variables.")
        z <- x[[z]]
      }
      if (!is.null(dim(z)) || length(z) != nrow(x))
        stop(arg, " must be a vector aligned with the original rows.")
      z
    }
    survey_weights <- resolve(survey_weights, "survey_weights")
    known <- resolve(known, "known")
    if (!is.null(survey_weights) &&
        (!is.numeric(survey_weights) || any(!is.finite(survey_weights)) ||
         any(survey_weights < 0) || !is.finite(sum(survey_weights)) || sum(survey_weights) <= 0))
      stop("survey_weights must be finite and nonnegative with positive finite sum.")
    if (!is.null(known) && (!is.logical(known) || anyNA(known)))
      stop("known must be a logical vector without missing values.")
  }

  groups <- list(
    attribution = c("dcap", "tcap", "weap", "disco", "disdio", "rapid"),
    distance = c("dcr", "nndr", "ims", "drisk", "hitting_rate", "rf_privacy",
                 "epsilon_identifiability"),
    privacy = c("kanonymity", "ldiversity", "tcloseness", "individual_risk",
                "population_uniqueness", "attacker_risk", "delta_presence"),
    membership = c("singling_out", "linkability", "nnaa", "domias"),
    additional = c("repu", "suda", "mia_classifier", "recordLinkage",
                   "privacy_score", "systemAnonymityLevel"),
    information = c("mutualInformation", "max_info_leakage",
                    "positive_information_disclosure", "information_surprisal",
                    "ConditionalEntropy", "RenyiEntropy", "MaxEntropy", "MinEntropy",
                    "NormalizedEntropy", "CumulativeEntropy", "KLDiv", "KLDiv_bayes",
                    "JSDiv", "JSDiv_bayes", "CrossEntropy")
  )
  all_measures <- unlist(groups, use.names = FALSE)
  choices <- c("all", names(groups), all_measures)
  if (!is.character(compute) || !length(compute) || !all(compute %in% choices)) {
    stop("Unknown or empty compute selection. See ?privacyReport for measure names.")
  }
  requested <- if ("all" %in% compute) all_measures else
    unique(c(intersect(compute, all_measures), unlist(groups[intersect(names(groups), compute)])))
  n_synthetic <- nrow(synthetic)
  if (!is.null(max_synthetic)) {
    if (!is.numeric(max_synthetic) || length(max_synthetic) != 1L ||
        !is.finite(max_synthetic) || max_synthetic < 1 || max_synthetic != floor(max_synthetic)) {
      stop("max_synthetic must be a positive integer.")
    }
    if (max_synthetic < n_synthetic) {
      set.seed(seed)
      synthetic <- synthetic[sample.int(n_synthetic, max_synthetic), , drop = FALSE]
    }
  }
  select <- function(z) as.data.frame(z)[vars]
  original <- select(x)
  released <- select(synthetic)
  if (!is.null(holdout)) holdout <- select(holdout)
  holdout_metrics <- c("dcr", "nndr", "rf_privacy", groups$membership, "mia_classifier")
  split <- is.null(holdout) && any(requested %in% holdout_metrics)
  messages <- character()
  results <- rows <- list()
  add <- function(name, value = NA_real_, status = "INFO", note = NA_character_, ratio = NA_real_) {
    rows[[name]] <<- data.frame(metric = name, value = as.character(signif(value, 6)),
                                reference = note, ratio = ratio, status = status,
                                stringsAsFactors = FALSE)
  }
  skip <- function(names, reason) {
    for (name in intersect(names, requested)) add(name, status = "SKIPPED", note = reason)
  }
  if (is.null(target_var)) {
    skip(c(groups$attribution, "ldiversity", "tcloseness", groups$information),
         "Requires target_var")
  }
  if (split && nrow(original) < 4L) skip(holdout_metrics, "Too few rows for a split")
  native <- setdiff(requested, c(setdiff(groups$additional, "repu"),
                                 groups$information, "drisk", names(rows)))
  legacy <- character()
  if (!"disdio" %in% getNamespaceExports("riskutility")) {
    legacy <- intersect(native, c("repu", "dcap", "tcap", "disco", "disdio"))
    native <- setdiff(native, legacy)
  }
  fallback <- FALSE
  views <- NULL
  if (length(native)) {
    args <- list(original, released, key_vars = key_vars,
      target_var = target_var, holdout = holdout, distance_vars = distance_vars,
      compute = native, seed = seed, verbose = TRUE,
      distance_method = distance_method, rapid_model = rapid_model)
    if (extensions) {
      if (!is.null(survey_weights)) args$survey_weights <- survey_weights
      if (!is.null(known)) args$known <- known
      if (isTRUE(by_key)) args$by_key <- by_key
    }
    report <- withCallingHandlers(
      do.call(riskutility::disclosure_report, args),
      message = function(m) {
        msg <- trimws(conditionMessage(m))
        if (!startsWith(msg, "Computing ")) messages <<- c(messages, msg)
        invokeRestart("muffleMessage")
      })
    failed <- report$summary$metric == "Individual Risk" & report$summary$status == "ERROR"
    fallback <- any(failed)
    rows$disclosure <- report$summary[!failed, , drop = FALSE]
    if (details) results <- report$results
    if (extensions && !is.null(report$views)) views <- report$views
  }

  if (extensions && !length(native))
    messages <- c(messages, "No applicable disclosure views for the selected measures and target.")
  if (length(legacy)) {
    extra <- privacyLegacyRates(original, released, key_vars, target_var, legacy, add)
    if (details) results <- c(results, extra)
  }

  # Evaluate independently so an inapplicable measure cannot hide other results.
  measure <- function(name, expression, extract = identity, note = NA_character_) {
    if (!name %in% requested || name %in% names(rows)) return(invisible(NULL))
    tryCatch({
      result <- force(expression)
      value <- extract(result)
      pass <- if (is.list(result)) result$privacy_pass
      status <- if (!is.finite(value)) "N/A" else if (is.null(pass) || is.na(pass)) "INFO" else
        if (pass) "PASS" else "WARNING"
      add(name, value, status, note)
      if (details) results[[name]] <<- result
    }, error = function(e) add(name, status = "ERROR", note = conditionMessage(e)))
  }
  if (fallback) {
    measure("individual_risk", riskutility::individual_risk(released, key_vars, method = "sample"),
            function(z) z$mean_risk, "Sample risk (model failed)")
  }
  if ("drisk" %in% requested) {
    numeric_vars <- distance_vars[vapply(original[distance_vars], is.numeric, logical(1)) &
                                    vapply(released[distance_vars], is.numeric, logical(1))]
    if (!length(numeric_vars)) skip("drisk", "Requires numeric columns")
    method <- if (length(numeric_vars) > 1L) "both" else "interval"
    measure("drisk", riskutility::drisk(original, released, vars = numeric_vars, method = method),
            function(z) max(c(z$drisk_interval, z$drisk_rmd), na.rm = TRUE),
            if (method == "both") "Max of interval and RMD" else "Interval only")
  }
  measure("suda", riskutility::suda(released, key_vars), function(z) z$n_msu,
          "Minimal sample uniques")
  if ("mia_classifier" %in% requested && !"mia_classifier" %in% names(rows)) {
    training <- original
    control <- holdout
    if (split) {
      set.seed(seed)
      i <- sample.int(nrow(original), floor(nrow(original) / 2))
      training <- original[-i, , drop = FALSE]
      control <- original[i, , drop = FALSE]
    }
    measure("mia_classifier", riskutility::mia_classifier(training, released, control,
            cols = distance_vars, seed = seed), function(z) z$recall, "Recall")
  }
  if (is.null(linkage_id)) {
    skip("recordLinkage", "Requires linkage_id")
  } else {
    measure("recordLinkage", {
      for (z in list(x, synthetic)) {
        if (!linkage_id %in% names(z) || anyNA(z[[linkage_id]]) || anyDuplicated(z[[linkage_id]]))
          stop("Linkage requires complete, unique IDs in both datasets.")
      }
      riskutility::recordLinkage(as.data.frame(x), as.data.frame(synthetic),
                                 key = key_vars, truth = "id", id = linkage_id)
    }, function(z) z$overall$mean_risk, "Mean linkage risk")
  }
  if (is.null(sensitivity) || is.null(visibility)) {
    skip("privacy_score", "Requires sensitivity and visibility")
  } else {
    measure("privacy_score", {
      if (!is.numeric(sensitivity) || !is.numeric(visibility) || is.null(names(sensitivity)) ||
          !length(sensitivity) || anyDuplicated(names(sensitivity)) || anyDuplicated(names(visibility)))
        stop("Supply named numeric vectors with unique item names.")
      riskutility::privacy_score(sensitivity, visibility)
    })
  }
  if (is.null(anonymity_matrix)) skip("systemAnonymityLevel", "Requires anonymity_matrix")
  if (is.matrix(anonymity_matrix) && nrow(anonymity_matrix) > 10L)
    skip("systemAnonymityLevel", "Too many possible permutations")
  measure("systemAnonymityLevel", riskutility::systemAnonymityLevel(anonymity_matrix))
  info <- setdiff(intersect(requested, groups$information), names(rows))
  if (length(info)) {
    privacyInformation(original, released, key_vars, target_var, info, measure, skip)
  }
  tab <- do.call(rbind, unname(rows))
  rownames(tab) <- NULL
  undefined <- is.na(tab$value) | tab$value %in% c("NaN", "Inf", "-Inf")
  tab$status[undefined & !tab$status %in% c("ERROR", "SKIPPED")] <- "N/A"
  parameters <- list(n_original = nrow(original), n_synthetic = n_synthetic,
                     n_evaluated = nrow(released), key_vars = key_vars, target_var = target_var,
                     distance_vars = distance_vars, seed = seed, internal_split = split,
                     n_holdout = if (!is.null(holdout)) nrow(holdout),
                     version = as.character(utils::packageVersion("riskutility")))
  out <- list(summary = tab, parameters = parameters, messages = messages,
              results = if (details) results)
  if (extensions && !is.null(views)) out$views <- views
  structure(out, class = "privacyReport")
}

# Older releases expose the counts through repu() and tcap() but do not
# include these rows in disclosure_report(). Retire when disdio is on CRAN
# and the minimum suggested version can be raised.
privacyLegacyRates <- function(original, released, keys, target, requested, add) {
  out <- list()
  rate <- function(name, n, total) {
    add(name, if (total) round(n / total, 6) else NA_real_,
        if (total) "INFO" else "N/A", paste0(n, "/", total))
  }
  # Encode composite keys once to avoid delimiter collisions in older versions.
  encode <- function(vars) {
    x <- original[stats::complete.cases(original[vars]), vars, drop = FALSE]
    y <- released[stats::complete.cases(released[vars]), vars, drop = FALSE]
    if (!nrow(x) || !nrow(y)) stop("No complete cases in one or both files")
    ids <- data.table::frankv(rbind(x[keys], y[keys]), ties.method = "dense")
    i <- seq_len(nrow(x))
    list(x = data.frame(k = ids[i]), y = data.frame(k = ids[-i]), i = i,
         target = if (length(vars) > length(keys)) c(x[[target]], y[[target]]))
  }
  if ("repu" %in% requested) tryCatch({
    a <- encode(keys)
    r <- riskutility::repu(a$x, a$y, vars = "k")
    sx <- which(tabulate(a$x$k) == 1L)
    sy <- which(tabulate(a$y$k) == 1L)
    r$n_unique_synthetic <- length(sy)
    r$n_repu <- length(intersect(sx, sy))
    r$repu <- r$n_repu / r$n_train
    r$repu_pct <- 100 * r$repu
    out$repu <- r
    rate("UiO", length(sx), r$n_train)
    rate("UiS", length(sy), r$n_synthetic)
    rate("UiOiS", r$n_unique_matched, r$n_train)
    rate("repU", r$n_repu, r$n_train)
    rate("Singleton copies", r$n_identical, r$n_synthetic)
  }, error = function(e) add("repU", status = "ERROR", note = conditionMessage(e)))
  attrs <- setdiff(requested, "repu")
  if (!length(attrs)) return(out)
  tryCatch({
    a <- encode(c(keys, target))
    values <- a$target
    if (is.numeric(values) && length(unique(values)) == 1L) values <- factor(values)
    a$x$t <- values[a$i]
    a$y$t <- values[-a$i]
    if ("dcap" %in% attrs) {
      d <- riskutility::dcap(a$x, a$y, "k", "t")
      out$dcap <- d
      ratio <- d$cap / d$baseline
      status <- if (!is.finite(ratio)) "N/A" else if (ratio <= 1.5) "PASS" else "WARNING"
      add("CAP", round(d$cap, 6), status, as.character(round(d$baseline, 6)), round(ratio, 2))
      add("DCAP", round(d$dcap, 6), note = "CAP - baseline")
    }
    if ("tcap" %in% attrs) {
      t <- riskutility::tcap(a$x, a$y, "k", "t")
      out$tcap <- t
      rate("TCAP conditional", t$n_disclosive_correct, t$n_disclosive)
      rate("TCAP matched", t$n_disclosive_correct, t$n_matched)
      rate("TCAP certain", t$n_certain, t$n_matched)
      rate("Matched keys", t$n_matched, t$n_total)
      rate("Unmatched keys", t$n_unmatched, t$n_total)
      rate("Unambiguous predictions", t$n_disclosive, t$n_total)
    }
    exact <- intersect(attrs, c("disco", "disdio"))
    if (length(exact)) {
      # TCAP's two counts give the exact numerators only without binning.
      if (is.numeric(values)) {
        codes <- factor(match(values, unique(values)))
        a$x$t <- codes[a$i]
        a$y$t <- codes[-a$i]
      }
      z <- if (!is.numeric(values) && !is.null(out$tcap)) out$tcap else
        riskutility::tcap(a$x, a$y, "k", "t")
      counts <- list(n_original = z$n_total, n_disdio = z$n_certain,
                     pct_disdio = 100 * z$n_certain / z$n_total)
      if ("disco" %in% exact) {
        out$disco <- c(counts, list(n_disco_original = z$n_disclosive_correct,
                                   pct_disco_original = 100 * z$n_disclosive_correct / z$n_total))
        rate("DiSCO", z$n_disclosive_correct, z$n_total)
      }
      if ("disdio" %in% exact) {
        out$disdio <- counts
        rate("DiSDiO", z$n_certain, z$n_total)
      }
      if (length(exact) == 2L)
        rate("DiSCO - DiSDiO", z$n_disclosive_correct - z$n_certain, z$n_total)
    }
  }, error = function(e) {
    for (name in setdiff(attrs, names(out)))
      add(name, status = "ERROR", note = conditionMessage(e))
  })
  out
}

privacyInformation <- function(original, released, keys, target, info, measure, skip) {
  x <- original[[target]]
  y <- released[[target]]
  if (all(is.na(y))) return(skip(info, "No observed synthetic target values"))
  y <- y[!is.na(y)]
  p <- as.numeric(table(as.character(y))) / length(y)
  measure("information_surprisal", riskutility::information_surprisal(p), max, "Maximum bits")
  measure("RenyiEntropy", riskutility::RenyiEntropy(p))
  measure("MaxEntropy", riskutility::MaxEntropy(p))
  measure("MinEntropy", riskutility::MinEntropy(p))
  measure("NormalizedEntropy", riskutility::NormalizedEntropy(p))
  if (!is.numeric(y)) skip("CumulativeEntropy", "Requires numeric target")
  measure("CumulativeEntropy", riskutility::CumulativeEntropy(y))

  if (all(is.na(x))) {
    skip(c("KLDiv", "KLDiv_bayes", "JSDiv", "JSDiv_bayes", "CrossEntropy"),
         "No observed original target values")
  } else {
    support <- union(as.character(x[!is.na(x)]), as.character(y))
    frequencies <- function(v) {
      counts <- tabulate(match(as.character(v), support), nbins = length(support))
      counts / sum(counts)
    }
    a <- frequencies(x)
    b <- frequencies(y)
    measure("KLDiv", riskutility::KLDiv(a, b))
    measure("KLDiv_bayes", riskutility::KLDiv_bayes(a, b))
    measure("JSDiv", riskutility::JSDiv(a, b))
    measure("JSDiv_bayes", riskutility::JSDiv_bayes(a, b))
    measure("CrossEntropy", riskutility::CrossEntropy(a, b))
  }

  joint <- intersect(info, c("mutualInformation", "max_info_leakage",
                             "ConditionalEntropy", "positive_information_disclosure"))
  if (!length(joint)) return(invisible(NULL))
  d <- released[stats::complete.cases(released[c(keys, target)]), , drop = FALSE]
  if (!nrow(d)) return(skip(joint, "No complete key and target rows"))
  # Group only observed combinations, including when keys have many unused levels.
  d <- d[do.call(order, unname(as.list(d[keys]))), , drop = FALSE]
  group <- data.table::rleidv(d, cols = keys)
  outcome <- factor(d[[target]])
  if (as.double(max(group)) * nlevels(outcome) > 1e7)
    return(skip(joint, "Joint table too large. Group continuous values first."))
  prob <- unclass(table(group, outcome)) / nrow(d)
  prior <- colSums(prob)
  measure("ConditionalEntropy", riskutility::ConditionalEntropy(prob))
  measure("mutualInformation", riskutility::mutualInformation(rowSums(prob), prior, prob),
          function(z) z$MI, "Bits")
  measure("max_info_leakage", riskutility::max_info_leakage(t(prob)), note = "Bits")
  measure("positive_information_disclosure",
          max(apply(prob, 1, function(row)
            riskutility::positive_information_disclosure(prior, row / sum(row)))),
          note = "Maximum relative gain")
}

#' @export
print.privacyReport <- function(x, ...) {
  p <- x$parameters
  cat("Privacy report (riskutility ", p$version, ")\n", sep = "")
  cat(p$n_original, "original records and", p$n_evaluated, "of", p$n_synthetic,
      "synthetic records evaluated.\n")
  if (p$internal_split)
    cat("Holdout measures use an internal split. Interpret as exploratory only.\n")
  if (!is.null(p$n_holdout)) cat(p$n_holdout, "holdout records supplied.\n")
  tab <- x$summary[c("metric", "value", "status", "reference")]
  # Keep each measure and its reference on the same line in narrow consoles.
  columns <- Map(function(label, values) {
    format(c(label, ifelse(is.na(values), "-", as.character(values))), justify = "left")
  }, names(tab), tab)
  writeLines(do.call(paste, c(unname(columns), list(sep = "  "))))
  if (!is.null(x$views)) {
    cat("Disclosure views:\n")
    print(x$views, row.names = FALSE)
  }
  if (length(x$messages)) cat(paste(unique(x$messages), collapse = "\n"), "\n")
  invisible(x)
}
