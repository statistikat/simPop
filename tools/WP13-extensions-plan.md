# WP13 follow-up implementation and OpenCode handoff

## Deliverable

Extend the five exact-match disclosure measures with three optional views.
Report the fraction of original key patterns exposed, the survey-weighted
exposure of original people, and the exposure still present after removing
inferences the attacker already knows. Preserve the current report alongside
those views. These are proposed extensions to the [first implementation](WP13-implementation-plan.md).
They are not claims of equivalence to a published standard.

Start from [riskutility PR 5](https://github.com/matthias-da/riskutility/pull/5)
at 3bdd0f8 and [simPop PR 40](https://github.com/statistikat/simPop/pull/40)
at 9084be2. Keep changes separate by repository. Integrate and test
riskutility first. Use the same synthetic release throughout a comparison.

## Decisions for the first implementation

1. **Original people.** A survey weight estimates how many people an
   original record represents. Weight the evaluation of original rows.
   A release is observed as published. Estimate frequencies and count
   singletons from actual rows. Never replicate rows by weight. An exposed
   sample singleton does not establish population uniqueness.
2. **Original key patterns.** Give each distinct eligible original key
   tuple one vote. Report both the share with at least one correct
   unambiguous inference and the share whose original class also has a
   single target. A mixed original class can qualify for the first.
   Do not call either statistic individual risk. Do not mix survey weights
   into a one-vote-per-key denominator.
3. **Known facts.** An analyst supplies an explicit original-row mask for
   inferences already known from external logical rules. Exclude these
   rows only from adjusted attribution scoring. Preserve every observed
   target when determining class homogeneity and synthetic predictions.
   Never assume that observed homogeneity proves a public rule.
4. **Scope.** Keep fuzzy matching, survey variance estimation, population
   uniqueness models, synthetic weights and automatic discovery of rules
   outside this change. Preserve numeric target binning in CAP measures,
   and exact comparisons in DiSCO and DiSDiO. Preserve existing status
   thresholds on the existing rows only.

## Public interface

Add trailing arguments to simPop::privacyReport() and named arguments
after the existing options in riskutility::disclosure_report.default().
Forward them through the synth_pair method and the simPopObj path.

| Argument | Contract |
|---|---|
| survey_weights = NULL | Numeric vector aligned to original rows or one original column name. Require finite, nonnegative values, correct length, and at least one positive value globally. Never infer a column automatically. |
| known = NULL | Logical vector of original length or one original logical column name. TRUE means externally known. Reject NA, numeric coercion and recycling. Analysts can compute a vector from several rules before the call. |
| by_key = FALSE | One nonmissing logical. TRUE adds the distinct-key results. |

Resolve names before column selection, complete cases, sampling or internal
holdout splitting. Never require either column in the release or holdout.
Reject an auxiliary column name also explicitly used as a key, target,
distance variable or linkage identifier. Exclude named auxiliary columns
from automatically selected analysis variables. A vector follows the input
row order, never row names. For simPopObj use sampleData(x) order. Validate
before a per-metric error handler can swallow an invalid option.

Add a capability marker by exporting riskutility::disclosure_views() for
direct paired data frames. It takes X, Y, key_vars, target_var = NULL,
compute = "all", survey_weights = NULL, known = NULL and by_key = FALSE.
The helper returns a data frame directly, including ordinary record rows
for comparison. In the two report wrappers, remove only rows where
unit is record and adjusted is FALSE before assigning the table to views.
Use the exact existing metric names, including Matched keys, Unmatched
keys, Unambiguous predictions and DiSCO - DiSDiO. Have disclosure_report() call it once per request. Keep
standalone legacy functions and their result fields intact. Document the
new helper, its defaults and supported selections.

Example call after implementation

```r
r <- simPop::privacyReport(
  x, "k", "t", synthetic = y,
  compute = c("repu", "disco", "disdio", "tcap", "dcap"),
  survey_weights = "w", known = "public", by_key = TRUE
)
r$views
```

With no options, retain names, values, print output and class of each
existing result. With options, add a separate views data frame and print
it under a descriptive heading. Keep it out of status totals, plots of
pass counts and overall risk. Preserve the existing summary and details.
Use the same selection expansion as the host report. A target is optional
for repU. The known mask applies only to attribution. If an option has no
applicable selected metric, give a specific message. Never change which
unrelated metrics run. For an explicit attribution request without a
target, preserve the current skip behavior.

## Calculation contract

### Build the scoring inputs once

- Use the original input before a distance holdout split and the release
  actually evaluated after max_synthetic. Do not sample a second time.
  Apply the existing missing-data policy. For complete-case analysis,
  identity eligibility uses keys alone, attribution uses keys and target.
  Calculate row indices separately in each file and carry original
  indices through to the aligned weights and mask.
- Use joint tuple identifiers for K and (K,T), with common factor labels.
  Count frequencies before masking. Never concatenate unescaped strings
  or join every original row to every matching released row.
- Derive M for an original key present in the release, H for M with a
  single released target, C for H with the correct target, and B for C
  with a single original target. Treat absent keys as false throughout.
  Let P be the released conditional frequency of the original target,
  defined on M. Build CAP indicators from equivalent categories using the
  existing pooled quantile breaks once, before applying exclusions.
  A constant numeric target is a single category.
- Share upstream code for exact key and target matches and the CAP
  categories. Keep pre-existing behavior covered by regression tests.
  Do not materialize record-level matches in the public views table.

### Evaluate the requested combinations

For original rows, S is the eligible scoring set and w is either 1 or the
aligned survey weight. Use sum(w * indicator) on S for each total below.
Zero-weight rows contribute no mass but still define observed classes.
Missing weights anywhere are input errors. If known is provided, also
evaluate S excluding known rows. If weights are supplied, include weighted
results both before and after exclusions. The existing summary supplies
the unadjusted unit-weight result. Never repeat identity rows for exclusions.

| Selection | Numerator | Denominator |
|---|---|---|
| repu | Original rows whose key occurs exactly once in each file | All eligible original key rows |
| disco | C | S |
| disdio | B | S |
| Both attribution measures | C minus B | S |
| tcap conditional | CAP-category C | CAP-category H |
| tcap matched | CAP-category C | M |
| tcap certain | CAP-category B | M |
| tcap coverage | M, unmatched, H as separate rows | S |
| dcap raw CAP | Sum of w times P over matched rows | M |
| dcap differential | Raw numerator minus matched mass times the released modal share | M |

Compute the modal baseline from the complete released CAP target, with no
survey weights or exclusions. For unmatched originals, exclude P before
summing. A missing P times zero is still missing in R. DCAP may be negative.
Do not weight synthetic copy counts or synthetic uniqueness. Leave these
diagnostics in the ordinary summary.

For by_key, use the number of distinct original keys represented in S,
including unmatched keys, as the denominator. Collapse C and B by any()
within each key on S. Their difference counts keys with a correct
prediction in an originally mixed class. A key with all rows excluded
leaves the adjusted denominator. A partially excluded class retains its
full original homogeneity flag. For repU count original singleton keys
also singleton in the release over distinct eligible original keys.
Restrict the key view to repU, DiSCO, DiSDiO and their applicable gap.
Avoid inventing a key-averaged CAP or TCAP. Produce each view exactly once.

### Output and failure modes

Use stable columns metric, unit (record, survey or key), adjusted,
numerator, denominator, estimate, baseline, n_eligible, n_excluded and
status. Use unrounded numeric totals, even for fractional weights. Counts
of eligible and excluded rows are unweighted before and after applying
the mask respectively, with n_eligible defined before masking. Label
key denominators explicitly. The baseline applies only to CAP and DCAP.
For a zero denominator, retain the zero total, use NA_real_ for the
estimate and status N/A. Otherwise use INFO. Round only for printing.
For an empty release after filtering, mark required release predictions
unavailable with a diagnostic. Never treat missing evidence as a pass.

Keep weights, masks, record identifiers, rare key labels and per-key
tables out of aggregate output, messages and saved parameters. Never alter
the supplied frames, including data.table inputs. Preserve report ordering
and seed behavior. Check for nonfinite accumulated weights.

## Implementation sequence and ownership

1. **riskutility tests first.** Add tests/testthat/test-disclosure-views.R
   with the fixture below. Assert results by metric, unit and adjusted flag.
   Verify the tests fail for the missing feature before implementing it.
2. **riskutility engine.** Inspect R/disclosure_keys.R, R/disco.R, R/ims.R,
   R/dcap.R and R/tcap.R. Add R/disclosure_views.R. Separate validation,
   aligned indicator construction and aggregation. Share category logic.
   Keep the default execution path free of additional computations.
3. **riskutility integration.** Wire R/disclosure_report.R and print and
   summary methods, roxygen, NAMESPACE, Rd and NEWS. Test paired frames,
   synth_pair, individual measures, groups, all and missing targets.
4. **simPop adapter.** In R/privacyReport.R, resolve auxiliary inputs from
   the original before select(). Detect disclosure_views via namespace
   exports. Forward only when options are requested. On an older installed
   riskutility, keep existing defaults and fallback intact. For a requested
   extension without support, give an actionable error naming the required
   capability. Do not silently downgrade or duplicate the new engine.
   Keep riskutility in Suggests. Extend inst/tinytest/test_privacyReport.R,
   man/privacyReport.Rd and NEWS.
5. **Review and delivery.** Run the checks below. Provide separate diffs by
   repository with version information, exact test results and limitations.
   Keep the handoff work local pending review. Do not publish, merge, or
   change user configuration from OpenCode.

## Hand-calculated acceptance fixture

```r
x <- data.frame(
  k = c("a","a","b","b","c","d","e","f"),
  t = c("yes","no","yes","yes","no","no","yes","no"),
  w = c(3,1,2,4,5,2,3,4)
)
x$public <- x$k == "b"
y <- data.frame(
  k = c("a","a","b","c","d","d","f","g","g"),
  t = c("yes","yes","yes","yes","no","yes","no","yes","no")
)
```

Key a is mixed in X. Key b is correct and externally known. Key c is
wrong, d is ambiguous in Y, e is unmatched and f is correct. Only c and f
are singletons in both. The released modal share is 6/9.

| Metric | Ordinary | Survey | Exclude b | Survey excluding b |
|---|---|---|---|---|
| repU | 2/8 | 9/24 | unchanged | unchanged |
| DiSCO | 4/8 | 13/24 | 2/6 | 7/18 |
| DiSDiO | 3/8 | 10/24 | 1/6 | 4/18 |
| TCAP conditional | 4/6 | 13/19 | 2/4 | 7/13 |
| TCAP matched | 4/7 | 13/21 | 2/5 | 7/15 |
| TCAP certain | 3/7 | 10/21 | 1/5 | 4/15 |
| CAP | 4.5/7 | 14/21 | 2.5/5 | 8/15 |
| DCAP | -1/42 | 0 | -1/6 | -2/15 |

For the key view, repU is 2/6, DiSCO is 3/6 and DiSDiO is 2/6.
After excluding b, DiSCO is 2/5 and DiSDiO is 1/5. In a separate
partial exclusion, remove only the second row of a. DiSCO becomes 4/7,
DiSDiO remains 3/7, and a still contributes only to DiSCO. In this partial exclusion the
key rates remain 3/6 and 2/6 respectively. With all three options and
all five measures, expect 11 attribution rows per record or survey
scenario (including the gap and coverage), plus two repU rows across
these four scenarios, and seven key rows. That gives 53 helper rows
and 41 additional report rows.

## Verification gates

- Run tests with no new options and compare against saved pre-change
  summaries. Include legacy results, print methods and default object names.
- Check every combination of the three options. Unit weights reproduce
  ordinary estimates. Scaling weights by 0.25 scales totals only.
  Row permutations with aligned inputs preserve results. Duplicating
  original rows can change repU even when attribution rates stay constant.
- Cover all known, all unmatched, no homogeneous predictions, no remaining
  mass, missing keys or targets, zero weight in a mixed class, unused
  factor levels, separator collisions, numeric targets, and invalid inputs.
  Verify 0 <= DiSDiO <= DiSCO <= 1 on defined views. Never apply this
  bound to differential CAP. For a test checking numerator as well as
  estimate, the DCAP numerators in the fixture are -1/6, 0, -5/6 and -2
  with denominators 7, 21, 5 and 15 respectively.
- Run the riskutility focused tests with NOT_CRAN=true and synthpop 1.9-3,
  then its full suite. Check simPop against the extended package, both
  earlier riskutility paths and no optional dependency. Run Rd checks and
  review generated diffs. Record warnings and skips separately.
- Repeat the 593-person example documented in the first plan. Recover the
  baseline counts 7, 157 and 101 before weighting. Check the original
  survey weight column and row alignment explicitly. Do not assume a
  population-mode object retained survey weights. Use the original frame
  with a verified join if necessary. Compare weighted results against an
  independent grouped calculation. Use only a clearly labelled artificial
  exclusion in tests. No real-world logical rule has been supplied.
- Inspect memory on a large repeated key group. Keep storage proportional
  to rows and observed groups. No Cartesian expansion, row replication,
  confidential inputs in test logs or external upload of microdata.

## Phase 1 reference assertions

Use the fixture x and y above inside a testthat test. These assertions
supersede the exploratory OpenCode drafts. The survey DCAP numerator is
14 minus 21 times 6/9, which is zero. Its denominator is 21.

```r
v <- disclosure_views(x, y, "k", "t", survey_weights = "w",
                      known = "public", by_key = TRUE)
expect_equal(nrow(v), 53L)
expect_identical(anyDuplicated(v[c("metric", "unit", "adjusted")]), 0L)
check <- function(metric, unit, adjusted, num, den) {
  i <- which(v$metric == metric & v$unit == unit & v$adjusted == adjusted)
  expect_length(i, 1L)
  expect_equal(v$numerator[i], num, tolerance = 1e-12)
  expect_equal(v$denominator[i], den)
  expect_equal(v$estimate[i], num / den, tolerance = 1e-12)
}
check("DCAP", "record", FALSE, -1/6, 7)
check("DCAP", "survey", FALSE, 0, 21)
check("DCAP", "record", TRUE, -5/6, 5)
check("DCAP", "survey", TRUE, -2, 15)
check("DiSCO", "key", FALSE, 3, 6)
check("DiSCO", "key", TRUE, 2, 5)
```
