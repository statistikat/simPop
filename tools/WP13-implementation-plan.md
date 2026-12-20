# WP13 disclosure measures in riskutility and simPop

## Goal

Give the five measures explicit populations and denominators. Keep existing
standalone results available for reproducibility. Put the calculations in
riskutility and use them from simPop without making riskutility mandatory.

The reference is [AIML4OS D13.1](https://github.com/AIML4OS/WP13/blob/main/Deliverable%20report%20D13.1.pdf),
especially pages 11–12, 21, 26, 31–32, 38–39 and 93–96. For exact matching,
check the [synthpop source](https://github.com/cran/synthpop/blob/master/R/disclosure.R#L344-L484)
for the original-record denominators. The German case also considers a
distinct-key ratio. Label the record-weighted calculation explicitly.

## Counting rules

Use X for the original sample, Y for the synthetic release, K for the
attacker's keys, and T for one target. Use complete cases separately in
each file. Identity checks need only K. Attribution needs K and T.
Count the denominator after exclusions and include unmatched original
records in the two all-original rates. Keep exact matching separate from
fuzzy matching. Do not equate equal row counts with known record linkage.

| Quantity | Definition and check |
|---|---|
| repU | Number of K patterns occurring exactly once in X and exactly once in Y, divided by eligible X rows. Retain the old share of Y matching X singletons under a different label. Also show uniqueness in X and Y. |
| DiSCO | For each X row find its K class in Y. Count the row if that class contains one distinct T equal to the original T. Divide by all eligible X rows. |
| DiSDiO | Restrict the DiSCO numerator to X key classes also containing one distinct T. Use the same denominator. The difference counts correct certainties in originally mixed classes and is not a causal leakage estimate. |
| TCAP | Show counts of matched and unmatched X records and those matching a homogeneous Y class. The conditional rate divides the DiSCO numerator by this last count. The matched variant divides by matched X records. Report unavailable rates for zero denominators. Preserve the existing certain variant and identify its denominator. |
| DCAP | Report raw mean CAP over matched X records, the marginal baseline used by riskutility, and their difference. Label the difference in probability units or percentage points. Keep the ratio separate. |

For numerical targets, explicitly distinguish exact equality from pooled
quantile categories used by CAP functions. Check existing defaults before
reusing their results. Do not silently use bins for exact disclosure.
Keep logical-rule exclusions and survey-weighted estimates separate from
the unweighted, unadjusted comparison. Do not assign new safety cutoffs.

## Implementation order

1. Check the current APIs, native report, tests and CRAN 0.2.0 behaviour.
   Work on a dedicated branch off riskutility main.
2. Implement the exact key-class comparisons in riskutility. Avoid a
   many-to-many row join and delimiter-based collisions. Expose aggregate
   numerators, denominators, units and results. Preserve legacy fields.
3. Connect the measures to the disclosure report, including individual
   selection, grouped selection and all measures. Update help, examples,
   release notes and focused tests.
4. Adapt simPop privacyReport() to use the new results. Keep the optional
   dependency and support already released riskutility versions. Advertise
   limitations explicitly. Preserve aggregate-only output by default.
5. Verify the cross-package results and open a draft pull request against
   matthias-da/riskutility. Leave unrelated simPop changes out of that PR.

## Checks before delivery

- [x] Hand-computed unequal-size fixture with duplicate synthetic copies,
      mixed and homogeneous classes, wrong guesses and unmatched keys.
- [x] Original singleton copied twice gives two legacy hits and zero repU.
- [x] Mixed synthetic classes never count as certain disclosures. A mixed
      original class can contribute to DiSCO and cannot contribute to DiSDiO.
- [x] Missing keys and targets, different factor levels, composite keys
      containing separators, constant targets and empty denominators.
- [x] Confirm units, baseline, TCAP variants and no misleading PASS status
      for a missing denominator. Verify no mutation or row-level output by default.
- [x] Test explicit measure selection, all measures, key-only input,
      data frames and package-specific object inputs.
- [x] Run focused and broader riskutility tests and check generated help.
- [x] Run simPop tests with the proposed version, earlier releases and
      without the optional dependency.
- [x] Reproduce the 593-person EU-SILC example using age and rb090 as keys
      and pl030 as target. Expect 7 key patterns unique in both, 25 legacy
      key-only copies, 157 correct among 199 unambiguous predictions,
      101 also unambiguous in X, raw CAP about 0.5465 and DCAP about 0.1384.
      Do not compare key-only and key-plus-target copy rates as equivalents.
- [x] Review the final diffs, PR base and head, and report any untested cases.

## Verification results

[Draft riskutility PR 5](https://github.com/matthias-da/riskutility/pull/5)
targets main from codex/wp13-disclosure. The initial checks used b9b6e7b. GitHub listed no CI checks
when the PR was verified.

- The full riskutility suite had 5,539 passing expectations, zero errors or
  failures, 83 skips and 31 warnings. All 41 new expectations passed.
  Optional synthpop comparison tests were skipped. The changed help files
  passed tools::checkRd.
- The initial 47 simPop privacyReport checks passed separately with the proposed
  branch, upstream 0.3.0 and CRAN 0.2.0. The missing-dependency test passed.
  On 45 seeded examples with numeric, factor and character targets, the
  proposed branch and the 0.2.0 compatibility path agreed on values,
  references and statuses.
- With eusilcS, exclude households containing missing pl030, use seed 102
  to sample 700 households, take the first 300 for training and draw a
  same-size holdout from the remainder. Use direct simStructure with age
  and rb090, then multinomial simCategorical for pl030 with seed 13.
  All three versions gave the results below.

| Measure | Observed result |
|---|---|
| repU | 7/593 |
| Singleton copies | 25/593 synthetic rows |
| DiSCO | 157/593 |
| DiSDiO | 101/593 |
| DiSCO minus DiSDiO | 56/593 |
| Conditional TCAP | 157/199 |
| Matched TCAP | 157/584 |
| Certain TCAP | 101/584 |
| CAP | 0.546477 |
| Synthetic modal baseline | 0.408094 |
| DCAP | 0.138382 |

## Pre-merge review

- [x] Document the DiSCO migration in the help and NEWS. The riskutility
  0.2.0 report counted synthetic rows matching any original key and target.
  The new report counts correctly inferred original rows and divides by
  eligible original size. The old count cannot be converted by rescaling.
- [x] Retain the unweighted, record-level scenario. It estimates the share
  of eligible sample records exposed under exact key matching. A distinct-key
  ratio would give rare and common classes equal influence. Survey weights
  would change the target to a population estimate. Logical exclusions would
  require explicit rules about which predictions an attacker already knows.
  None of those alternative assumptions is implicit in this report.
- [x] Run synthpop 1.9-3 comparisons. The focused riskutility suite with
  NOT_CRAN=true passed 379 expectations with zero skips and one warning
  about fabricated key combinations in a privacy-model test. All 50 simPop
  checks passed separately with the three riskutility versions. The check
  without riskutility also passed.

### Migration example

Use original key-target pairs (a, yes), (b, yes), (c, no) and synthetic
pairs (a, yes), (a, yes), (b, yes), (b, no), (d, no). The legacy count is
3. Only a gives an unambiguous correct guess, so DiSCO and DiSDiO are both
1/3. No key is unique in both files. The four synthetic rows with key a or
b match original singletons, giving a copy share of 4/5. Matched CAP is
(1 + 0.5)/2 = 0.75. Subtracting the synthetic modal share of 0.60 gives
DCAP of 0.15. Counting the unmatched original as zero yields 50% for
synthpop DCAPd.

### EU-SILC comparison with synthpop 1.9-3

On the same complete keys and target, repU, DiSCO, DiSDiO and conditional
TCAP agreed to within 1e-8 percentage points. For matched records, the
riskutility mean CAP is 54.6477%. Multiplying the unrounded mean by 584/593
gives 53.8183%, which agrees with synthpop attrib$DCAPd. This comparison
uses the raw mean before subtracting the baseline. The riskutility
differential DCAP is 13.8382 percentage points. These checks cover the
specified examples and do not establish equivalence for all measures or
input types.
