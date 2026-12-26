# Comprehensive source audit — weights 1.1.2

**Audit date:** 2026-12-25 (US Eastern)  
**Audited baseline:** `main` at `64fe309c5472ac80ca1007a3f3818c70678fdd4d`  
**Scope:** All 38 R source files, both C source files, `DESCRIPTION`, `NAMESPACE`, `NEWS`, repository tree, and all 25 Rd pages (documentation alias/example inventory plus targeted detailed review).  
**Method:** Source-level review through the GitHub connector and comparison against public CRAN metadata/checks. **No R executable was available in the audit environment; these findings have not been verified by executing R, running R CMD check, ASAN/UBSAN, or producing plots.** All bug statements below are *static findings* with proposed reproductions, not assertions of completed dynamic tests.

## Executive assessment

The repository preserves a substantial, established statistical package, but **passing CRAN checks is not equivalent to validating every statistical or optional code path**. Prioritize correctness and C boundary safety before new functionality. There are independently identified defects in native correlation, weighted cross-tabulation, regression tables, three-way chi-square, weighted graphics, and interaction predictions. No release should be based on these source changes until those paths have reproducible tests.

The CRAN page lists version 1.1.2 (published 2025-06-18), a compiled package, and numerous reverse dependencies. The CRAN checks page **retrieved during this audit** showed 13 OK flavors, but that page's explicit last-updated date was **2026-08-04**, and is not a substitute for a new check of the GitHub source. Sources: https://cran.r-project.org/web/packages/weights/index.html and https://cran.r-project.org/web/checks/check_results_weights.html .

### Severity convention

- **P0:** likely outright failure, incorrect core result, or memory-safety hazard; validate and address before feature work.
- **P1:** material statistical incorrectness or common API path failure.
- **P2:** robustness, documentation, release engineering, or less common behavior.
- **P3:** polish and future-hardening opportunities.

## Finding register

### P0 — immediate verification and remediation

**W-001 | Native entry point signature/call mismatch (portability risk).**  
`src/init.c` registers `wcorr` with **four** arguments, while `src/wcorr.c` defines `SEXP wcorr(SEXP x, SEXP y, SEXP w)` with **three**. Importantly, **`.Call` has no `NAOK` control argument**: `R/wtd.cors.R` passes `NAOK=TRUE` as an **actual fourth native argument**. Thus the registered count **matches what R passes**, but not the C function signature. This can appear to work on platforms whose calling conventions tolerate the extra argument (consistent with the prior successful CRAN check examples); it is not a correct or portable C interface contract. **Action:** remove `NAOK=TRUE` from `.Call`, register arity 3, and add installed-package smoke tests against `stats::cor` on unit-weight data. Verify across platforms.

**W-002 | Native correlation lacks bounds and input-type defenses.**  
`R/wtd.cors.R` does not verify equal observation counts in `x`/`y` or that `length(weight) == nrow(x)`. `src/wcorr.c` obtains its row count from `x` but indexes the `y` matrix and weight vector using that count with no length/dimension checks. Mismatched input could result in out-of-bounds reads (or worse); this is a memory-safety issue, not just an R error-message problem. Both layers need validation. Also handle finite/nonnegative weights, zero sum of pairwise weights, constant vectors, and missing/nonfinite values. **Action:** guards in both R wrapper and C function; use a sanitized copy in valgrind/ASAN/UBSAN testing and adversarial shape tests.

**W-003 | Cross-tab percentages are not cell proportions.**  
`R/wtd.xtab.R` computes row/column/total percentages with `wpct` applied to vectors of cell counts. `wpct` tabulates the frequencies of *count values*; it does not divide each cell by its corresponding row, column, or grand total. `format_percent` also ignores the `digits` argument, always doing `round(100*x)`. **Action:** explicitly compute `sweep(mat,1,rowSums(mat),"/")`, `sweep(mat,2,colSums(mat),"/")`, or `mat/sum(mat)`; define zero-margin behavior and test exact numeric matrices, including 3-way slices.

**W-004 | Regression-table coefficient mapping appears nonfunctional.**  
In `R/onetable.R`, `onetable.single` constructs a data frame with coefficient identifiers as *row names*, but `onetable` aligns estimates via `names(coefs$Estimate)`, `names(coefs[['Std. Err']])`, etc. Data-frame column extraction does not ordinarily inherit row names as element names. Also, the default `data.frame(check.names=TRUE)` turns the `Std. Err` column into `Std..Err`, while the caller looks for `Std. Err`; this can yield `NULL`. Consequently, the named output vectors are left blank. Separate defects affect statistic placement: the column-index expression is ambiguous/error-prone, `val` is reused after a conditional where it may not have been set for the current model, and the statistics placement block is duplicated. Multinomial coefficient matrices do not match the regular `Estimate` column contract. **Action:** map by `rownames(coefs)`, remove duplicated code, explicitly calculate `1 + (i-1)*(if (collapse) 1 else 4)`, and build golden-output tests for `lm`, `glm`, `polr`, and `multinom`.

**W-005 | Three-way chi-square decomposition indexes a vector as a matrix.**  
`R/wtd.chi.sq.R` assigns `v12sep <- unlist(sapply(...))` (and equivalents `v13sep`, `v23sep`), then uses `v12sep[1,]` and `v12sep[2,]`. `unlist` strips dimensions, making the two-index operation invalid. The Rd examples themselves exercise this path. **Action:** retain a properly shaped matrix, handle one-level and sparse cases, and independently verify the intended decomposition/statistical degrees of freedom rather than just fixing the indexing.

### P1 — numerical correctness and widely used paths

**W-006 | Partial covariance uses variance product rather than standard-deviation product.**  
`R/wtd.partial.cov.R` sets `vsx` and `vsy` to weighted *variances*, then multiplies their outer product by a correlation-like coefficient. Covariance on the original scale requires `sqrt(var_x)*sqrt(var_y)*r`, not `var_x*var_y*r`. Additionally the scaling of its `std.err` needs independent statistical review. Test on `x = 2*z` and `y = 3*z` after residualization against unrelated covariates.

**W-007 | Pairwise missingness undermines covariance/correlation equivalence.**  
`R/wtd.cov.R` estimates variances marginally for each column but derives correlation coefficients via pairwise-complete regressions, which can use different subsets. `R/onecor.wtd.R` uses regression coefficients rather than a direct centered weighted cross-product. In `R/wtd.cov.R`, the combination can fail to reproduce a pairwise weighted covariance. **Action:** define per-pair filtering once and calculate weighted means, covariance, variances, and inference consistently; compare to known identities.

**W-008 | Correlation and bootstrap pathways need structural and inferential tests.**  
`R/wtd.cor.R` uses nested `lapply`/`sapply` with shape-dependent simplification, produces different matrix orientations across branches, and computes bootstrap `t.value` against the mean of bootstrap estimates rather than clearly specifying the original estimate. `R/onecor.wtd.R` indexes regression coefficient row 2 and can fail on zero variance, fewer than two usable pairs, singular data, or problematic weights. **Action:** establish a stable output-shape contract for 1x1, 1xN, Nx1, and NxM inputs, with and without `bootse`; test analytical and bootstrap inference independently.

**W-009 | One-sample bootstrap p-values compare to the null twice.**  
`R/wtd.t.test.R` defines `sepests <- bootstrap_mean - y`, then computes `sepests > y` and `sepests < y`. The threshold should be zero if the bootstrap statistic is a mean difference from the null. One-sided directions also require verification; bootstrap sign proportions are not automatically valid null-hypothesis p-values. **Action:** separately design and test a null-centered bootstrap test; preserve existing API until semantics approved.

**W-010 | Common weighted t-test inputs are insufficiently validated.**  
`R/wtd.t.test.R` does not robustly handle weight-length mismatch, nonfinite/negative/zero-total weights, small effective samples, empty samples, or zero variance. Bootstrap sampling uses `round(sum(weights))` as the resample size, which changes with `mean1` and the semantics assigned to weights. **Action:** document analytic/frequency/probability-weight behavior and test against R's unweighted `t.test` for the special case of unit weights.

**W-011 | Weighted boxplot whiskers and weight semantics are inconsistent.**  
`R/wtd.boxplot.R` puts whiskers exactly at the 1.5-IQR *fences* bounded by min/max rather than at the most extreme observed non-outlier values (standard Tukey behavior). Quantiles use `Hmisc::wtd.quantile` with default weight normalization, which may make numerical results depend on arbitrary scaling of survey weights. Zero-weight values can determine visible outliers/axis limits. **Action:** agree on weighted quantile definition, test invariance to positive scaling where applicable, compute actual observed whisker endpoints, validate groups/weights, expose summary values for testing.

**W-012 | Weighted barplot fails its default-vector use case.**  
`R/wtd.barplot.R` creates default weights via `rep(1, nrow(x))`, whereas documented `x` is a categorical vector (usually `nrow(x) == NULL`). Missing weights and empty factor levels also need treatment; hardcoded graphics parameters conflict with user-supplied `...`. **Action:** `length(x)` and validation; compare weighted totals with `table` and `tapply`; test percentages, empty levels, NA, graphical overrides.

**W-013 | Weighted violin density lacks consistent data/weight handling.**  
`R/wtd.violinplot.R` cleans complete cases into `df` but computes the global plotting density from original `x` and original weights. Automatic `stats::density` bandwidth selection is not fully weight-aware, potentially changing shape under extreme weighting. Global limits may not include all group-level density supports; constant and tiny groups disappear silently. For multiple colors the index `col[i %% length(col) + 1]` rotates colors (first group gets second). **Action:** consistent prefiltering, valid group weights, explicit bandwidth policy and weighted effective sample size considerations, correct indexing, plot-support limits, reference tests.

**W-014 | Interaction prediction's alternative approaches contain incorrect indexing and inputs.**  
`R/findwtdinteraction.default.R` and `R/findwtdinteraction.lmerMod.R`: the `at` approach indexes `weight[pd[,at]==bylevs[a]]` rather than matching `atlevs`; loops use actual values as matrix indices rather than integer positions; the `atby` approach uses `pd[pd[,at]==a & pd[,by]==b]` (missing row comma), then predicts with `newdata=x` where `x` is the model rather than the manipulated frame. The `by` approach also needs factor/continuous handling checked. **Action:** independent parameterized tests for all five approaches, numeric/factor predictors, with/without weights; do not assume only the default approach works.

**W-015 | Prediction objects and pooled multiple-imputation uncertainty are inconsistent.**  
The non-prototypical interaction approaches populate `Means` but not `SEs`, while `plotinteractpreds.interactpreds` unconditionally accesses `SEs` and computes intervals. `R/findwtdinteraction.list.R` and `R/findwtdinteraction.mira.R` pass the apparent standard errors into `mice::pool.scalar` as if they were variances, and take its `t` (total variance) as the pooled **standard error** rather than its square root. The exact API contract must be verified against installed `mice`. **Action:** separate estimated variances and SEs, use correct Rubin pooling, specify supported combinations, and test against hand-calculated examples.

**W-016 | Multinomial summaries/plots warrant focused shape tests.**  
`R/coeffer.R` uses coefficients by outcome in `coeffer.multinom`, but `onetable.single` assumes a different data-frame schema. `R/findwtdinteraction.multinom.R` requires `data` but does not validate its presence and performs standardization before completing/validating weights. `R/plotinteractpreds.interactpredsmnl.R` has no SE support. **Action:** two- and three-outcome tests, factor predictors, missing rows, axes and legend snapshot tests.

**W-017 | ANOVA assumes a sampling/weight interpretation that is not explicit.**  
`R/wtd.anova.R` computes weighted sums of squares but uses unweighted observation-count residual df `length(response)-number_of_groups`; weights are neither normalized nor characterized as frequency vs precision weights. Results and p-values may change under arbitrary weight scaling. Empty/unused groups and missing data can give nonfinite results. **Action:** explicitly choose estimand/df semantics; compare unit-weight cases to `aov` and documented weighted cases to agreed reference estimators.

**W-018 | Weighted inferential methods are not survey-design-based inference.**  
`wtd.t.test`, `wtd.chi.sq`, `wtd.cor`, and `wtd.anova` use weight-based approximations that do **not** account for PSU clustering, stratification, replicate weights, or survey-design degrees of freedom. This is not necessarily a bug, but the scope/assumptions must be explicit to prevent users interpreting these as design-based tests. **Action:** clear methodological notes, examples, and comparisons with `survey` where appropriate, without silently changing historical definitions.

### P2 — robustness and API maintenance

**W-019 | Histogram filtering and breaks handling need edge-case tests.**  
`R/wtd.hist.R` filters finite `x` but does not consistently validate or remove missing/nonfinite `weight`, which can make its weighted total `n` nonfinite. It includes adapted, old `hist.default` code and deserves parity tests for breaks, density, plotting, and no-weight behavior against base R.

**W-020 | Recoding helpers have edge-case and type pitfalls.**  
`R/nalevs.R` and `R/na.levs.R` divide by range even for constant/all-missing data; `na.levs.factor` refers to undefined `weights` rather than the `weight` parameter. `R/dummify.R` uses the literal synthetic level `NAFACTOR` and may collide with an existing level; check all-NA and one-level factors. `R/stdz.R` should explicitly define behavior for zero variance.

**W-021 | Percentages helper needs clearer contracts.**  
`R/wpct.R` calls `Hmisc::wtd.table` three times, reverses output for logical inputs, and does not guard zero-total or bad weights. Verify whether users rely on logical reversal before changing it.

**W-022 | Model summary sample sizes and methods need review.**  
`R/findn.R` uses `sum(x$weights)` as the multinomial model's `n`, rather than necessarily the observed sample size; other model classes use residual count or `nobs`. `coeffer.default` assumes the fourth coefficient-summary column is a p-value. Document which model classes satisfy that contract and add class-specific golden tests.

**W-023 | Plotting methods leak graphics state or inconsistent arguments.**  
The `plotinteractpreds` methods have extensive repeated logic; `R/plotinteractpreds.interactpreds.R` has commented-out multi-panel-state restoration and uses `plot(acrosslevs ~ acrossvals)` rather than a consistently numeric empty-plot scaffold. Multi-panel, one-level, CI-missing, overlay and legend behavior need snapshot/structural tests.

**W-024 | Version metadata and NEWS are out of sync.**  
`DESCRIPTION` says version 1.1.2 and `NeedsCompilation: no`, despite C sources in `src/`. The CRAN package page correctly reports compilation required. `NEWS` documents 1.1.0 but not 1.1.1/1.1.2. `NEWS` also mentions `wtd.quantile()`, yet there is no corresponding exported package function or source/Rd file (the package uses `Hmisc::wtd.quantile` internally). Update the record after checking release history.

**W-025 | Inconsistent reference documentation.**  
`man/wtd.violinplot.Rd` repeatedly claims the implementation calls/passes arguments to `vioplot::vioplot`; the source instead draws `graphics::polygon`. `man/wtd.boxplot.Rd` says graphical `...` reaches `rect`, but it only reaches the initial `plot`. `man/wtd.xtab.Rd` documents `digits`, which the implementation ignores. Function examples are not enough to cover these discrepancies. Consider maintaining one reliable documentation source (Rd or roxygen) rather than allowing hand-maintained Rd and roxygen comments to diverge.

**W-026 | Repository contains transient and compiled files.**  
Tracked items: `.DS_Store`, `R/.Rhistory`, `man/.Rhistory`, `man/.Rapp.history`, `src/wcorr.o`, `src/wcorr.so`. Remove them from future source revisions and add `.gitignore` and `.Rbuildignore` as appropriate. **Privacy note:** `R/.Rhistory` is ~25 KB and may contain unrelated local commands/paths. Review exposure privately; deletion from main does not erase public Git history, and a history rewrite requires deliberate coordination. No history file content was reproduced in this audit.

**W-027 | Baseline verification and CI are missing.**  
No tracked test suite, GitHub Actions workflow, `README`, or contribution/provenance policy in audited tree. Create `testthat` or equivalent tests, automated `R CMD check` for Linux/macOS/Windows, native build tests, golden statistical cases, and optional sanitizer jobs. Record exact package/dependency versions for reproductions.

**W-028 | Package metadata and dependency hygiene.**  
Add `URL` and `BugReports` to `DESCRIPTION` after public URL verification. Audit package imports versus actual runtime references and optional-package calls. Reassess `vioplot` as Suggested dependency only if it is still actually used; review documentation-only links separately. Preserve existing R Core adaptation copyright/license notice in `R/wtd.hist.R`.

**W-029 | Minor utilities need targeted resilience tests.**  
`R/rd.R` format escalation may behave unexpectedly for exact zeros, NAs and infinities; `R/starmaker.R` treats absolute p-values, has no p-in-[0,1] validation, and assumes monotone thresholds. These are lower-risk than the statistical and native defects.

## Provenance and attribution

Per maintainer statement, the **only original AI-aided R implementations** were:

- `R/wtd.barplot.R`
- `R/wtd.boxplot.R`
- `R/wtd.violinplot.R`

All other original package implementation work should be documented as **No AI used**, retaining original human and R Core contributor credits; do not retroactively relabel earlier code as AI-written because an AI later audits it. The precise choice between **AI generated** and **Collaboratively generated** for the three functions, and provenance of their corresponding Rd files, remains to be established; label those as **pending classification** rather than guessing. New audit text is **AI generated** and human review is pending; any future AI changes should record file- or function-level provenance in a `PROVENANCE.md` without overwriting the historical baseline.

The four allowed substantive labels are: **AI generated**, **Collaboratively generated**, **Human generated + AI edited**, and **No AI used**. An administrative pending/unknown state can be used without treating it as a fifth substantive label.

## Reproducible validation plan

The following are **proposed** R test cases; none were run during this audit.

1. **Installation/native smoke:** build from clean tree, `library(weights)`, exercise `wtd.cors(c(1,2,3), c(2,4,6))`, compare with `cor`; run with malformed `x/y/weight` lengths and ensure a safe informative R error, never a segfault.
2. **Cross-tabs:** use a known 2x2 table with distinct counts; require row percentages sum to 100 within nonempty rows, column percentages sum to 100 within nonempty columns, and total percentages sum to 100; repeat by third-variable slice and with zero margins.
3. **Regression table:** fit `lm(mpg~wt+hp,mtcars)`; require coefficient cells nonblank and numerically match `coef(summary(model))`; repeat with two models, `collapse=TRUE`, missing covariates, `glm`, `polr`, and `multinom`.
4. **Three-way chi-square:** exercise the existing `man/wtd.chi.sq.Rd` three-variable example and verify seven named rows plus independent reference calculations.
5. **Covariance:** for nonconstant `x` and `y` require covariance on unit weights to agree with `cov` under the documented normalization; verify rescaling identities `cov(2*x,3*y)=6*cov(x,y)` including partial covariance after residualization.
6. **Inference:** known unweighted/weighted one- and two-sample tests; one-sample null `y != 0` with `bootse=TRUE,bootp=TRUE`, fixed seed, missingness, zero weights, and expected directional significance.
7. **Weighted graphics:** save headless plots for equal weights, scaled weights, extreme weights, NA, zero weights, one-observation/constant groups, unused levels, and user color/axis overrides. Separately inspect numeric box hinges/whiskers and violin density mass.
8. **Interaction models:** prediction agreement with direct `predict` for `lm`/`glm`, numeric/factor `across/by/at`, each approach, and both plotted/unplotted pathways; hand-check pooled MI variance.
9. **Package hygiene:** `R CMD build`, `R CMD check --as-cran` and test on R-release/R-devel for Linux, macOS and Windows; inspect native checks and reverse-dependency behavior before release.

## Suggested execution order

**Stage 0 — safety:** assess R history exposure; remove transient/compiled artifacts with ignore rules; correct native registration and validate the C boundary. No history rewrite without review.

**Stage 1 — baseline:** add CI and test fixtures based on the existing CRAN 1.1.2 behavior, flag known incorrect outputs as expected failures; record numerical/plot conventions and protect stable behavior.

**Stage 2 — P0 correctness:** fix `wtd.xtab`, `wtd.chi.sq`, `onetable` after validating intended output contracts; test native correlation with sanitizers.

**Stage 3 — statistical methods:** correct partial covariance, bootstrap inference, correlation/missingness, ANOVA semantics, and interaction predictions with reference calculations.

**Stage 4 — three AI-assisted plotting functions:** fix defects, review weight semantics and user-facing designs, keep historical provenance explicit.

**Stage 5 — documentation/release:** README from original Rd content, full provenance matrix, versioned NEWS, API documentation consistency, reverse-dependency checks, then CRAN release preparation.

## Audit limitations and sign-off criteria

This is a **comprehensive repository-source review**, not a completed runtime or statistical validation. Findings requiring numerical inference, R parsing/dispatch behavior, or native execution must be reproduced under R. No C sanitizers or R CMD checks were executed in this environment. The GitHub branch containing this report changes **no package code**, public API, data, or documentation for installed users. Before marking the audit complete, each P0/P1 needs (a) an executable reproducer, (b) agreed expected behavior, (c) tests and fix or documented limitation, and (d) passing automated checks.
