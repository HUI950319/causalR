# causalR (development version)

* The estimate cells of `plt_hte_sub()`, and so of the `save_hte()` forest
  plot, printed with one decimal take two where their printed numbers
  repeat (author, 2026-12-11, paper-pac PTC distant metastasis paper 63,
  Supplementary Figure 6: 0.25 (0.16, 0.35) read "0.3 (0.2, 0.3)"; paper
  18 "0.0 (0.0, 0.1)" now reads "0.03 (-0.05, 0.10)"). Other cells keep
  their digits.

* `plt_hte_sub()`, and so the forest plot of `save_hte()`, carries the axis
  to each end of a given `axis_args$xlim` with a blank tick where no tick
  falls on it: forestplot ended the axis at the outer ticks, so
  `xlim = c(-0.04, 0.10)` drew 0 to 10% and the left direction label ran
  into the effect header (paper-pac PTC distant metastasis paper 65,
  2026-12-10). On an automatic axis whose reference line sits near one end,
  the short side takes whole tick steps, at most to the length of the other
  side and at twice the step past seven ticks, before the forest column
  widens for its direction label, where that label would make the column
  more than twice as wide as the table needs: risk differences of -0.5 to
  8.9% made a 16.5 in page and now make a 12 in one with ticks every 2.5
  from -7.5 to 7.5 (paper 65). Of the series' 70 causal forest plots only
  those of papers 37, 47 and 65 change (9.7, 14.0 and 15.7 in wide on their
  own, now 7.3, 10.3 and 11.2 in); a smaller excess still widens the column
  as before.

* `plt_hte_dep()`, `plt_hte_cate()`, `plt_hte_rate()` and `plt_hte_unihtee()`
  finish with `UtilsR::fmt_frame()` (UtilsR 0.6.24): their strips, drawn
  unclipped at twice the width the clipped panel frame shows, now take that
  width and lose the side against the panel, so where the two meet is one
  line; axis ticks take the frame's width, colour and butt ends (author,
  2026-12-08, after a 300 dpi audit of every strip plot).

* The CATE axis title of `plt_hte_cate()` and the `save_hte()` waterfall
  breaks before the arms when the whole line is longer than 28 characters,
  not only when the arm names are long: "CATE: S(36) difference (%), CT -
  no CT" stayed on one line and ran past the top of the panel into the
  panel tag (paper-pac appendix papers 9 and 14, 2026-12-08).

* `save_hte()` widens the page to what the stacked panels take: a two-line
  CATE axis title and wide ticks pushed the forest plot past a page of its
  width plus 1.2 in, cutting off the right border of the waterfall and the
  last tick of the forest axis (paper-pac PTC distant metastasis papers 11,
  12 and 20, 2026-12-06). Its CATE waterfall reads in percentage points when
  the forest plot does, through the new `percent` argument of
  `plt_hte_cate()` (default `FALSE`), and names the unit, e.g.
  "CATE: risk difference (%), Unmarried - Married"; the calibration test is
  unchanged. The default axis titles of `plt_hte_sub()`, `plt_hte_cate()`,
  `plt_hte_rate()` and `save_hte()` join the arms with the minus sign
  (U+2212) instead of a hyphen; a title given by hand is kept as written.

* Numbers that round to zero print without a sign in `plt_hte_sub()`,
  `plt_hte_cate()` and `save_hte()`: "White -0.2 (-0.3, -0.0)" read as an
  upper limit below zero (paper-pac PTC distant metastasis papers 15, 17
  and 18, 2026-12-06). Other numbers keep the minus sign.

* `plt_hte_sub()` names the interval in the default
  effect header, "Risk difference, % (95% CI)" or "Risk ratio (95% CI)" at
  `conf_level`, and calls the odds ratio of a binary outcome "OR (95% CI)",
  as the manuscripts' other forest plots do. The automatic effect header in
  `save_hte()` always uses `(95% CI)`, including the two-line survival header
  `"5-year DSS\ndifference, % (95% CI)"`. Its interval limits follow
  `sub_args$conf_level`. A custom `header_list$effect` takes precedence.
  The longer header widens a risk-difference page by
  about 0.7 in (paper-pac HTC distant metastasis paper 7: 10.2 to 10.9 in).
  Negative numbers in the table, on the axis, on the CATE axis of
  `plt_hte_cate()` and in its calibration box take the minus sign (U+2212)
  instead of a hyphen, as the tables write them; "A - B" in a title keeps
  its hyphen. `save_hte()` passes `imp_args$label_args = list(min_per =
  0.04)` to `MLR::plt_bar_per()`, which leaves the sectors of the rings
  under 4% unlabelled: their names and percentages ran into each other
  (HTC papers 4 and 7, PTC papers 5 and 10). It needs MLR from 2026-12-05
  (author, 2026-12-05).

* `save_hte()` gives the CATE waterfall 0.43 of the page width, at least
  3.6 in, where it always took 3.6 in (author, 2026-12-04): paper-pac FTC
  distant metastasis papers 3 and 4 had been set by hand to 4.5 and 4.6 in
  on 10.2 and 10.8 in pages, as the long CATE axis title ran past a 3.6 in
  panel, and PTC paper 9 goes from 11.6 x 7.8 to 11.6 x 9.2 in. A given
  `top_height` is unchanged.

* `save_hte()` gives the importance bars 0.52 of the page width, at least
  4.1 in, where they always took 4.1 in (author, 2026-12-04, who preferred
  paper-pac FTC distant metastasis paper 6, 5 in on a 9.6 in page): a wide
  page was a flat one, and PTC papers 5 and 7 went from 9.6 x 8.3 to
  9.6 x 9.2 in and 10.6 x 8.3 to 10.6 x 9.7 in. A given `top_height`, the
  CATE waterfall (3.6 in) and `panel = "none"` are unchanged.

* `plt_hte_sub()`, and so `save_hte()`, breaks long arm names onto two lines
  (over 24 characters together, such as "Beyond strap muscles" and "No gross
  ETE"): the default count header after the slash, the default axis title
  before the arms and, when the header has two lines, the default direction
  labels after "Higher with" / "Favours" (author, 2026-12-04, paper-pac PTC
  distant metastasis papers 5, 7 and 9, whose subgroup forest plots ran
  13-15 in wide on one-line labels and stretched the importance panel of the
  `save_hte()` page to the same width; they now run 9-10 in). The CATE axis
  title of `plt_hte_cate()`, the `save_hte()` waterfall and the dependence
  plots breaks the same way ("CATE: risk\nBeyond strap muscles - No gross
  ETE"), which ran past the waterfall panel and under its tag (paper 9).
  Short arm names and labels set by hand are unchanged.

* `plt_hte_sub()`, and so `save_hte()`, draws the automatic axis (no
  `axis_args$xlim` or `xticks`) of RegR's forest plots
  (`plt_eff2(axis_args = list(xlim = "auto"))`), so a paper's forest plots
  read alike: for ratios and odds ratios ticks at the powers of two nearest
  the outermost values (intervals from 1.2 to 6.0 read 0.5, 1, 2, 4, 8, not
  0.5, 1, 2, 5, 10), for differences 3-5 evenly spaced round ticks on 0,
  counted as printed (-2, 0, 2, 4 percentage points, not -1 to 4 in steps of
  1); a range past the outer tick ends in a blank tick, so no interval hangs
  off the axis line. PTC M1 forest plots narrowed from 12.2 to 10.9 in
  (paper 6) and, on the risk-difference scale, from 10.3 to 8.1 in (paper 1;
  2026-12-04). A given `xlim` keeps its ticks as before.

* `get_hte()` gives `measure = "ratio"` and `"OR"` for the ATT, ATC and ATO
  as well as the ATE, and `plt_hte_sub()` draws them through its new
  `estimand` argument, after `measure` (`save_hte()` passes it in
  `sub_args`). Before averaging, each patient's arm scores are weighted by
  e, 1 - e or e(1 - e), the balancing weights of PSweight; the ATE keeps its
  plain means, so every earlier result is unchanged, and the combinations
  once skipped with a message are now estimated. The ATO keeps every patient
  where propensities near 0 or 1 make a ratio of the ATE unstable: in PTC M1
  paper 1 (161,829 patients, propensities 0.003 to 0.919) the ratio of the
  two age groups' odds ratios was 0.79 (P = 0.14) for the ATE, 0.50 for the
  ATO, 0.45 in the logistic interaction model and 0.45 with PSweight's
  augmented overlap weights (2026-12-04).

* `save_hte(panel = "none")` draws the subgroup forest plot alone, untagged
  and at its own size, with the palette of `color`, the two-line survival
  headers and the titles completed from `RegR::set_paper()`. Both top panels
  are on the difference scale, which papers reporting only odds ratios leave
  out (PTC M1 papers 1, 2, 3 and 8, 2026-12-04).

* `plt_hte_sub()`, and so `save_hte()`, keeps the automatic ticks at both
  ends of a given `axis_args$xlim`. `pretty()` builds ticks by
  multiplication, so 3 * 0.1 = 0.30000000000000004 lay past a limit of 0.3
  and an exact comparison dropped it: `xlim = c(-0.1, 0.3)` without
  `xticks` labelled the axis only up to 20% (FTC M1 paper 8, 2026-12-04).
  Ticks within rounding of a limit are now kept and set on it.

* The calibration test of `plt_hte_cate()`, and so of panel A of
  `save_hte()`, sets "Calibration test" and the labels bold and
  right-aligned, so the colons line up, with the values plain after them,
  on a translucent white box, in 3.6-mm text (3.2 mm before), 3.5 mm from
  the frame and with a little more room under the title than between the
  rows. A waterfall puts it in the bottom right or
  the top left, whichever its bars leave more room, below the legend of
  `sub_var`: the bottom right was always under the bars when every
  patient's CATE was positive, as in the FTC M1 papers, where it also
  touched the frame (FTC M1 paper 3, supplementary figure 6, author,
  2026-12-03). A density keeps the top right.

* The label maps of `get_bal()`, `plt_hte_unihtee()`, `plt_hte_sub()` and
  `save_hte()` are all `name_map` and read the map recorded by
  `RegR::set_paper(name_map = )` (from `getOption("RegR.name_map")`, so RegR
  stays a Suggests): a map given here comes first, then the recorded one, and
  `RegR::name_map_seer` underneath as before. `name_map = NULL` keeps every
  column name and ignores the recorded map. `var_names` of `get_bal()` and
  `plt_hte_unihtee()` is the former name, which still works with one warning
  per function and session; the defaults stay free of RegR (`character()` /
  `NULL`). `save_hte()` passes its map to `MLR::plt_bar_per()` as `name_map`
  (paper-Sex PTC papers 4-10, author, 2026-11-24).

* `plt_hte_cate()` gains `max_bars`, default `1000`: beyond as many patients,
  a waterfall without `sub_var` splits them by rank into 1,000 groups of
  0.1% and draws the mean CATE of each. A 7-in waterfall is about 2,000
  pixels wide at 300 dpi, so the 146,603 bars of a SEER cohort looked the
  same as 1,000 but made the panel's PDF 188 KB instead of 14 KB and 3.5 s
  instead of 0.4 s to rasterise. The axis range of `range_q` and the
  patients counted beyond it still come from every patient, and the caption
  says how many patients each bar averages. `max_bars = NULL`, a
  `sub_var` (bars coloured by level) or `show_ci = TRUE` (per-patient
  intervals) keep one bar per patient (paper-Sex, author, 2026-11-24).

* `plt_hte_cate()` gains `range_q`, the quantiles of the CATE that bound its
  axis. The default `"auto"` picks them by the number of patients: the full
  range below 1,000, the 0.5th to 99.5th percentile below 10,000 and the 1st
  to 99th from 10,000 on. In a 146,603-patient SEER cohort the out-of-bag
  CATE ran from -210 to +56 percentage points around a median of -0.06, so
  the waterfall of `save_hte()` was an empty panel with a spike at each end.
  Only the axis is zoomed: the bars beyond run off its edge, the density is
  still estimated from every patient, the range widens to keep the ATE lines
  in view, and the gradient of an ungrouped waterfall spans the zoomed axis.
  The caption and `attr(p, "cate_range")`, which `save_hte()` keeps, count
  the patients beyond. `range_q = NULL` draws the full range as before
  (paper-Sex, author, 2026-11-24).

* `save_hte()` completes a bare `save$filename` label from
  `RegR::set_paper()`: `save = list(filename = "Supplementary Figure 13")`
  writes "Supplementary Figure 13. Heterogeneity analysis of the effect of
  sex on disease-specific survival based on causal survival forest", with
  the `treat` and `outcome` of `set_paper()` and the forest `get_hte()`
  records in `attr(x, "analysis")$forest` ("causal forest" for other
  outcomes). A result without that record stops and asks for the full name
  (paper-Sex, author, 2026-11-24).

* The N column of `plt_hte_sub()` counts the cohort as `get_hte()` received
  it, so the figure agrees with the baseline table and the flow diagram of
  the same paper; `show_n = "analysed"` counts the rows the forest used
  instead. The two differ only where `get_hte(trim = )` kept the region of
  overlap: those rows now travel with the result in
  `attr(x, "analysis")$trimmed`, together with `$n_all` and `$n_treat_all`,
  which also lets a subgroup `plt_hte_sub()` recomputes be counted on the
  same cohort. The estimates in every row still rest on the analysed rows.

* `get_hte()` gains `ps` and `trim`: a propensity score for the backend --
  fitted through WeightIt (`"glm"` and the other [get_PSW()] methods), taken
  from a column of `data`, or given as one number per row -- and the overlap
  region to keep, either `c(lower, upper)` or Crump's `"cr"`. grf grows its
  own regression forest for \eqn{e(x)} and reaches exactly 0 or 1 wherever a
  covariate region holds one arm only, which leaves the doubly robust scores
  undefined; the `glm()` + trim + `grf_args$W.hat` workaround for it was
  written out at 68 call sites across two manuscript series. `print()` and
  `attr(x, "analysis")$ps` / `$n_trimmed` report which score was used and how
  many rows trimming dropped. Defaults are unchanged.


* `plt_hte_sub()` warns when a given `axis_args$xlim` is narrower than a
  confidence interval: forestplot drew the clipped interval without a word,
  and a 183-patient subgroup reaching +24.2% on a +-20% axis was caught only
  by reading the PDF text layer. The warning names the rows and the limit
  that holds every interval; `xlim = NULL` takes the range from the data, as
  before (2026-11-17).

* `save_hte()` gains `color`: one palette for its three plots, a palette name
  of `UtilsR::pal_get()` such as `"PiYG"` or a vector of at least 9 colours.
  Colours 3 and 9 go to the forest plot (`box_col`), 5 to 3 and 7 to 9 to the
  importance bars and rings (`bar_per_palette`), and 9 and 3 to the CATE
  waterfall, the positions the oral/TRT scripts wrote out in `sub_args`,
  `imp_args` and `cate_args`; a colour given there still wins (2026-11-15).

* `plt_hte_sub()` sets a header of several lines as one block, its lines 1.2
  times the type apart instead of `row_height` apart: every line took a table
  row, which set the two lines of `save_hte()`'s headers 0.5 in apart. The
  block takes as few table rows as leave it the room a one-line header has in
  a row of 0.3 in -- one row from `row_height = 0.5` for two lines, so a
  `save_hte()` page is 0.5 in shorter, and a row per line at the default
  `0.3` -- and the other headers and the direction labels stand on its last
  line (2026-11-15, the Supplementary Figure 5 of the oral/TRT series).

* New `save_hte()` stacks the variable importance bars of
  `MLR::plt_bar_per()` -- or, when `sub_var` is not among the three most
  important variables, the CATE waterfall of `plt_hte_cate()` -- over the
  subgroup forest plot of `plt_hte_sub()`, and saves it at a page as wide as
  the forest plot: its count and effect headers and axis title break onto two
  lines, and the width adds 0.5 in under the bars or 1.2 in under the
  waterfall. `sub_args`, `imp_args` and `cate_args` pass the arguments of the
  three plots, merged over the defaults in the usage. MLR joins Suggests
  (2026-11-15, the Supplementary Figure 5 of the oral/TRT series).

* `plt_hte_sub()` names the arms after `cat_var` also when the treated level
  is the "no" one: an exposure ordered `Yes`, `No` with `No` treated read
  "Favours Yes" and "No - Yes", and now reads "Favours ACT" and
  "no ACT - ACT" (2026-11-14, oral/TRT paper 3). The CATE axis of
  `plt_hte_cate()`, `plt_hte_dep()` and `plt_hte_unihtee()` takes the same
  names, "CATE: S(60) PORT - no PORT" instead of "CATE: S(60) Yes - No".

* `plt_hte_cate()` gains `color`, so the plot can take a manuscript palette:
  one colour per `sub_var` level (by name or in level order, also for the
  subgroup ATE lines), the two or three colours of the waterfall gradient
  without `sub_var`, or the fill of the density. `show_calibration = TRUE`
  (default) writes the calibration rows of `get_hte()$calibration` with a
  one-sided P below 0.05 inside the first panel, bottom right of a waterfall
  and top right of a density. With `sub_var`, the legend now sits inside the
  top left of the panel instead of below it.

* `get_hte()` gains `keep_trees`, default `FALSE`: the returned `$fit` drops
  the forest's trees and keeps the per-patient fields, with the out-of-bag
  predictions cached, so every estimate, `plt_hte_sub()`, `plt_hte_rate()`,
  `plt_hte_cate()` and the `"cate"` / `"dr"` layers of `plt_hte_dep()` are
  unchanged while a saved result of 40,825 survival rows and 2000 trees
  shrinks from 209 MB to 4 MB. `get_hte_pdp()`, `get_hte_ale()`,
  `get_hte_shp()`, `plt_hte_dep()` with `display = "pdp"` or
  `type = "heat"`, and `plt_hte_cate(show_ci = TRUE)` predict from the trees
  and stop with a message pointing to `keep_trees = TRUE`. The forests
  `get_hte_icf()`, `get_hte_tree()` and `get_hte_unihtee()` fit internally
  keep their trees as before.

* `plt_hte_sub()` calls its label map `name_map`, as the RegR plotters do,
  instead of `label_column_list`. The old name still works with a
  deprecation warning, and `name_map` wins when both are given.

* Manual sensitivity bounds reject missing and non-finite values before
  fitting, with a named `bench_args$bound` diagnostic instead of an internal
  missing-condition error.

* Independent HTE categorical diagnostics compute group variances without
  observation-by-level influence matrices and use the equivalent diagonal
  Wald calculation when well conditioned. Clustered, overlapping and
  unavailable groups keep the full covariance path and existing inference.

* Propensity diagnostic plots pass only view-specific data into forced
  renderer arguments. All four PSM and PSW plot types release unused input
  columns and fitted models while preserving their data, layers and layout.

* Weight summaries rescale extreme finite weights to avoid overflow or
  underflow in ESS, standard deviation and coefficient of variation.
  `get_PSW()` rejects non-finite generated weights before reporting results,
  with the affected estimand identified.

* Continuous HTE projections and shared spline diagnostics rescale extreme
  covariate units internally to avoid variance underflow or overflow. Failed
  univariate fits retain other candidates with a diagnostic; estimates keep
  their original per-SD definition and plots keep the input units.

* Propensity and sensitivity inputs use the same stored-type normalisation
  as `get_bal()`. Integer64 covariates no longer cause spurious row deletion,
  and SPSS user-defined missingness is handled before PSM, PSW or sensitivity
  fitting independently of whether haven was preloaded.

* HTE models accept formula-special column names such as `.`, `...` and
  `..1` through internal aliases. GLM nuisances no longer expand `.` into
  internal responses; shared design matrices retain original column names,
  factor coding and row alignment.

* `plt_hte_sub()` excludes SPSS user-defined missing subgroup values through
  the same normalization as `plt_hte_cate()`. Both plots now agree on subgroup
  counts, effect estimates and interaction tests for auxiliary SPSS columns.

* `plt_hte_cate()` and `plt_hte_sub()` use the underlying values of ordinary
  labelled subgroup columns without requiring haven to be loaded. Results
  read from RDS in a fresh session preserve grouping and missing values.

* `plt_hte_cate()` retains patient distributions when every subgroup ATE
  reference line is unavailable, instead of failing while constructing an
  empty line table. Existing warnings and available overall lines are kept.

* `get_bal()` reuses identical default GLM initial propensity scores across
  matching and weighting schemes. Custom model arguments and score refits
  after trimming remain independent; matching and weighting results agree
  with separate calls.

* `get_bal()` printing uses the configured love-plot threshold for counts
  and highlighting. Older saved results without threshold metadata retain
  the conventional 0.1 cutoff.

* `get_bal()` rejects non-finite or overflowing core counts, invalid
  numeric plot controls, missing styling values and empty or duplicated
  covariate selections before model fitting.

* `get_bal()` avoids process startup for small automatic table workloads
  (one adjusted scheme, at most 1000 rows and two covariates). Explicit `cores`
  settings still select the requested serial or parallel path.

* `get_hte_unihtee()` reuses the OOB predictions computed by `get_hte()`
  when forest caching is disabled, avoiding a second prediction pass for
  continuous and survival outcomes. Results and returned cache settings agree.

* HTE subgroup plots reject unsupported list, multi-column matrix and S4
  columns with a named-column diagnostic before estimating subgroups.
  Supported categorical vectors and single-column matrices keep their behavior.

* Weighted HTE analyses require at least two positive-weight complete rows
  in each arm before fitting. Both public entry points check support after
  aligning row weights, while preserving existing cluster-error precedence.

* `plt_hte_cate()` reuses one local OOB prediction cache for scores and
  reference lines when the forest was fitted without cached predictions.
  Plot data, inference and the original forest remain unchanged.

* `get_bal()` constructs its love plot outside the analysis frame, so
  saved plot objects no longer retain unused input columns or fitted models.
  Balance statistics, plot layers and appearance are unchanged.

* `plt_hte_cate()` and `plt_hte_sub()` load bit64 methods for integer64
  subgroup columns, including results read from RDS in a new session.
  Large integer labels and missing values retain their exact meaning.

* `get_bal()` accepts a single scheme's label in `love_args$var_order`,
  translating it to cobalt's single-adjustment ordering convention.

* Unavailable OOB predictions and failed calibration regressions no longer
  abort `get_hte()` or `get_hte_unihtee()`. The two calibration rows retain
  their schema with `NA` values and a diagnostic; no rows are silently omitted.

* `get_bal()` removes unused treatment levels from its table input, so
  weighted summaries use the same two observed arms as the balance plot.
  The returned analysis data retains the original factor levels.

* `get_bal()` normalises integer64 storage, SPSS user-defined missingness
  and explicit missing factor levels before selecting complete cases. Unsafe
  integer64 ranges and unsupported column shapes fail before fitting.

* `get_hte()` and both `get_hte_unihtee()` backends reject an exposure
  column that is also an outcome, including survival time and event columns.
  The error identifies `cat_var` before any model is fitted.

* `plt_hte_cate()` keeps genuine missing factor codes separate from an
  explicit NA level, so plotted patients and subgroup estimates use the
  same groups, including their reference lines.

* `get_bal()` reports `NA` with a warning for overall categorical SMDs
  with extra covariance rank deficiency, instead of misleading zero balance.
  Printing an entirely unavailable scheme no longer reports negative infinity.

* Shared HTE spline plots use the covariate range of the fitted rows.
  Zero-weight extremes no longer extend curves or compress the visible
  region in `plt_hte_dep()` and `plt_hte_unihtee()`; inference is unchanged.

* `plt_hte_cate()` keeps only plotting data in captured environments, so
  saved plots no longer retain the full analysis object and forest. Estimates,
  layers, colours and layouts are unchanged.

* `plt_hte_cate()` warns and omits subgroup columns with no usable values,
  preserving the valid panels. It gives an explicit error when none remain.

* `plt_hte_unihtee()` rejects an empty candidate selection before creating
  any plot, avoiding dependence plots with invalid dimensions that cannot
  be printed or saved.

* Unihtee volcano plots recover finite log-probabilities from finite Wald
  statistics when p-values underflow to zero. Points, labels and the BH
  threshold stay on the plotting scale without changing the reported table.

* `plt_hte_cate()` excludes SPSS user-defined missing subgroup values from
  both panels and subgroup estimates, including variables selected after fitting.

* Failed or non-finite HC3 covariances no longer abort unihtee projections,
  `get_hte()` spline diagnostics or calibration. The affected inference is
  unavailable with a diagnostic while valid candidates and effects remain.

* Clustered HC3 inference in unihtee projections and shared HTE diagnostics
  uses low-rank linear algebra to avoid cluster-sized dense matrices, preserving
  the existing weighted covariance and finite-cluster adjustments.

* `get_hte_unihtee()` excludes zero-weight patients from survival follow-up
  support and continuous common support, matching `get_hte()`. Unsupported
  candidates remain unavailable in the table and its dependence plot.

* `plt_hte_cate()` draws pointwise confidence intervals over waterfall bars,
  keeping both sides visible without changing their numerical values.

* `get_hte()` reuses one internal out-of-bag prediction when the backend's
  `compute.oob.predictions` cache is disabled. Summaries and diagnostics are
  unchanged, and the returned forest retains its original cache state.

* `get_hte()` computes categorical influence covariance only for levels
  meeting the existing arm and follow-up support requirements. Mixed common
  and sparse levels retain identical reported results with smaller allocations.

* `get_hte()` rejects analyses with fewer than two positive-weight clusters
  before fitting, after aligning row-level arguments with complete outcomes
  and exposures. This replaces a downstream calibration regression error.

* `get_hte()` counts only positive-weight patients for survival follow-up
  support and continuous CATE common support. Zero-weight extremes no longer
  change the curve or its heterogeneity test, or identify an unsupported horizon.

* `get_hte()` applies boundary-propensity and AIPW availability checks to
  positive-weight patients. Zero-weight boundary rows retain unavailable
  scores without blocking average effects, heterogeneity or interactions.

* `get_hte()` identifies factor groups by their integer codes, including
  explicit `NA` levels in heterogeneity and clustered interaction tests while
  keeping genuinely missing factor codes out of those groups.

* `get_hte()` excludes zero-weight patients from the subset passed to grf's
  effect estimation, correcting ATO standard errors and intervals overall and
  within subgroups. Descriptive patient counts retain all analysed rows.

* With `method = "glm"` and the default `surv = TRUE`, `get_hte_unihtee()`
  again explains that the GLM backend does not support survival before
  checking for the survival columns. Defaults are unchanged.

* `plt_hte_unihtee()` constructs bar, volcano and dependence plots from
  prepared plot data, so saving a plot no longer retains the full analysis
  data and forest through plotting environments. Layers and layout are unchanged.

* The unihtee GLM backend rejects non-estimable validation predictions even
  when their numeric values are finite, reporting the fold and model role.
  Redundant covariates remain supported when validation predictions are estimable.

* Univariate TEM-VIP projections internally center and scale continuous
  candidates to avoid numerical rank and HC3 errors from large offsets.
  Per-SD estimates and dependence plots retain their original definitions.

* `get_hte_unihtee()` checks leave-one-cluster-out support before computing
  HC3. An unsupported candidate returns `NA` with a warning, while other
  candidates remain available; its dependence plot uses the same check.

* `get_hte()` skips the dense categorical influence covariance when every
  level has fewer than four positive-weight patients and therefore cannot
  support two patients per arm. The reported estimates and diagnostics are
  unchanged, including those drawn by `plt_hte_dep()`.

* `get_hte_unihtee()` normalizes Haven labels and SPSS user-missing values
  before fitting, and rejects unsupported column storage and infinite values.
  Cross-fitting failures now identify the fold and model role; numerical
  boundary, non-finite score and exponentiation warnings leave the estimand,
  clipping defaults and formulas unchanged. Inactive backend arguments are
  rejected and the recorded seed is the one actually used.

* `get_hte_unihtee()` retains candidate levels only for binary variables.
  Continuous entries are `NULL`, reducing result size without changing the
  effect-modifier table or its plots.

* `get_hte()` rejects duplicate data column names, a missing treatment name,
  matrix/array/list columns, complex values and infinite values before fitting.
  Matrix columns previously entered the forest but were not represented
  consistently in the subsequent univariate heterogeneity test.

* `get_hte()` retains valid overall and subgroup results when one subgroup
  has fewer than two positive-weight clusters. That subgroup is reported as
  unavailable with a warning. Arm and follow-up support checks also exclude
  zero-weight patients, so an all-zero-weight subgroup returns `NA`, not NaN.

* `get_hte()` converts exactly representable `integer64` inputs through bit64
  (now in Suggests), and uses labelled columns' underlying values. SPSS
  user-defined missing values become `NA` before complete-case selection and
  forest encoding, following the same missingness policy as ordinary `NA`.

* `get_hte()` rejects existing `.cate` and `.dr_score` columns before fitting,
  so its output cannot overwrite a treatment, outcome or covariate and alter
  the subsequent heterogeneity tests.

* `get_hte_unihtee()` rejects reserved output column names before fitting,
  preventing overwritten inputs and inconsistent projection plots. Its GLM
  response columns now avoid collisions with covariates named `.w` or `.y`.

* `get_hte()` excludes zero-weight patients from the calibration regression
  and its HC3 covariance together. Retaining them in the covariance could
  underestimate the standard errors, sometimes without a warning. Average
  effects and the rows returned in `data` are unchanged.

* The `get_PSM()`, `get_PSW()`, `get_hte()`, `get_hte_tree()` and
  `get_hte_icf()` print methods end with a note naming the components,
  e.g. `# Components: data, stats, balance, and fit; see
  UtilsR::pr_tree().`, as the summary leaves the data, fits and nested
  estimates unprinted.

* The `get_bal()`, `get_hte_select()`, `get_hte_tree_stability()`,
  `get_hte_unihtee()` and `get_sens()` prints end with the same note, after
  the hint they already gave.

* `get_hte_select()`, `get_hte_tree_stability()` and `get_hte_unihtee()`
  return their lists with classes `"hte_select"`, `"hte_tree_stability"`
  and `"hte_unihtee"`, ahead of `"list"`, and print a summary instead of
  every table, plot and fitted object: the ranking metric, the selected
  variables and the top of the ranking; the replicates, the mean Jaccard
  agreement and how often each variable splits; or the design and the
  effect-modifier table with P values coloured by significance. The
  elements are unchanged.

* `get_bal()` returns its list with class `c("bal_res", "list")`, and
  printing it gives the schemes, the sample size and covariates, and one row
  a method with its largest absolute SMD and how many exceed 0.1, rows above
  0.1 highlighted, instead of the plot, the long table and the weighted data
  (1615 lines on 800 rows). The elements are unchanged.

* The print methods follow UtilsR 0.6.10 (now required): without colour, as
  in knitted documents and log files, a class label reads `<class>`, and
  long settings and notes wrap at the console width.

* Printing a `get_sens()` result uses UtilsR's print helpers: a class label
  with the method, backend and sample size, an aligned block of the settings
  (time and instrument only when given), section rules above the statistics
  and the confounding scenarios, and grey notes. Needs UtilsR 0.6.9.
  A `get_hte()` result prints the same way, with rules above the overall
  effect, the subgroups and the calibration test, and so does a
  `get_hte_icf()` result, with rules above the cross-validated loss and the
  rules table, and a `get_hte_tree()` result, with rules above the nodes
  and the rules. A `get_PSM()` result lists its matching settings
  (`replace` now always shown) above the per-method table, and a `get_PSW()`
  result its score processing and final score range above the per-estimand
  table.

* The print methods of `get_sens()`, `get_PSM()` and `get_PSW()` results
  write vectors without padding: the suggested `plt_sens()` call reads
  `lim = c(0.8, 1.05)` instead of `lim = c( 0.8, 1.05)`.

* `plt_hte_sub()`'s `label_column_list` and the `var_names` of `get_bal()`
  and `plt_hte_unihtee()` accept a name given more than once and keep its
  first label, as the `colname_map` of `RegR::get_tb_gtsummary()` does, so
  a dictionary shared across studies can be passed whole. A repeated name
  used to be an error.

* `plt_hte_sub()`'s "All patients" row now follows the subgroup rows that
  `effect` gives an estimate or an interval, unless `effect` names it as
  well. The overall AIPW estimate is the patient-weighted mean of its
  subgroups', so a difference moves by each row's share of its change; a
  ratio or odds ratio moves through the row's treated-arm mean, its
  control-arm mean kept. The standard error changes only where a replaced
  row's does. Replacing rows of two variables now needs "All patients"
  named; `"All patients" = "conf_<conf_level>"` keeps the forest's row, as
  before.

* `get_bal()` and `plt_hte_unihtee()` no longer need RegR for their default
  `var_names`, now `character()`. With RegR installed the labels of
  `RegR::name_map_seer` still apply, as before; without it the default keeps
  the column names instead of failing with "there is no package called
  'RegR'".

* `get_bal()`'s `love_args$legend_justification` now also moves the default
  legend inside the plot. It was set only as `legend.justification`, which an
  inside legend reads after `legend.justification.inside`, so that legend
  stayed anchored at its bottom-right corner.

* `plt_hte_sub()` reads more plainly and can draw a meta-analysis forest.
  - `axis_args` gathers the axis settings, with the field names of
    `RegR::plt_eff2()`: `xlim`, `xticks` (formerly the argument `ticks_at`),
    `percent` and `direction_labels`. Write
    `axis_args = list(xlim = , xticks = )` where a call passed `xlim` or
    `ticks_at`; a partial list keeps the other defaults.
  - `axis_args$percent = TRUE`, the new default, shows a difference of
    survival probabilities or risks in percentage points with one decimal,
    in the table and on the axis; `FALSE` restores three decimals. `xlim`,
    `xticks`, `effect` and `attr(p, "subgroup")` keep the scale of the
    estimates.
  - The estimate column is headed by the measure, e.g.
    `"3-year DSS difference, %"` instead of `"St(3-year) difference"`, and
    the axis names the comparison, e.g.
    `"Difference in 3-year DSS (%), NACT - no NACT"`: an exposure with
    yes / no levels is named after `cat_var`. `header_list$effect` and `xlab`
    replace either text; a `"\n"` in a header starts a header line, which
    takes a table row of its own.
  - `header_list` replaces column headers by the keys of `RegR::plt_eff2()`:
    `label`, `count`, `effect`, `p.value` and `p.interaction`. It takes over
    from `est_label`, which keeps working for one cycle with a deprecation
    warning.
  - `axis_args$direction_labels = TRUE`, the new default, writes in the header row which
    arm each side of the reference line favours (survival outcomes) or has the
    higher value (others), e.g. `"Favours no NACT"` and `"Favours NACT"`;
    `FALSE` leaves them out and two strings replace them. A pinned plot widens
    its forest column for them and for the axis title.
  - `ci_shape` takes one glyph or two, of the subgroup rows and then of "All
    patients", as `box_col` takes one colour or two: `"normal"` draws squares
    sized by inverse variance and `c("normal", "summary")` adds a summary
    diamond spanning the interval of "All patients". The defaults keep the
    blue diamonds.
  - `header_list`, `xlab` and `axis_args` come after `label_column_list`: a call
    that passed `title` or a later argument by position must name it.

* `get_hte_icf()` is faster and finds the same rules for a seed. It reads the
  voting trees straight from each forest's node vectors instead of rebuilding
  every tree through `grf::get_tree()`. With the default settings, a call on
  1600 patients took 26 s instead of 32 s. If a later grf version drops those
  internal fields, `get_hte_icf()` falls back to `grf::get_tree()`.

* `get_hte_tree()`, `get_hte_icf()`, `get_hte_select()` and
  `get_hte_unihtee()` rename `candidate_var` to `tree_var`, and so does their
  `analysis`; the old name is gone. `get_hte_tree_stability()` still refits
  results saved under the old name.

* `plt_hte_tree()` and `plt_hte_icf()` no longer carry the fit in the plot.
  Their layers kept the drawing function's environment, and with it the fit
  and its forests, so `saveRDS()` of a tree plot wrote all of it out. A tree
  of 1600 patients and 500 trees drew a 49 MB object, now 17 MB (the rest is
  ggplot2's own), which no longer grows with the forests.

* `get_hte_tree(method = "maxt")` is faster on large samples. Its bootstrap
  draws the signs of `sample()` in under half the time, so a seed grows the
  same tree; and `tree_args$n_boot` now defaults to `NULL`: 1000 draws per
  node test as before, but above 50,000 discovery patients 5e7 divided by
  their number, at least 250, with a message. At 300,000 rows the tree took
  4 s instead of 24 s. Fewer draws make the p-values coarser (at least
  1 / (`n_boot` + 1)); set `tree_args = list(n_boot = 1000)` to keep 1000.
  `analysis$tree_args` records the draws used.

* `plt_hte_sub()` gains `row_height` (default `0.3`, the previous fixed
  value): the height of one table row in inches, which a pinned plot draws
  and its height follows. `RegR::get_int()` uses it to draw a shorter
  subgroup forest.

* `get_hte_unihtee()` also returns `hte`: with `method = "grf"`, the
  `get_hte()` result its scores come from, so `plt_hte_sub()` and the other
  `get_hte()` helpers can reuse that forest without refitting it; `NULL` with
  `method = "glm"`.

* New `get_hte_pdp()`, `get_hte_ale()` and `get_hte_shp()` explain the
  forest of a `get_hte()` result without refitting the causal forest:
  partial dependence, accumulated local effects, and SHAP values. By default
  `get_hte_shp()` fits a new xgboost model that imitates the forest's CATE
  and returns that surrogate's TreeSHAP values, an approximation for the
  forest (the surrogate's held-out R^2 reported); `method = "kernel"` runs
  Kernel SHAP on the forest itself, with no new model. With `max_n = NULL` a
  conservative cost model cuts the patients to stay within `time_budget`
  (default 20 s); the cut depends on the forest and arguments only, so
  results are reproducible. `get_hte_shp()` returns a `shapviz` object. Adds
  kernelshap, shapviz and xgboost to Suggests.

* The partial dependence of `get_hte_pdp()` and of `plt_hte_dep()` (the
  `"pdp"` layer and `type = "heat"`) sets a continuous covariate to its
  quantiles at `grid_n` evenly spaced probabilities instead of evenly spaced
  values from its minimum to its maximum, which put 11 of 21 points above the
  99th percentile of a log-normal covariate, where the forest only
  extrapolates. Tied quantiles merge, so a covariate with many ties gets
  fewer than `grid_n` points. Heat-map tiles reach halfway to their
  neighbours, so the uneven grid leaves no gaps. Both functions now share one
  implementation that predicts batch by batch, so `get_hte_pdp(max_n = Inf)`
  no longer builds one job vector per patient and grid point (about 1.7 GB at
  100,000 patients and 30 covariates).

* `get_hte_pdp()`, `get_hte_ale()`, `get_hte_shp()` and the `"pdp"` layer of
  `plt_hte_dep()` weight patients with the forest's observation weights
  (`grf_args$sample.weights`, or equal cluster weights), as `get_hte()`
  weights its estimates. They averaged patients equally, so with weights
  that favoured older patients a partial dependence read 0.72 against a
  weighted 0.92. The xgboost surrogate is fitted with the weights and its
  R^2 is weighted; Kernel SHAP weights its background patients.

* `get_hte_ale()` steps an unordered factor or character covariate with 3 or
  more levels in the order of Apley & Zhu (2020) instead of its arbitrary
  level order: one-dimensional scaling of how far apart the other covariates
  lie between the levels, so each step joins similar patients. The rows of a
  categorical covariate follow that order. Numeric, logical and ordered
  covariates keep their own order.

* `get_hte_ale()` skips a level none of the explained patients has, joining
  the levels on either side, and reports it as `ale = NA`, `n = 0`. Two
  such neighbouring levels -- rare levels once `max_n` or the time budget
  cut the patients -- made every later level `NA`.

* When patients are cut, `get_hte_pdp()`, `get_hte_ale()`, `get_hte_shp()`
  (patients and Kernel SHAP background) and `plt_hte_dep()` (the `"pdp"`
  layer, the heat map and the grey points) take a simple random sample drawn
  with a fixed seed instead of evenly spaced rows, which follow any periodic
  row order: with a high-effect group on every 20th of 1981 rows (5%), 100
  evenly spaced rows were all from that group and the partial dependence
  read about 2.0 instead of 0.45. The sample has its own generator and seed
  (`get_hte_shp()` uses `seed`) and leaves the random number state alone.
  The rows used are returned in `attr(res, "analysis")$rows`, and for
  Kernel SHAP the background in `$bg_rows`.

* `get_hte_ale()` returns `ale = NA` with a message for a covariate whose
  explained patients show fewer than 2 distinct values or levels. Such a
  covariate on its own stopped with "wrong sign in 'by' argument" (for
  example `max_n = 1`, or every explained patient missing it), and beside
  others it read `ale = 0`.

* `get_hte_shp(method = "surrogate")` warns when fewer than 10 patients are
  explained: nothing is held out, so the surrogate's `r2` is `NA` and went
  unchecked without a word.

* New `get_evalue()` computes the E-value of a risk, odds or hazard ratio,
  typed in as `effect = "1.85 (1.20-2.85)"` or `est`/`lo`/`hi`, or fitted
  from `data` with `cat_var`, `adj_var` and RegR-style `surv` (Cox on
  `time`/`DSS`, or logistic on a named binary outcome). `rare` switches the
  OR/HR-to-RR conversion. The E-value comes from `EValue::evalues.RR()`,
  which keeps working when `lava` (loaded by `mets` or `dml.sensemakr`)
  breaks `EValue::evalues.OR()` and `evalues.HR()`. Adds EValue to Suggests.

* `get_PSW()`, `get_PSM()` and `get_bal()` fit propensity scores under
  syntactic stand-ins for non-syntactic column names and restore the real
  names in `fit$covs`. WeightIt 2.1.0 stopped on a name such as
  `Age (years)` and dropped hyphenated names such as `chol-level` from
  `fit$covs` while still fitting them; scores and weights are unchanged.

* `get_hte_tree_stability()` reports variable selection frequencies,
  cut-points and label-invariant patient co-grouping Jaccard agreement.
  It distinguishes fixed-score tree bootstraps from full refitting with
  repeated sample splits, records failed runs and restores the RNG.

* `get_hte_tree()` gains `reuse = NULL`: an earlier tree with identical
  data, sample split and forest settings supplies its forest fits when
  comparing tree methods or controls. Changed inputs are rejected.

* `predict.hte_tree()` assigns new patients to the original rules or
  terminal node ids using the training factor encoding and exact split
  boundaries, without refitting. Missing values and unseen levels are rejected.

* `get_hte_tree()` records its survival time grid and event compression
  in `analysis$time_grid`. It warns when at least ten positive events,
  comprising at least 10% of events up to the horizon, round to zero;
  the existing default and user-supplied grids are retained.

* `get_hte_tree()` reports control counts, follow-up support and an
  estimation status for each leaf. Its overall interaction test is now
  omitted when any leaf cannot be estimated, including in downstream plots.

* `get_hte_tree()` rejects failed logistic, Cox and non-finite node fits
  before using their scores. A failed root remains an unsplit tree;
  node-model failures are warned once and recorded in analysis metadata.

* `get_hte_tree(estimator = "tmle")` now keeps its stored overall and
  subgroup results, `plt_hte_sub()` and `plt_hte_cate()` on the same TMLE
  estimator as its node and rule tables.

* `plt_sens()` draws its native figures (the `"lm"` contour, `"tip"` and
  `"evalue"`) with `UtilsR::theme_my(base_rect_size = 1.5)`, the theme of
  `MLR::plt_bar_per()`, and gains `colors = c(main, highlight)`: the contour
  lines and critical line, or the point-estimate and confidence-limit
  curves. The DML contour takes it as the upstream `col.contour` /
  `col.thr.line`; the IV contour and `"extreme"` refuse it, as upstream fixes
  their colours. The Cox curves now default to firebrick and steelblue.

* `plt_sens()` gains `legend_position`. The tip and E-value legends now sit
  inside the panel by default -- top right for `"evalue"`; for `"tip"` the
  first corner the curves, null line and tipping-point line leave free, or
  below the panel when none is. The E-value points and the tipping point
  carry `ggrepel` labels of their values; the tipping point's replaces the
  text atop its line, which now rises from the axis only to the point, and
  the point takes the confidence-limit colour. The tip plot's curves,
  reference lines, point and label are drawn larger.
  causalR now imports ggrepel (already required through UtilsR) and needs
  ggplot2 >= 3.5.0 for inside legends.

* A `failure.times` grid in `grf_args` no longer biases survival estimates
  of `get_hte()`, `get_hte_icf()` and `plt_hte_rate()`. Patients followed
  past `time` reach grf as events at the first such follow-up, and grf
  moves every time down to the grid point at or before it: a grid with no
  point between `time` and that follow-up, such as one ending at `time`,
  counted them as deaths at `time` (effects off by up to 0.03 in
  simulations, standard errors 19% larger). That point is now added to the
  grid.

* For a survival outcome with more than 100 distinct times up to `time`,
  `get_hte_tree()` fits grf's survival and censoring curves on 100 evenly
  spaced points up to `time` plus the first follow-up past it, unless
  `grf_args` sets `failure.times`. In 100 simulated data sets the effects
  moved by at most 0.002 with the same standard errors, at a third of the
  time. With the 500 trees below, a survival tree at 20,000 patients falls
  from 37 to 10 s (`"maxt"`) and from about 30 to 5 s (ctree, rpart).

* `get_hte_tree()` grows 500 trees in each of its two forests unless
  `grf_args` sets `num.trees` (above 10,000 rows `get_hte()` still grows
  200). The forests take most of the time; at 20,000 patients a continuous
  `"maxt"` tree falls from 11 to 4 s with the same rules and leaf effects
  within 0.005. Pass `grf_args = list(num.trees = 2000)` for grf's default.

* The mob methods of `get_hte_tree()` accept `tree_args$max_cuts`, the most
  cut-points tried per split variable, as `"maxt"` does. MOB refits the node
  model at every distinct value, so its split search grew with the square
  of the rows (a Weibull AFT tree took 8 minutes at 20,000 patients). The
  default `100` makes it about linear; MOB cut-points now fall on one of 100
  evenly spaced values, so earlier mob trees can move slightly. Pass
  `tree_args = list(max_cuts = 1e6)` to try every value, as before.

* `get_hte()` and `get_hte_tree()` now default to
  `factor_encoding = "integer"`, as `get_hte_icf()` already did: a factor
  enters the forest (and the tree) as one column of level codes. Pass
  `factor_encoding = "onehot"` for the previous one-column-per-level design;
  results with multi-level factors change under the new default.

* `get_hte_tree()` gains `estimator`: `"aipw"` (default, unchanged) or
  `"tmle"`, grf's targeted maximum likelihood estimate of every node and leaf
  (`grf::average_treatment_effect(method = "TMLE")`) for continuous and binary
  outcomes. The tree itself does not change; survival outcomes stay AIPW,
  the only estimator grf's causal survival forest has.

* `get_hte_tree()` and `get_hte_icf()` accept a single known propensity in
  `grf_args` (`W.hat = 0.5`, as in a trial), which every forest then uses.
  A per-row `W.hat` is still refused, since it cannot follow the split.

* `get_hte_tree()` adds the R-learner methods `"mob_r"`, `"ctree_r"` and
  `"rpart_r"`. They split on the forest's out-of-bag residuals
  (`Y - Y.hat` and `W - W.hat`), minimising the R-loss as grf's causal
  trees and the iCF do: MOB and ctree test the score of the node's
  residual-on-residual slope, and CART grows on
  `(Y - Y.hat) / (W - W.hat)` weighted by `(W - W.hat)^2` with
  cross-validation pruning. Survival outcomes use the censoring-adjusted
  numerator and denominator of the causal survival forest. With no inverse
  propensity in the residuals, extreme propensities inflate them far less
  than the AIPW scores; leaf effects stay the doubly robust ATE differences.

* `get_hte_tree()` renames `method = "rpart"` to `"rpart_dr"` to explicitly
  distinguish CART on DR scores from `"rpart_cate"`. Update existing calls
  to the new name; the fitting and pruning behavior is unchanged.

* `get_hte_tree()` adds `"mob_aft"` and `"ctree_aft"`: Weibull AFT node
  models for positive, right-censored survival times. They test treatment
  effects on the log-time-ratio scale while retaining DR survival or RMST
  differences for leaf estimates. Node fits handle aliased adjustments and
  include the estimated log-scale in the nuisance scores.

* `get_hte_tree(method = "rpart_cate")` now fits and cross-validates a CART
  approximation of the forest's out-of-bag CATE predictions. It retains
  independent leaf effect estimation and uses the existing CART controls.

* New `get_hte_tree()` grows one subgroup tree on the AIPW scores of
  `get_hte()` (continuous, binary or survival outcomes, as `surv` selects)
  and estimates every node on the other half of the patients. `method`
  chooses the partitioning: `"maxt"` (default), a heteroskedasticity-robust
  test at every node -- the Welch t of the two sides' mean scores maximised
  over the cuts, a Rademacher multiplier bootstrap and a Westfall-Young
  min-P over the variables; `"mob_dr"`, `"ctree_dr"` (partykit on the
  scores); `"mob_cate"`, `"ctree_cate"` (the same on the forest's CATE
  predictions, the two-stage approach, for comparison); `"mob_abs"`,
  `"mob_rel"`, `"ctree_abs"`, `"ctree_rel"` (MOB and model4you-style ctree
  on the scores of a node model of the outcome -- lm, or Kaplan-Meier
  pseudo-values for survival, on the difference scale; logistic or Cox
  regression on the ratio scale -- adjusted for `adj_var` and testing the
  treatment coefficient only, both switchable in `tree_args`); `"rpart_dr"`
  (pruned by cross-validation) or `"policy"` (policytree, with the
  recommended arm per leaf). `max_depth`, `alpha` and `min_leaf` stop the
  recursion. `$tree` is a partykit `party` whose node `info` holds the split
  test and the honest effect of each node, for ggparty. rpart and
  policytree join Suggests.

* New `plt_hte_tree()` draws that tree as `plt_hte_icf()` does, with the
  p-value of each split test at the inner nodes and a policy tree's
  recommended arm at the leaves; the two share one drawing.

* `get_hte_icf()` returns the selected tree as `$tree`, a partykit `party`
  on the estimation patients (design columns, outcome, `.arm`, `.dr_score`,
  `.rule`; each leaf's `info` holds its row of `$rules`), which
  `ggparty::ggparty()` and `plot()` also draw.

* New `plt_hte_icf()` draws that tree with ggparty: the split variable at
  every inner node, the conditions of the rules on the edges (`= 1`,
  `<= 0.4647`, `!= c`) and, above each leaf, its patients and its effect
  with the 95% interval from `$rules`. `type` sets the panel beneath each
  leaf: `"effect"` (default, the effect and interval on one axis, red above
  zero and blue below), `"dr"` (box plot of the patients' AIPW scores),
  `"box"` (the outcome by arm, continuous outcomes), `"bar"` (mean or event
  share by arm with 95% intervals) or `"km"` (Kaplan-Meier curves by arm
  up to `time`, survival outcomes). partykit and ggparty join Suggests.

* New `get_hte_icf(candidate_var = )` names the only covariates the rules
  may split on: the voting forests are grown on them in place of the
  importance screening, while the outcome and propensity estimates and the
  calibration test use the union of `adj_var` and `candidate_var`. The
  default `NULL` keeps the screening.

* `get_hte_icf(depth = )` with a single value now fixes the depth: that
  depth's voted partition is reported without cross-validation or
  calibration gate, and, unless `split_frac` is given, the rules are found
  and estimated on every patient. Previously a single depth was
  cross-validated against depth 0 on half the patients. At 1,600 patients
  `depth = 2` takes 6 s instead of 23 s for `depth = 1:3`.

* `get_hte_icf()` defaults to `factor_encoding = "integer"`, as the iCF code
  codes its categorical covariates: the levels of a factor, character or
  logical covariate are numbered in level order and a split keeps
  neighbouring levels together. `"onehot"`, `get_hte()`'s default and
  previously this one's, lets any set of levels form a subgroup; pass it for
  a nominal covariate whose levels have no order. Binary covariates give the
  same rules either way.

* `get_hte_icf()` gains `style = c("causalR", "icf")`. `"icf"` sets every
  step where it departs from the iCF code back to that code: the R-loss
  judged on each tree's leaf samples, no pruning margin, the unpruned best
  tree, forests grown per depth with `min.node.size = n / 25, 45, 65, 85`
  for D2-D5, a vote on tree shape with averaged split values, the
  cross-validated MSE of `lm(Y* ~ W + G + W:G + X)` on the IPW-transformed
  outcome with depth 0 left to the gate, each depth's rules from the fold
  majority, and IPTW effects (a lasso propensity score within each subgroup)
  on the same patients (`split_frac = 1`, now allowed). Each step is also a
  `rule_args` field (`loss`, `eval`, `penalty`, `prune`, `vote`, `grow`,
  `cv_loss`, `cv_zero`, `cv_rules`, `estimate`, and `screen = "icf"`), so
  one can be switched on its own. The folds still grow their forests on
  their training folds only, where the iCF code grows them on every patient.
  Needs a binary or continuous outcome; glmnet joins Suggests. The default
  results are unchanged.

* `get_hte_icf()` counts a partition split on X1 first and the same
  partition split on X3 first as one vote, as its help page said; they were
  counted apart.

* New `plt_hte_unihtee()` draws a `get_hte_unihtee()` screen for one
  measure: `type = "bar"` (default) the signed estimates with their
  intervals, `"volcano"` estimate against -log10(p) with the BH-significant
  candidates labelled, and `"dep"` one panel per candidate with the
  projection behind its row -- the line whose slope times `sd` is the
  estimate, or the two level means of a binary candidate -- beside a natural
  spline of the same pseudo-outcome that shows what the slope leaves out
  (a U-shaped modifier has a flat line and a curved spline). Works for both
  `method`s, every measure (ratio and OR on a log axis) and survival
  outcomes, with no forest refitted. `get_hte_unihtee()` and the plot share
  one projection, so every drawn line matches its table row.
  `dr_args$bins` (default `0`, off) adds quantile-bin means of the
  pseudo-outcome as a second shape check, `axis_arg = list(share_y =
  "none")` gives each panel its own y range, as in `plt_hte_dep()`, and
  `var_names` relabels the candidates as in `get_bal()` (default
  `RegR::name_map_seer`).

* New `get_hte_unihtee()` screens candidate effect modifiers with the
  treatment effect modifier variable importance parameter (TEM-VIP) of
  Boileau et al. (2025), the estimand of the `unihtee` package, written
  without depending on it: the least-squares slope of cross-fitted AIPW
  pseudo-outcomes on each candidate alone, per SD for a continuous
  candidate and as a level difference for a binary one, with HC3 intervals
  and Benjamini-Hochberg `p.adj`. The scores come from the `get_hte()`
  causal forest (`method = "grf"`, also for survival outcomes; a row equals
  `grf::best_linear_projection()`) or from a logistic propensity model and
  per-arm outcome GLMs with 5-fold cross-fitting (`method = "glm"`, no
  forest). `measure = c("diff", "ratio", "OR")` projects the difference,
  log ratio or log odds ratio. In simulations the glm route covered at
  0.94-0.97 on all three scales and rejected 4.5% of null candidates at
  p < 0.05. Returns `list(vip, data)`.

* New `get_hte_icf()` finds subgroup rules such as `X1 = 1 & X3 = 0`
  without naming them in advance, after the iterative causal forest (iCF)
  of Wang et al. (2024), written from the paper since the iCF code carries
  no licence. Half the patients (`split_frac`) discover the rules: forests
  grown on the covariates `get_hte()` ranks at or above mean importance,
  each tree cut at every candidate `depth` (default `1:3`), pruned and
  judged on the patients it did not choose its splits on by the squared
  error of the AIPW scores, each forest voting with its best tree, and the
  depth chosen by cross-validation with depth 0 ("no subgroups") among the
  candidates. As in the paper, subgroups are only reported when the
  forest's calibration test gives p <= 0.1 (`rule_args$gate`). The other
  half estimates every rule's doubly robust effect through `get_hte()`, so
  `plt_hte_sub(res$est, sub_var = ".rule")` draws them. Continuous, binary
  and survival outcomes work. In simulations the X1 x X3 partition was
  found in 12 of 12 data sets with no spurious split and no subgroups were
  reported in 12 of 12 without heterogeneity; the default 20 forests x 200
  trees x 5 folds took 49 s at 5,000 patients. Returns
  `list(rules, cv, vote, importance, est)`.

* `get_bal(methods = )` accepts a list that mixes named scheme
  specifications with unnamed shorthands, e.g.
  ``list(`PSM 1:2` = list(design = "matching", ratio = 2), "ATE", "ATO")``;
  each shorthand keeps its usual legend label.

* `plt_hte_sub()` heads the effect column with the effect alone, e.g.
  `Risk difference` instead of `Risk difference (95% CI)`, so the plot no
  longer states `conf_level`.

* For a survival probability, `get_hte()` passes patients followed beyond
  `time` to grf as events just after it, as grf itself does for RMST. The
  estimand is unchanged, but with rare events grf's nuisance survival forest
  could not split at all -- one leaf holding every patient -- which was slow
  and ignored the covariates: at 130,923 patients with 1,043 events, 41 s
  instead of 236 s, with a CATE correlated 0.82 across seeds instead of
  0.44. In 200 simulated data sets each with 1.5% and 24% events, bias,
  standard errors and 95% coverage did not change. Survival estimates
  change numerically. `plt_hte_rate()` refits the same way, and its new
  `max_n` (default `10000`, after `train_frac`) sets the most patients the
  forest CATE is learnt and evaluated on; `Inf` uses every patient, which
  rare events need.

* Large samples run faster. `get_hte()` grows 200 trees instead of grf's
  2000 when more than 10,000 rows are analysed and `grf_args` sets no
  `num.trees`, with a message: at 100,000 survival rows 13 s instead of
  83 s, the ATE unchanged. Above 10,000 patients `plt_hte_rate()` learns and
  evaluates the forest CATE on a random 10,000 of them (whole clusters) with
  500 trees, with a message: 2 s instead of a minute at 100,000, at the
  cost of power, as the test rests on about 5,000 held-out patients.
  `plt_hte_dep()` draws at most 2000 evenly spaced patients in the `"cate"`
  layer; its loess line, still fitted to every patient, skips loess's exact
  O(n^2) trace, which `se = FALSE` never used, so the line is unchanged:
  2 s instead of 122 s at 100,000 patients.

* New `get_bal()` draws the covariate balance of several propensity score
  schemes on one love plot, styled like `RegR::get_ps()`. `methods` takes
  shorthands (`"PSM"`, `"ATE"`, `"ATT"`, `"ATC"`, `"ATO"`, `"ATM"`, `"EW"`)
  or a named list of up to 14 schemes, each `design = "matching"` or
  `"weighting"` plus `get_PSM()` / `get_PSW()` arguments under their own
  names. Every scheme is standardised by the unadjusted pooled SD
  (`cobalt::bal.tab()`), the same denominator halfmoon gives `plt_PSM()` /
  `plt_PSW()` except for its variance over n rather than n - 1. `cat_smd`
  sets how a factor with three or more levels is summarised: `"overall"`
  (default) gives one unsigned Yang & Dalton (2012) row, the number
  `gtsummary::add_difference()` reports; `"level"` one row per level, as
  cobalt does. `tbl = TRUE` adds `$tbl`, a gtsummary `tbl_merge` with one
  spanner per sample (both arms, gtsummary's own SMD, p-value; schemes
  through `tbl_svysummary()`); gtsummary and survey join Suggests. Two save
  lists, in place of the usual `save`: `save_plt` (`filename`, `width`,
  `height`) writes the plot through `RegR::save_plt()`, and `save_tbl`
  (`path`, `title`, `note`, ...) writes the table through `RegR::save_tb()`,
  building it even when `tbl = FALSE`. Returns
  `list(plt, balance, data)`, plus `tbl`; cobalt, already a
  WeightIt dependency, joins Imports. Plot settings live in `love_args`
  (`threshold`, `colors`, `shapes`, `size`, `line`, `var_order`,
  `base_size`, `ref_color`, `legend_position`, `legend_justification`).
  `var_names`, default `RegR::name_map_seer` with your labels merged in
  first, relabels the plot and `$tbl` but not `$balance`; two covariates
  under one label are an error, as they would share a plot row, and so is
  a scheme labelled `"Un"`, cobalt's name for the unadjusted column.
  Weighting schemes that differ only in `estimand` are fitted in one
  `get_PSW()` call, the default six in one instead of six. `cores`
  (default `NULL`, automatic) builds the `$tbl` tables in parallel, forked
  on Linux and WSL and on a PSOCK cluster on Windows: at 20,000 rows under
  WSL `get_bal(tbl = TRUE)` takes 15 s instead of 49 s, the table
  unchanged. `parallel` joins Imports.

* `get_hte_select()` with `sel_metric` now selects only a step whose training
  scores are nonconstant and which strictly beats a constant-effect baseline
  (0 for AUTOC/QINI/score SD/IQR; the best constant effect on the evaluation
  split for R-loss/DR-loss). Without such a step `selected` is `character(0)`,
  `analysis$best_step` is 0 and the combined plot omits the red optimum.
  Previously constant-effect data still selected the first candidate, so the
  result depended on candidate order. `analysis$sel_baseline` reports the
  reference; default `sel_metric = NULL` and manual `n_select` are unchanged.

* `get_hte_select()` reuses the top single-variable fit as forward step 1
  instead of refitting it, reducing model fits from 2p to 2p - 1. Results are
  unchanged; that fit's warnings are still recorded for both stages.

* `get_hte_select()` deals PS-route LASSO folds within treatment-arm by
  event (survival) or outcome-class (binary) strata, and stops before fitting
  when any training fold would lack an arm, events or an outcome class.
  Sparse events previously could share one fold, failing binary fits and
  silently returning empty Cox models. Fold IDs therefore differ from earlier
  versions for the same seed.

* `get_hte_select()` renames `rank_metric` to `imp_metric` (variable importance)
  and `select_metric` to `sel_metric` (variable selection), including the
  corresponding `analysis` fields. Defaults and calculations are unchanged;
  callers using the old argument names must update them.
* `get_hte_select()` adds independent `imp_metric` and `sel_metric`
  controls, benefit-score IQR, held-out AUTOC/QINI, and continuous-outcome
  R-loss/DR-loss. `eval_args` controls a fixed training/evaluation split and
  a shared GRF evaluator; matched pairs stay together. Selection minimizes
  losses and maximizes other metrics, with manual `n_select` taking precedence.
  All plots follow the chosen metrics; defaults retain manual SD screening.
* `get_hte_select()` adds signed `score_mean` and `plots$combined`, aligning
  ranked SD bars with cumulative mean scores on a separate top axis. Red marks
  the first mean-score maximum without automatically selecting variables;
  a different `n_select` is marked separately. The example has 40 candidates.
* `get_hte_select()` ranks candidates by personalized benefit-score SD and
  returns the full fixed-order accumulation path for survival, continuous and
  binary outcomes, with existing 1:1 matching or fixed propensity scores.
* `plt_hte_dep()` rejects unused heat-map `ylim` and invalid non-integer or
  non-finite grid sizes and spline degrees; `max_n = Inf` remains supported.
* `plt_hte_cate(overall = FALSE)` skips unused arm-score calculations when no
  subgroup is requested, including when individual CATE intervals are drawn.
* PDP and heat-map predictions use bounded matrix batches instead of expanding
  the entire grid-by-patient matrix in memory, retaining the same estimates.
* GATES groups, population shares and mean CATE use the forest's analysis
  weights, matching TOC/Qini; zero-weight observations are excluded.
* GATES top-bottom contrasts include covariance from shared clusters in
  their standard errors, confidence intervals and p-values.
* `plt_hte_rate()` separates whole clusters when learning a CATE ranking,
  requiring at least two clusters in both training and evaluation samples.
* `plt_hte_sub()` rejects relative effects for weighted or clustered forests,
  matching the restrictions of `get_hte()`.
* `get_hte()` skips unused spline prediction grids when assembling importance
  tests; `plt_hte_dep()` still constructs the full curves on demand.
* `get_hte()` accepts single-level factor, character and logical covariates
  after complete-case filtering, retaining their missing values in the design.
* `get_hte()` subgroup `cate_mean` combines target-population weights with
  sample weights or equal cluster weights, matching the analysis population.
* `get_hte(estimand = "ATO")` accepts boundary propensities without losing
  valid overlap estimates; unavailable ordinary AIPW diagnostics are marked NA.
* `get_hte()` retains average effects when spline or calibration diagnostics
  are degenerate, returning unavailable diagnostics with a warning.
* `get_hte()` and `plt_hte_sub()` account for shared clusters when testing
  differences between subgroup effects, retaining grf's marginal variances.
* `get_hte()` and `plt_hte_dep()` now use the forest's observation weights
  and clusters for covariate heterogeneity tests and doubly robust curves.
