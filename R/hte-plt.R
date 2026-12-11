# =============================================================================
# hte-plt.R -- plots for get_hte()
# =============================================================================
#
# Architecture:
#
#   L1  plt_hte_dep()     one panel per covariate ("dep") or a two-covariate
#                         partial-dependence heat map ("heat")
#   L1  plt_hte_sub()     subgroup forest plot (forestplot, wrapped as a ggplot)
#                         of the doubly robust subgroup ATEs, recomputed with
#                         .hte_subgroup()
#   L1  plt_hte_cate()    waterfall / density of the per-patient CATE by
#                         subgroup, with the doubly robust ATE lines
#   L2  .hte_pdp()        forest CATE averaged with covariates set to grid values
#   L2  .hte_beyond()     survival patients followed past `time`
#   L2  .hte_cate_label() axis label of the CATE
#   L2  .hte_arm_names()  display names of the two arms, treated first
#   L2  .hte_minus()      minus sign for the negative numbers drawn
#   L2  .hte_sub_data()   normalises labelled subgroup columns for both plots
#   L2  .hte_sub_var()    `sub_var` checks of plt_hte_sub() and plt_hte_cate()
#   L2  .hte_muffle_ps()  silences grf's overlap warning in recomputed estimates
#
# The doubly robust layer comes from .hte_dr_var() in hte-get.R, so the p_het
# in the strips is the one in get_hte()$importance at the default spline df.
#
# The ggplots here and in hte-rate.R take UtilsR::theme_my(base_rect_size =
# 1.5), the theme of MLR::plt_bar_per(). theme_my() reads its colours from
# ggprism, which UtilsR only suggests, so causalR imports both.
# =============================================================================


# ---- L2 partial dependence -------------------------------------------------

# Partial dependence as in StratifiedMedicine::plot_dependence(): every
# analysed row -- or a fixed-seed random sample of `max_n` of them, so the
# result does not depend on the random seed -- gets the covariates in `vars` set to
# each grid combination, and the forest's CATE is averaged. The grid and the
# averaging are those of get_hte_pdp() (.hte_pdp_grid(), .hte_pdp_mean() in
# hte-explain.R), so the two agree at the same patients.
#' @keywords internal
#' @noRd
.hte_pdp <- function(x, vars, grid_n, max_n) {
  .hte_need_trees(x, "plt_hte_dep() with display = \"pdp\" or type = \"heat\"")
  d    <- x$data
  rows <- .hte_explain_rows(nrow(x$fit$X.orig), max_n)
  grid <- lapply(stats::setNames(vars, vars), function(v)
    .hte_pdp_grid(x, v, grid_n))
  combo <- expand.grid(grid, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  combo$estimate <- .hte_pdp_mean(
    x, rows, lapply(vars, function(v) rep(v, nrow(combo))),
    lapply(vars, function(v)
      if (is.numeric(d[[v]])) combo[[v]] else match(combo[[v]], grid[[v]])))

  for (v in vars)
    if (!.hte_is_num(d[[v]]))
      combo[[v]] <- factor(as.character(combo[[v]]),
                           levels = as.character(grid[[v]]))
  attr(combo, "n_rows") <- length(rows)
  combo
}

# Survival patients followed past `time`, flagged by the rule get_hte()
# applies -- beyond `time` for S(t), up to it for RMST -- from the original
# times in `$data`, since grf keeps only the times cut at the horizon. `NULL`
# for other outcomes.
#' @keywords internal
#' @noRd
.hte_beyond <- function(x) {
  a <- attr(x, "analysis")
  if (!identical(a$outcome_type, "survival")) return(NULL)
  y <- x$data[[a$outcome[1L]]]
  if (identical(a$target, "RMST")) y >= a$time else y > a$time
}

# Names for the forest plot's effect column and axis on each outcome scale.
#' @keywords internal
#' @noRd
.hte_sub_labels <- function(a, measure, percent, ci_label) {
  scale <- if (identical(a$outcome_type, "survival")) {
    if (identical(a$target, "RMST")) "RMST" else "S"
  } else {
    a$outcome_type
  }
  pct <- percent && measure == "diff" && scale %in% c("S", "binary")
  name <- switch(measure,
    diff  = switch(scale, S = sprintf("%s-year DSS difference", format(a$time / 12)),
                   RMST = sprintf("RMST(%s) difference", format(a$time)),
                   binary = "Risk difference", continuous = "Mean difference"),
    ratio = switch(scale, S = "Event risk ratio", RMST = "RMST ratio",
                   binary = "Risk ratio", continuous = "Ratio of means"),
    OR    = switch(scale, S = "Event odds ratio", binary = "Odds ratio"))
  header_name <- if (measure == "OR" && scale == "binary") "OR" else name
  list(scale = scale, percent = pct, name = name,
       header = sprintf("%s%s %s", header_name, if (pct) ", %" else "", ci_label))
}

# Axis label of the CATE, on the "diff" scale of get_hte(); `percent` names
# the percentage points of a difference of probabilities. The arms are joined
# by the minus sign (U+2212), as the forest plot's axis title joins them.
#' @keywords internal
#' @noRd
.hte_cate_label <- function(x, percent = FALSE) {
  a    <- attr(x, "analysis")
  ref  <- setdiff(levels(factor(x$data[[a$cat_var]])), a$treated)[1L]
  what <- switch(a$outcome_type,
                 survival   = sprintf("%s(%s)",
                                      if (identical(a$target, "RMST")) "RMST" else "S",
                                      format(a$time)),
                 binary     = "risk",
                 continuous = "mean")
  if (percent) what <- paste(what, "difference (%),")
  arms <- .hte_arm_names(a$cat_var, a$treated, ref)
  # Long arm names go on a second line, as in plt_hte_sub(): on one line the
  # y title of the save_hte() waterfall ran past its panel and under the tag
  # (2026-12-04, paper-pac PTC distant metastasis paper 9). The unit takes as
  # much of the line. Count the whole line, not the arms alone: "CATE: S(36)
  # difference (%), CT - no CT" (38 characters, arms of 7) stayed on one line
  # and ran past the panel too (2026-12-08, paper-pac appendix papers 9, 14).
  one <- sprintf("CATE: %s %s \u2212 %s", what, arms[1L], arms[2L])
  sprintf("CATE: %s%s%s \u2212 %s", what,
          if (nchar(one) > 28L) "\n" else " ", arms[1L], arms[2L])
}

# Names of the two arms, treated first. An exposure whose levels read
# yes / no, in either order, is named after its column ("PORT" and
# "no PORT"); other levels name the arms themselves.
#' @keywords internal
#' @noRd
.hte_arm_names <- function(cat_var, treated, ref) {
  yn  <- tolower(c(treated, ref))
  yes <- c("yes", "1", "true")
  no  <- c("no", "0", "false")
  if (yn[1L] %in% yes && yn[2L] %in% no) {
    c(cat_var, paste("no", cat_var))
  } else if (yn[1L] %in% no && yn[2L] %in% yes) {
    c(paste("no", cat_var), cat_var)
  } else {
    c(treated, ref)
  }
}

# Numbers drawn on the plots take the minus sign (U+2212) instead of the
# hyphen R prints, as the manuscripts' tables write them (author,
# 2026-12-05, paper-pac HTC distant metastasis papers 4, 7 and 8). Only a
# hyphen that starts a number changes, so "A - B" in a title stays. A number
# that rounds to zero takes no sign: "-0.0" read as a negative estimate
# (paper-pac PTC distant metastasis paper 15, White -0.2 (-0.3, -0.0),
# 2026-12-06).
#' @keywords internal
#' @noRd
.hte_minus <- function(s) {
  s <- gsub("(^|[ (,])[-\u2212](0+(?:\\.0*)?|\\.0+)(?![0-9.])", "\\1\\2", s, perl = TRUE)
  gsub("(^|[ (,])-(?=[0-9.])", "\\1\u2212", s, perl = TRUE)
}

# Whole tick steps added to the short side of an automatic forest axis, so
# that each direction label fits a forest column `base` inches wide: a label
# needing `w[i]` inches beside the reference line `z` takes the share
# w[i] / base of the axis on its side. `ticks` carries its labels, a blank
# " " marking a range end; `xs` is the drawn range and `z` the reference line,
# both on the scale drawn (log for a log axis). Past seven labelled ticks the
# step doubles, and a side the steps leave short runs on as a blank end.
# NULL when the labels already fit or
# cannot both fit; otherwise the new ticks in order, which of them are blank,
# and the column width the labels then need.
#' @keywords internal
#' @noRd
.hte_widen_axis <- function(ticks, xs, z, log_x, w, base) {
  tr  <- if (log_x) log else identity
  inv <- if (log_x) exp else identity
  tk  <- as.numeric(ticks)
  lab <- attr(ticks, "labels")
  blank <- if (is.null(lab)) rep(FALSE, length(tk)) else lab == " "
  real <- sort(tr(tk[!blank]))
  if (length(real) < 2L || length(xs) != 2L || length(w) != 2L) return(NULL)
  a    <- w / base
  side <- c(z - xs[1L], xs[2L] - z)
  if (sum(a) >= 1 || any(side <= 0)) return(NULL)
  s <- which.min(side / sum(side) - a)
  if (side[s] / sum(side) >= a[s]) return(NULL)
  # at most as long as the other side: a label wider than half the column
  # still widens the page, over an axis no more than symmetric
  reach <- min(a[s] / (1 - a[s]), 1) * side[3L - s]
  n    <- length(real)
  step <- if (s == 1L) real[2L] - real[1L] else real[n] - real[n - 1L]
  dir  <- if (s == 1L) -1 else 1
  # steps past the outer tick on the widened side, to reach `reach`
  extend <- function(real, step) {
    edge <- if (s == 1L) min(real) else max(real)
    k <- max(1L, ceiling((reach - abs(edge - z)) / step - 1e-9))
    # a whole step past the other side's length stops one step short; a
    # blank end below carries the axis on
    if (k > 1L && abs(edge + dir * step * k - z) > side[3L - s] + 1e-9 * step)
      k <- k - 1L
    sort(c(real, edge + dir * step * seq_len(k)))
  }
  ends <- tr(tk[blank])
  # the blank end on the widened side gives way to the new one
  ends <- ends[if (s == 1L) ends > z else ends < z]
  out <- extend(real, step)
  # past seven ticks, twice the step from the reference line (-10, -5, 0, 5
  # instead of -10 to 7.5 every 2.5), then a blank end
  if (length(out) > 7L) {
    tol <- 1e-9 * step
    m <- seq(ceiling((min(real) - z) / (2 * step) - tol),
             floor((max(real) - z) / (2 * step) + tol))
    out <- if (length(m) >= 1L) extend(z + 2 * step * m, 2 * step) else out
  }
  if (length(out) <= 7L) real <- out
  outer <- if (s == 1L) min(real) else max(real)
  if (abs(outer - z) < reach - 1e-9 * step) ends <- c(ends, z + dir * reach)
  lim  <- range(c(real, ends))
  fr   <- c(z - lim[1L], lim[2L] - z) / diff(lim)
  ok   <- fr > 0.05
  list(ticks = inv(c(real, ends)),
       blank = c(rep(FALSE, length(real)), rep(TRUE, length(ends))),
       need  = if (any(ok)) max(w[ok] / fr[ok]) else 0)
}

# "est (lower, upper)" with `digits` decimals and the minus sign, an em dash
# where the estimate is missing. A cell printed with fewer than two decimals
# whose numbers repeat takes two: 0.25 (0.16, 0.35) read "0.3 (0.2, 0.3)"
# (author, 2026-12-11, paper-pac PTC distant metastasis paper 63).
#' @keywords internal
#' @noRd
.hte_ci_text <- function(e, l, h, digits) {
  cell <- function(d) {
    f <- paste0("%.", d, "f")
    sprintf(paste0(f, " (", f, ", ", f, ")"), e, l, h)
  }
  s <- cell(digits)
  if (digits < 2L) {
    f <- paste0("%.", digits, "f")
    v <- vapply(list(e, l, h), function(x) {
      out <- rep(NA_real_, length(x))
      ok <- is.finite(x)
      out[ok] <- as.numeric(sprintf(f, x[ok]))
      out
    }, numeric(length(e)))
    v <- matrix(v, ncol = 3L)
    rep2 <- v[, 1L] == v[, 2L] | v[, 1L] == v[, 3L] | v[, 2L] == v[, 3L]
    rep2 <- !is.na(rep2) & rep2
    s[rep2] <- cell(2L)[rep2]
  }
  ifelse(is.na(e), "\u2014", .hte_minus(s))
}

# The default tick labels of a continuous ggplot2 scale, with the minus sign.
#' @keywords internal
#' @noRd
.hte_minus_lab <- function(b) {
  out <- .hte_minus(format(b, trim = TRUE, justify = "left"))
  out[is.na(b)] <- NA
  out
}

# Labelled columns use their storage values and SPSS missing values become
# NA, as in get_hte(), independently of haven's methods after an RDS read.
#' @keywords internal
#' @noRd
.hte_sub_data <- function(d, sub_var, cat_var) {
  if (is.character(sub_var)) {
    for (v in intersect(setdiff(sub_var, cat_var), names(d))) {
      value <- d[[v]]
      spss <- inherits(value, "haven_labelled_spss")
      if (!inherits(value, "haven_labelled") && !spss) next
      na_values <- attr(value, "na_values", exact = TRUE)
      na_range <- attr(value, "na_range", exact = TRUE)
      attributes(value) <- NULL
      if (spss) {
        miss <- is.na(value) | value %in% na_values
        if (length(na_range) == 2L)
          miss <- miss | (value >= na_range[1L] & value <= na_range[2L])
        value[miss] <- NA
      }
      d[[v]] <- value
    }
  }
  d
}

# The `sub_var` a caller names, checked against `x$data`: categorical columns
# other than the exposure, with a note for any the forest does not condition
# on.
#' @keywords internal
#' @noRd
.hte_sub_var <- function(sub_var, d, a) {
  if (!is.character(sub_var) || anyNA(sub_var))
    stop("`sub_var` must be `NULL` or column names.", call. = FALSE)
  sub_var <- unique(setdiff(sub_var, a$cat_var))
  miss <- setdiff(sub_var, names(d))
  if (length(miss))
    stop(sprintf("`sub_var` names no column of `x$data`: %s.",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  unsupported <- sub_var[vapply(d[sub_var], function(value) {
    isS4(value) || (is.list(value) && !inherits(value, "POSIXt")) ||
      (!is.null(dim(value)) && length(value) != nrow(d))
  }, logical(1L))]
  if (length(unsupported))
    stop(sprintf("Unsupported subgroup column storage for %s; convert to categorical vectors with one value per patient first.",
                 paste0("`", unsupported, "`", collapse = ", ")), call. = FALSE)
  if (any(vapply(d[sub_var], inherits, logical(1L), "integer64")) &&
      !requireNamespace("bit64", quietly = TRUE))
    stop("Package 'bit64' is required for integer64 subgroup columns.",
         call. = FALSE)
  num <- sub_var[vapply(d[sub_var], .hte_is_num, logical(1L))]
  if (length(num))
    stop(sprintf("%s %s continuous; cut it into groups first, for example with cut().",
                 paste0("`", num, "`", collapse = ", "),
                 if (length(num) == 1L) "is" else "are"), call. = FALSE)
  outside <- setdiff(sub_var, a$covariates)
  if (length(outside))
    cli::cli_inform(c("i" = paste(
      "{.field {outside}} {?is/are} not a forest covariate: the subgroup",
      "estimates hold for a function of the covariates or a variable that",
      "is no confounder; otherwise add it with get_hte(sub_var = ).")))
  sub_var
}

# get_hte() already reported grf's overlap warning once for this forest, so
# estimates recomputed from it leave it out.
#' @keywords internal
#' @noRd
.hte_muffle_ps <- function(expr)
  withCallingHandlers(expr, warning = function(w) {
    if (startsWith(conditionMessage(w), "Estimated treatment propensities"))
      invokeRestart("muffleWarning")
  })


# ---- L1 public entry point -------------------------------------------------

#' Dependence plots for heterogeneous treatment effects
#'
#' Draws how the conditional average treatment effect (CATE) estimated by
#' [get_hte()] varies with each covariate. The layers follow
#' `StratifiedMedicine::plot_dependence()` (partial dependence and a two-way
#' heat map) and the panel layout of `MLR::plt_shp_TM()`, with a doubly robust
#' layer that carries valid confidence intervals.
#'
#' @param x An `hte_res` object from [get_hte()].
#' @param x_var Covariates to draw: `NULL` (default) for every covariate in
#'   the order of `x$importance`, a character vector of covariate names, or
#'   `"fct"` / `"num"` for only the categorical / continuous ones. A numeric
#'   covariate with more than 5 distinct values counts as continuous.
#'   `type = "heat"` needs exactly two names. A patient missing a covariate
#'   is left out of its panel.
#' @param type `"dep"` (default) draws one panel per covariate; `"heat"` draws
#'   the partial dependence of two covariates as a heat map.
#' @param display Layers of a `"dep"` panel, any of
#'   \describe{
#'     \item{`"cate"`}{The out-of-bag CATE of every patient (grey), jittered
#'       for a categorical covariate and smoothed by loess (span
#'       `cate_smooth`) for a continuous one. Above 2000 patients a random
#'       2000, drawn as `pdp_args$max_n` draws them, are shown; the loess
#'       line and the y range still use every patient. Descriptive only:
#'       forest estimates are shrunk towards the overall mean.}
#'     \item{`"dr"`}{The doubly robust estimate with pointwise confidence
#'       intervals (red): the AIPW score mean per level, or a natural spline
#'       of the AIPW scores with HC3 errors, using the forest's observation
#'       weights and clusters. The strip adds `p_het`, an unadjusted Wald
#'       test of a univariate projection on the ATE difference scale; see
#'       [get_hte()] for interpretation and multiple-testing limitations. Levels with
#'       fewer than two patients in either arm are left out, and for a
#'       survival outcome so are levels in which an arm has no patient
#'       followed beyond `time`; the spline of a continuous covariate covers
#'       only the values that patients followed beyond `time` reach in both
#'       arms. With nothing left the panel has no red layer and `p_het` is
#'       `NA`.}
#'     \item{`"pdp"`}{The partial dependence of the forest (blue): its CATE
#'       averaged over the patients, with the observation weights of the
#'       `"dr"` layer, the covariate set to each level or grid value and the
#'       other covariates as observed.}
#'   }
#'   Default `c("cate", "dr")`. Only used by `type = "dep"`.
#' @param conf_level Confidence level of the `"dr"` intervals. Default `0.95`.
#'   Only used by `type = "dep"`.
#' @param ylim `NULL` (default) or two increasing numbers giving the y range
#'   of every panel; intervals running past it are clipped. Only used by
#'   `type = "dep"`.
#' @param cate_smooth Loess span of the `"cate"` line of a continuous
#'   covariate, from `0.05` to `1`: smaller follows the patients more closely,
#'   larger is smoother. Default `0.6`. `0` leaves the line out and keeps the
#'   points. The line is dark grey beside the red `"dr"` layer and red without
#'   it. Only used by `type = "dep"`.
#' @param dr_args Named list for the `"dr"` layer, only used by `type = "dep"`:
#'   \describe{
#'     \item{`spline_df`}{Finite whole number of at least 1, default `2`.
#'       Natural-spline degrees of freedom for a continuous covariate and
#'       its `p_het`: fewer is smoother; `1` fits a straight line. At the
#'       default the `p_het` equals `get_hte()$importance`.}
#'   }
#' @param pdp_args Named list for partial dependence in the `"pdp"` layer or
#'   `type = "heat"`:
#'   \describe{
#'     \item{`grid_n`}{Finite whole number of at least 2, default `21`.
#'       Number of grid points for each continuous covariate, set at its
#'       quantiles as in [get_hte_pdp()]; tied quantiles merge, so a
#'       covariate with many ties gets fewer. Heat-map tiles reach halfway
#'       to their neighbours.}
#'     \item{`max_n`}{Positive whole number or `Inf`, default `1000`.
#'       Maximum patients averaged over, a random sample drawn with a fixed
#'       seed so the result does not depend on the random seed in use (evenly
#'       spaced rows could follow a periodic row order); `Inf` uses everyone.}
#'   }
#'   The forest predicts each grid combination for each selected patient in
#'   batches; large grids and background samples still require more work.
#' @param axis_arg Named list with `share_y`: `"all"` (default) for one y
#'   range across panels or `"none"` for a range per panel. Without `ylim` the
#'   range covers the points and estimates but not the intervals, so a level
#'   with very few patients cannot flatten every other panel. Only used by
#'   `type = "dep"`.
#' @param title Plot title, or `NULL` (default).
#' @param save `NULL` or a list with `filename`, `width` and `height`, passed
#'   to `RegR::save_plt()` for PDF output. `list()` and `NULL` skip saving; a
#'   list naming only the file is completed with this figure's pinned size.
#'   Do not include the `plot` argument; it is supplied internally.
#'
#' @section Three views of the same CATE:
#' The layers answer different questions. The `"dr"` layer estimates the mean
#' effect among patients with a given covariate value, averaging over the
#' other covariates as they occur in that group, and is the only one with
#' confidence intervals. The `"pdp"` layer shows the shape the forest has
#' learnt when only this covariate changes and the others keep their observed
#' distribution. The `"cate"` points are the forest's own per-patient
#' estimates. When covariates are correlated the three can differ.
#'
#' @return A `ggplot` for a single covariate or a heat map, otherwise a
#'   patchwork with one panel per covariate, three per row. The y axis (the
#'   fill for a heat map) is the CATE on the `"diff"` scale of [get_hte()]:
#'   the S(t) or RMST difference for a survival outcome, the risk difference
#'   for a binary one and the mean difference otherwise. The pinned size is in
#'   `attr(p, "plot_size")`. If `save` is non-empty, the same plot is also
#'   written to PDF through `RegR::save_plt()`.
#'
#' @seealso [get_hte()]; `MLR::plt_bar_per()` for `x$importance`.
#'
#' @examplesIf requireNamespace("grf", quietly = TRUE) && requireNamespace("sandwich", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)
#' \donttest{
#' set.seed(20260923)
#' n <- 600
#' d <- data.frame(age   = round(runif(n, 20, 85)),
#'                 sex   = factor(sample(c("F", "M"), n, replace = TRUE)),
#'                 stage = factor(sample(c("I", "II", "III"), n, replace = TRUE)))
#' d$z <- rbinom(n, 1, 0.5)
#' d$y <- rbinom(n, 1, plogis(-1 + 0.02 * (d$age - 50) +
#'                              d$z * (0.2 + 0.6 * (d$sex == "M"))))
#' res <- get_hte(d, cat_var = "z", adj_var = c("age", "sex", "stage"),
#'                surv = "y", grf_args = list(num.trees = 500, seed = 1),
#'                keep_trees = TRUE)   # predicting at new covariate values needs the trees
#'
#' # Every covariate, ordered by importance
#' plt_hte_dep(res)
#'
#' # One covariate with all three layers
#' plt_hte_dep(res, x_var = "age", display = c("cate", "dr", "pdp"))
#'
#' # Two-way partial dependence
#' plt_hte_dep(res, x_var = c("age", "sex"), type = "heat")
#' }
#'
#' @export
plt_hte_dep <- function(x,
                        x_var    = NULL,
                        type     = c("dep", "heat"),
                        display  = c("cate", "dr"),
                        conf_level = 0.95,
                        ylim     = NULL,
                        cate_smooth = 0.6,
                        dr_args  = list(spline_df = 2),
                        pdp_args = list(grid_n = 21, max_n = 1000),
                        axis_arg = list(share_y = "all"),
                        title    = NULL,
                        save     = list()) {

  if (!inherits(x, "hte_res"))
    stop("`x` must be an `hte_res` object from get_hte().", call. = FALSE)
  type <- match.arg(type)
  if (type == "heat") {
    used <- c(display = !missing(display), conf_level = !missing(conf_level),
              ylim = !missing(ylim),
              cate_smooth = !missing(cate_smooth), dr_args = !missing(dr_args),
              axis_arg = !missing(axis_arg))
    if (any(used))
      stop(sprintf("%s only applies to type = \"dep\"; the heat map shows the partial dependence.",
                   paste0("`", names(used)[used], "`", collapse = ", ")),
           call. = FALSE)
  }
  display  <- match.arg(display, c("cate", "dr", "pdp"), several.ok = TRUE)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("`conf_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  if (!is.numeric(cate_smooth) || length(cate_smooth) != 1L ||
      is.na(cate_smooth) ||
      !(cate_smooth == 0 || (cate_smooth >= 0.05 && cate_smooth <= 1)))
    stop("`cate_smooth` must be 0 (no line) or a loess span from 0.05 to 1.",
         call. = FALSE)
  dr_args  <- .merge_named_arg(dr_args, list(spline_df = 2), "dr_args")
  pdp_args <- .merge_named_arg(pdp_args, list(grid_n = 21, max_n = 1000),
                               "pdp_args")
  axis_arg <- .merge_named_arg(axis_arg, list(share_y = "all"), "axis_arg")
  if (!is.character(axis_arg$share_y) || length(axis_arg$share_y) != 1L ||
      !axis_arg$share_y %in% c("all", "none"))
    stop("`axis_arg$share_y` must be \"all\" or \"none\".", call. = FALSE)
  if (!is.numeric(dr_args$spline_df) || length(dr_args$spline_df) != 1L ||
      !is.finite(dr_args$spline_df) || dr_args$spline_df < 1 ||
      dr_args$spline_df != floor(dr_args$spline_df))
    stop("`dr_args$spline_df` must be a finite whole number of at least 1.",
         call. = FALSE)
  if (!is.numeric(pdp_args$grid_n) || length(pdp_args$grid_n) != 1L ||
      !is.finite(pdp_args$grid_n) || pdp_args$grid_n < 2 ||
      pdp_args$grid_n != floor(pdp_args$grid_n) ||
      !is.numeric(pdp_args$max_n) || length(pdp_args$max_n) != 1L ||
      is.na(pdp_args$max_n) || pdp_args$max_n < 1 ||
      (is.finite(pdp_args$max_n) && pdp_args$max_n != floor(pdp_args$max_n)))
    stop("`pdp_args$grid_n` must be a finite whole number of at least 2 and `pdp_args$max_n` a positive whole number or Inf.",
         call. = FALSE)
  if (!is.null(ylim) && (!is.numeric(ylim) || length(ylim) != 2L ||
                         anyNA(ylim) || ylim[1L] >= ylim[2L]))
    stop("`ylim` must be `NULL` or two increasing numbers.", call. = FALSE)
  if (!is.null(save) && !is.list(save))
    stop("`save` must be `NULL` or a list.", call. = FALSE)

  # ---- Covariates, in importance order -------------------------------------
  a        <- attr(x, "analysis")
  d        <- x$data
  vars_all <- x$importance$variable
  num      <- vapply(d[vars_all], .hte_is_num, logical(1L))
  vars <- if (is.null(x_var)) {
    vars_all
  } else if (identical(x_var, "fct")) {
    vars_all[!num]
  } else if (identical(x_var, "num")) {
    vars_all[num]
  } else {
    if (!is.character(x_var) || anyNA(x_var))
      stop("`x_var` must be `NULL`, covariate names, \"fct\" or \"num\".",
           call. = FALSE)
    miss <- setdiff(x_var, vars_all)
    if (length(miss))
      stop(sprintf("`x_var` names no covariate of `x`: %s. Covariates are %s.",
                   paste0("`", miss, "`", collapse = ", "),
                   paste0("`", vars_all, "`", collapse = ", ")), call. = FALSE)
    unique(x_var)
  }
  if (!length(vars))
    stop("No covariate of `x` matches `x_var`.", call. = FALSE)
  if (type == "heat" && length(vars) != 2L)
    stop("type = \"heat\" needs exactly two covariates in `x_var`.",
         call. = FALSE)

  if ((type == "heat" || "pdp" %in% display) &&
      !requireNamespace("grf", quietly = TRUE))
    stop("Package 'grf' is required for the partial dependence.", call. = FALSE)
  if (type == "dep" && "dr" %in% display && any(num[vars]) &&
      !requireNamespace("sandwich", quietly = TRUE))
    stop("Package 'sandwich' is required for the spline of a continuous covariate.",
         call. = FALSE)
  if (type == "dep" && length(vars) > 1L &&
      !requireNamespace("patchwork", quietly = TRUE))
    stop("Package 'patchwork' is required to combine several panels.",
         call. = FALSE)

  ylab <- .hte_cate_label(x)
  ate  <- x$stats$estimate[x$stats$estimand == "ATE" &
                             x$stats$measure == "diff"]

  # ---- Heat map -------------------------------------------------------------
  if (type == "heat") {
    pd    <- .hte_pdp(x, vars, pdp_args$grid_n, pdp_args$max_n)
    # The quantile grid of a continuous covariate is uneven, and geom_tile()
    # would give every tile the narrowest step, leaving gaps; each tile spans
    # instead halfway to its neighbours, the outer ones ending at the extreme
    # grid values, the covariate's range. A level keeps the full width of
    # its discrete position.
    tile <- function(v) {
      xv <- pd[[v]]
      if (!is.numeric(xv)) return(list(at = xv, size = 1))
      g  <- sort(unique(xv))
      if (length(g) == 1L) return(list(at = xv, size = 1))
      mid <- (g[-1L] + g[-length(g)]) / 2
      lo  <- c(g[1L], mid)
      hi  <- c(mid, g[length(g)])
      i   <- match(xv, g)
      list(at = (lo[i] + hi[i]) / 2, size = hi[i] - lo[i])
    }
    t1 <- tile(vars[1L])
    t2 <- tile(vars[2L])
    pd$x1 <- t1$at
    pd$x2 <- t2$at
    pd$w1 <- t1$size
    pd$w2 <- t2$size
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = x1, y = x2, fill = estimate,
                                          width = w1, height = w2)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(low = "navy", mid = "white",
                                    high = "firebrick", midpoint = 0,
                                    name = sub(": ", "\n", ylab, fixed = TRUE)) +
      ggplot2::labs(x = vars[1L], y = vars[2L], title = title,
                    caption = sprintf("Partial dependence of the forest CATE, averaged over %d patients",
                                      attr(pd, "n_rows"))) +
      UtilsR::theme_my(base_rect_size = 1.5) +
      # theme_my() drops legend titles, and the fill needs its own
      ggplot2::theme(legend.title = ggplot2::element_text(size = ggplot2::rel(0.8)))
    if (!is.numeric(pd$x1))
      p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30,
                                                                  hjust = 1,
                                                                  vjust = 1))
    size <- c(7, 5.5)

  # ---- One panel per covariate ---------------------------------------------
  } else {
    z     <- stats::qnorm(1 - (1 - conf_level) / 2)
    w     <- x$fit$W.orig
    beyond <- .hte_beyond(x)
    fmt_p <- function(p) if (is.na(p)) "NA" else if (p < 0.001) "< 0.001"
                         else sprintf("= %.3f", p)
    # red is the dr layer's colour, so the loess line takes it only without one
    cate_line <- if ("dr" %in% display) "grey30" else "firebrick"
    # the most cate points a panel draws; 100,000 took 13 s to render
    max_pts <- 2000L

    panel <- function(v) {
      is_n  <- num[[v]]
      lv    <- if (!is_n) levels(droplevels(as.factor(d[[v]])))
      xval  <- function(val) if (is_n) val else factor(as.character(val),
                                                       levels = lv)
      dr    <- if ("dr" %in% display) .hte_dr_var(d, v, w, z, dr_args$spline_df,
                                                  beyond, .hte_weights(x$fit),
                                                  x$fit$clusters)
      label <- if (is.null(dr)) v else sprintf("%s (p_het %s)", v, fmt_p(dr$p_het))
      yv    <- c(0, ate)

      q <- ggplot2::ggplot(data.frame(panel = label)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey75")
      if (length(ate))
        q <- q + ggplot2::geom_hline(yintercept = ate, linetype = 2)

      if ("cate" %in% display) {
        pts <- data.frame(x = xval(d[[v]]), y = d$.cate, panel = label)
        pts <- pts[!is.na(pts$x), , drop = FALSE]
        # A fixed-seed random sample is drawn, as .hte_pdp() draws patients;
        # the loess line and the y range use every patient.
        shown <- pts
        if (nrow(pts) > max_pts)
          shown <- pts[.hte_explain_rows(nrow(pts), max_pts), , drop = FALSE]
        q <- q + if (is_n) {
          list(ggplot2::geom_point(data = shown, ggplot2::aes(x = x, y = y),
                                   colour = "grey55", alpha = 0.4, size = 0.8),
               if (cate_smooth > 0)
                 # loess's exact trace, unused with se = FALSE, costs O(n^2):
                 # 27 s per panel at 100,000 patients for the same line
                 ggplot2::geom_smooth(data = pts, ggplot2::aes(x = x, y = y),
                                      method = "loess", formula = y ~ x,
                                      span = cate_smooth, se = FALSE,
                                      method.args = list(
                                        control = stats::loess.control(
                                          trace.hat = "approximate")),
                                      colour = cate_line, linewidth = 0.8))
        } else {
          ggplot2::geom_point(data = shown, ggplot2::aes(x = x, y = y),
                              position = ggplot2::position_jitter(
                                width = 0.15, height = 0, seed = 1),
                              colour = "grey55", alpha = 0.4, size = 0.8)
        }
        yv <- c(yv, pts$y)
      }

      # a covariate with no level or value left to estimate gets no dr layer
      if (!is.null(dr) && (if (is_n) nrow(dr$curve) > 0L
                           else any(!is.na(dr$levels$estimate)))) {
        if (is_n) {
          cv <- data.frame(dr$curve, panel = label)
          q <- q +
            ggplot2::geom_ribbon(data = cv, ggplot2::aes(x = x, ymin = conf.low,
                                                         ymax = conf.high),
                                 fill = "firebrick", alpha = 0.15) +
            ggplot2::geom_line(data = cv, ggplot2::aes(x = x, y = estimate),
                               colour = "firebrick", linewidth = 0.8)
          yv <- c(yv, cv$estimate)
        } else {
          ok <- !is.na(dr$levels$estimate)
          ld <- data.frame(x = xval(dr$levels$level[ok]),
                           dr$levels[ok, c("estimate", "conf.low", "conf.high")],
                           panel = label)
          q <- q + ggplot2::geom_pointrange(
            data = ld, ggplot2::aes(x = x, y = estimate, ymin = conf.low,
                                    ymax = conf.high),
            colour = "firebrick")
          yv <- c(yv, ld$estimate)
        }
      }

      if ("pdp" %in% display) {
        pd <- .hte_pdp(x, v, pdp_args$grid_n, pdp_args$max_n)
        pd <- data.frame(x = xval(pd[[v]]), estimate = pd$estimate, panel = label)
        q <- q + if (is_n) {
          ggplot2::geom_line(data = pd, ggplot2::aes(x = x, y = estimate),
                             colour = "steelblue", linewidth = 0.8,
                             linetype = "longdash")
        } else {
          ggplot2::geom_point(data = pd, ggplot2::aes(x = x, y = estimate),
                              colour = "steelblue", shape = 18, size = 3)
        }
        yv <- c(yv, pd$estimate)
      }

      q <- q + ggplot2::facet_wrap(~panel) +
        ggplot2::labs(x = v, y = ylab) +
        UtilsR::theme_my(base_rect_size = 1.5)
      if (!is_n)
        q <- q + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30,
                                                                    hjust = 1,
                                                                    vjust = 1))
      list(plot = q, yv = yv)
    }

    built <- lapply(vars, panel)
    rng <- if (!is.null(ylim)) {
      rep(list(ylim), length(built))
    } else if (axis_arg$share_y == "all") {
      rep(list(range(unlist(lapply(built, `[[`, "yv")), na.rm = TRUE)),
          length(built))
    } else {
      lapply(built, function(b) range(b$yv, na.rm = TRUE))
    }
    plots <- Map(function(b, r) b$plot + ggplot2::coord_cartesian(ylim = r),
                 built, rng)

    caption <- paste(c(
      if ("cate" %in% display) {
        if (nrow(d) > max_pts)
          sprintf("grey: out-of-bag CATE of %d of the %d patients", max_pts,
                  nrow(d))
        else "grey: out-of-bag CATE per patient"
      },
      if ("cate" %in% display && !"dr" %in% display && cate_smooth > 0 &&
          any(num[vars])) "red: its loess",
      if ("dr" %in% display)
        sprintf("red: AIPW mean or spline with %g%% CI", 100 * conf_level),
      if ("pdp" %in% display) "blue: partial dependence of the forest",
      if (length(ate)) "dashed: ATE"), collapse = "; ")
    caption <- paste0(toupper(substr(caption, 1L, 1L)), substring(caption, 2L))
    ncol <- min(3L, length(plots))
    size <- if (length(plots) == 1L) c(5, 4.2) else
      c(3.4 * ncol + 0.6, 3 * ceiling(length(plots) / ncol) + 0.8)
    # About 10 caption characters fit per inch; wrap so nothing is cut off.
    caption <- paste(strwrap(caption, width = floor(10 * size[1L])),
                     collapse = "\n")

    p <- if (length(plots) == 1L) {
      plots[[1L]] + ggplot2::labs(title = title, caption = caption)
    } else {
      patchwork::wrap_plots(plots, ncol = ncol) +
        patchwork::plot_layout(axis_titles = "collect") +
        patchwork::plot_annotation(title = title, caption = caption,
                                   theme = UtilsR::theme_my(base_rect_size = 1.5))
    }
  }

  p <- UtilsR::fmt_frame(p)
  attr(p, "plot_size") <- stats::setNames(size, c("width", "height"))
  if (!is.null(save) && length(save) > 0L) {
    if (!requireNamespace("RegR", quietly = TRUE))
      stop("Package 'RegR' is required for a non-empty `save`.", call. = FALSE)
    if (is.null(save$width))  save$width  <- size[1L]
    if (is.null(save$height)) save$height <- size[2L]
    do.call(RegR::save_plt, c(list(plot = p), save))
  }
  p
}


#' Subgroup forest plot for heterogeneous treatment effects
#'
#' Recomputes the doubly robust average treatment effect (ATE) within each
#' level of the chosen categorical variables from a [get_hte()] result and
#' draws them with \pkg{forestplot}, in the diamond style of
#' `RegR::plt_eff2()`, wrapped as a ggplot by [ggplotify::as.ggplot()] so
#' \pkg{patchwork} can combine it with other plots. The estimates come from the
#' stored forest exactly as `get_hte(sub_var = )` computes them, so nothing is
#' refitted and the subgroups can be chosen after the fact.
#'
#' @param x An `hte_res` object from [get_hte()].
#' @param sub_var Character vector of categorical columns of `x$data`, drawn
#'   in the order given; every level is one subgroup. `NULL` (default) takes
#'   every categorical covariate of the forest, in the order of `adj_var`. A
#'   numeric column with more than 5 distinct values is continuous and has to
#'   be cut into groups first. `integer64` columns require the optional bit64
#'   package and retain their exact integer labels.
#'   List, multi-column matrix and S4 columns must first be explicitly
#'   converted to categorical vectors with one value per patient.
#'   Ordinary labelled columns use their underlying values for grouping,
#'   independently of whether haven is loaded.
#'   SPSS user-defined missing values are excluded as ordinary missing values.
#'   A column the forest does not condition on is
#'   accepted with a message: its subgroup estimates hold when it is a
#'   function of the covariates (as `age_55` is of `Age`) or no confounder;
#'   otherwise add it with `get_hte(sub_var = )`.
#' @param measure One of `"diff"` (default), `"ratio"` or `"OR"`, as in
#'   [get_hte()]. `"ratio"` and `"OR"` are drawn on a log axis; `"OR"` needs
#'   an outcome probability, a binary outcome or \eqn{S(t)}.
#'   Relative effects do not support forests with sample weights or clusters.
#' @param estimand One of `"ATE"` (default), `"ATT"`, `"ATC"` or `"ATO"`, the
#'   estimand of every row, as in [get_hte()]: grf's own estimate for
#'   `"diff"`, and the arm scores tilted to the treated, the controls or the
#'   overlap population for `"ratio"` and `"OR"`. `"ATO"` keeps every patient
#'   where propensities come close to 0 or 1. A survival forest has the ATE
#'   only.
#' @param conf_level Confidence level of the intervals, not printed on the
#'   plot. Default `0.95`, whatever level `x` was computed with.
#' @param effect `NULL` (default) or rows to replace, e.g. with an estimate
#'   from a published study: a named list whose elements are named by a
#'   variable of `sub_var`, holding strings named by its levels; by a level
#'   drawn under one variable only; or by `"All patients"` for the overall
#'   row. The last two hold one string, e.g.
#'   `list(sex = c(M = "0.12 (0.05, 0.19)", F = "0.05"), III = "conf_0.9")`.
#'   A name that is a variable of `sub_var` is read as the variable.
#'   A string is one of
#'   * an interval, in any form [UtilsR::stat_ci_parse()] reads, drawn as
#'     given at `conf_level` on the scale of `measure`;
#'   * a bare estimate such as `"0.05"`, or the number `0.05`, which keeps the
#'     row's standard error;
#'   * `"conf_<level>"`, e.g. `"conf_0.9"`, which shows the row's own interval
#'     at that level.
#'
#'   Unless `effect` names `"All patients"` as well, that row follows the
#'   rows given an estimate or an interval. See Replaced rows.
#' @param overall Logical. `TRUE` (default) adds an "All patients" row with the
#'   overall effect of `estimand`.
#' @param show_n `TRUE` (default) shows the column of patients per arm,
#'   treated first, counting the cohort as [get_hte()] received it -- the
#'   numbers the baseline table and the flow diagram of the same paper report.
#'   `"analysed"` counts the rows the forest used instead, which is fewer
#'   wherever `get_hte(trim = )` kept the region of overlap; the estimates in
#'   the same row always rest on those rows, and `print()` reports how many
#'   trimming dropped. `FALSE` leaves the column out.
#' @param show_pvalue Logical. `TRUE` adds a `P` column with the p-value of
#'   every row. Default `FALSE`.
#' @param show_pinter Logical. `TRUE` adds a "P for interaction" column: for
#'   every variable, the Wald test that its subgroup effects are equal (the
#'   `p_inter` of [get_hte()]). Default `FALSE`.
#' @param name_map `NULL` (default) or a named list or character
#'   vector giving display names for the label column, keyed by the text as
#'   drawn, e.g. `c(age_55 = "Age category (year)", F = "Female",
#'   "All patients" = "Overall")`. It applies to every row: variable names,
#'   levels and "All patients". Its keys take precedence over the SEER
#'   dictionary of `RegR::plt_eff2()`, which, when \pkg{RegR} is installed,
#'   renames variable rows only (its keys are variable names, so a level `M`
#'   stays `M`). A name given more than once keeps its first label, as in
#'   the `name_map` of `RegR::get_tb_gtsummary()`, so a dictionary
#'   shared across studies can be passed whole. Only the drawing changes:
#'   `sub_var`, `effect` and `attr(p, "subgroup")` keep the original names.
#'   The map recorded by `RegR::set_paper(name_map = )` follows a map given
#'   here, the first entry for a name winning; `NULL` given ignores it.
#' @param header_list `NULL` (default) or a named list of single strings
#'   replacing column headers, keyed as in `RegR::plt_eff2()`; a header left
#'   out keeps its default. `"\n"` starts a new header line, e.g.
#'   `list(effect = "3-year DSS difference, %\n(95% CI)")`: the lines of a
#'   header are set 1.2 times its type apart whatever `row_height` is, the
#'   block centred in as few table rows as leave it the room a one-line
#'   header has in a row of 0.3 in -- one row from `row_height = 0.5` for two
#'   lines, a row per line at the default `0.3` -- and the other headers and
#'   the direction labels stand on its last line.
#'   \describe{
#'     \item{`label`}{The label column. Default `"Subgroup"`.}
#'     \item{`count`}{The patients per arm. Default `"N (<treated> /
#'       <reference>)"`, e.g. `"N (1 / 0)"`, broken after the slash when the
#'       two arm names run over 24 characters together.}
#'     \item{`effect`}{The estimate column. The default names the measure,
#'       `%` when `axis_args$percent` applies, and the interval at
#'       `conf_level`, e.g. `"3-year DSS difference, % (95% CI)"` for a
#'       survival probability at `time = 36`, `"Risk ratio (95% CI)"`, or
#'       `"OR (95% CI)"` for the odds ratio of a binary outcome, as
#'       `RegR::plt_eff2()` writes it.}
#'     \item{`p.value`}{The `P` column. Default `"P"`.}
#'     \item{`p.interaction`}{The "P for interaction" column. Default
#'       `"P for interaction"`.}
#'   }
#' @param xlab `NULL` (default) or a single string for the axis title. `NULL`
#'   names the measure and the comparison, treated arm first, e.g.
#'   `"Difference in 3-year DSS (%), NACT - no NACT"`, the arms joined by
#'   the minus sign (U+2212) rather than a hyphen. An exposure whose two
#'   levels read yes / no (`Yes`/`No`, `1`/`0`, `TRUE`/`FALSE`, in any case) is
#'   named after `cat_var`, as here, also when the treated level is the "no"
#'   one (`"no NACT - NACT"`); otherwise its levels name the arms. Arm names
#'   over 24 characters together go on a second line
#'   (`"Risk difference (%),\nBeyond strap muscles - No gross ETE"`), as do
#'   those of the count header and the direction labels, so long names do not
#'   widen the plot.
#' @param axis_args Named list of axis settings, as `axis_args` of
#'   `RegR::plt_eff2()`; the defaults are written out in the usage above. A
#'   partial list is merged over them, so only the fields given change;
#'   unknown or duplicated fields are rejected.
#'   \describe{
#'     \item{`xlim`}{`NULL` (default) or two increasing numbers giving the axis
#'       range, on the scale of the estimates and positive for `"ratio"` and
#'       `"OR"`; intervals running past it end in arrows, and the axis runs to
#'       each limit even where no tick falls on it. With `xlim` and
#'       `xticks` both `NULL` the axis is that of `RegR::plt_eff2(axis_args =
#'       list(xlim = "auto"))`: for `"ratio"` and `"OR"` ticks at the powers
#'       of two nearest the outermost values (every other one past five
#'       ticks, joined by 1.5 times them below three: intervals from 1.2 to
#'       6.0 read 1, 2, 4, 8); for `"diff"` 3-5 evenly spaced round ticks
#'       with 0 on one of them, counted as printed (in percentage points when
#'       `percent` applies). The range reaches every interval; past the outer
#'       tick a blank tick carries the axis line to its end.}
#'     \item{`xticks`}{`NULL` (default) or the axis ticks, on the scale of the
#'       estimates.}
#'     \item{`percent`}{`TRUE` (default) shows a difference of probabilities --
#'       a survival probability or a binary risk -- in percentage points with
#'       one decimal, in the table and on the axis. It changes the display
#'       only: `xlim`, `xticks`, `effect` and `attr(p, "subgroup")` stay on the
#'       scale of the estimates. It does not apply to RMST, continuous outcomes
#'       or ratios. `FALSE` shows probabilities with three decimals.}
#'     \item{`direction_labels`}{`TRUE` (default), `FALSE`, or two strings: the
#'       labels written left and right of the reference line, in the last
#'       header row of the forest column. `TRUE` writes, for a survival
#'       outcome, which arm each side favours -- right of 0 the treated arm for
#'       a difference, left of 1 for an event risk or odds ratio, right of 1 for
#'       an RMST ratio -- e.g. `"Favours no NACT"` and `"Favours NACT"`;
#'       otherwise which arm has the higher value, e.g. `"Higher with no z"` and
#'       `"Higher with z"`. The arms are named as in `xlab`; long arm names
#'       (see `xlab`) go under the words, `"Higher with\nNo gross ETE"`,
#'       when the header has two lines. A pinned plot
#'       (`fixed_size = TRUE`) widens the forest column so that both fit. With
#'       automatic ticks (`xticks` and `xlim` both `NULL`), an axis that would
#'       end at the reference line gets one more tick beyond it to make room,
#'       and where the labels would still make the column more than twice as
#'       wide as the table needs, the short side takes further tick steps, up
#'       to the length of the other side, before the column widens.}
#'   }
#' @param title Plot title, or `NULL` (default).
#' @param fixed_size Size policy. `TRUE` (default) pins the plot to the size
#'   its text needs -- rows `row_height` tall, the graph column a quarter of the
#'   width, at least 2 in and as wide as the axis title and the direction
#'   labels need -- so it draws the same on every device: a larger
#'   one only adds white space, a smaller one clips it. A single positive
#'   number pins the total width in inches instead, the graph column taking
#'   what the text leaves. `FALSE` stretches the plot over the device, or over
#'   its cell of a \pkg{patchwork} composition: that is what
#'   `plot_layout(widths = , heights = )` needs, since patchwork cannot give a
#'   pinned plot a proportional share.
#' @param row_height Height of one table row in inches, a single positive
#'   number; default `0.3`. A pinned plot (`fixed_size` not `FALSE`) draws its
#'   rows at this height and its height follows; with `fixed_size = FALSE`
#'   only the suggested height in `attr(p, "plot_size")` does. Text size is
#'   unchanged, so a value much below `0.2` crowds the rows.
#' @param ci_shape Glyph of the estimates: one value for every row, or two,
#'   of the subgroup rows and then of the "All patients" row, as `box_col`.
#'   `"diamond"` (default) or `"normal"`, a square with whiskers whose size
#'   follows the inverse variance of its estimate, relative to the most
#'   precise square drawn, as in a meta-analysis forest plot. The "All
#'   patients" row may also take `"summary"`, a meta-analysis summary diamond
#'   spanning the interval, with the whole row in bold: e.g.
#'   `c("normal", "summary")`.
#' @param box_col One or two colours: of the glyphs and intervals of the
#'   subgroup rows, then of the "All patients" row. One colour serves both.
#'   Default `"blue4"`.
#' @param ... Deprecated: `est_label`, now `header_list$effect`, keeps working
#'   for one cycle with a warning and is ignored when `header_list$effect` is
#'   given as well; `label_column_list`, the former name of `name_map`, keeps
#'   working with a warning, and `name_map` wins when both are given. Any other
#'   name is rejected as an unused argument.
#' @param save `NULL` or a list with `filename`, `width` and `height`, passed
#'   to `RegR::save_plt()` for PDF output. `list()` and `NULL` skip saving; a
#'   `width` or `height` left out is taken from `attr(p, "plot_size")`. Do not
#'   include the `plot` argument; it is supplied internally.
#'
#' @section Subgroup estimates:
#' Every row is the doubly robust estimate within the subgroup, as in
#' `get_hte()$subgroup`: [grf::average_treatment_effect()] with `subset` for
#' `"diff"`, and the arm scores averaged over the subgroup for `"ratio"` and
#' `"OR"`. For `get_hte_tree()$est`, difference estimates and the overall row
#' retain the tree's AIPW or TMLE estimator.
#' The counts are patients per arm, treated first. A level with fewer
#' than two patients in either arm -- or, for a survival outcome, no patient
#' in an arm followed beyond `time` -- has no estimate: it is drawn with a
#' dash, with a warning. For a survival probability the default effect header
#' and `xlab` read `<time / 12>-year DSS`, e.g. `10-year DSS` for
#' `time = 120`: `time` is taken in months, as in \pkg{RegR}.
#'
#' @section Replaced rows:
#' An interval string replaces the row's estimate and interval, taken as they
#' are: at `conf_level`, as a difference for `"diff"` and a ratio for
#' `"ratio"` and `"OR"`. Its standard error and `P` are backed out of the
#' interval with the normal approximation, \eqn{SE = (hi - lo) / (2 z)} with
#' \eqn{z} the normal quantile of `conf_level`, on the log scale for a ratio.
#' Only an interval can fill in a level without an estimate.
#'
#' A bare estimate keeps the row's standard error: the interval is centred on
#' the new estimate, on the log scale for a ratio, and `P` is recomputed.
#' `"conf_<level>"` keeps the estimate, the standard error and `P`, and
#' widens or narrows only that row's interval. Nothing on the plot marks such
#' a row.
#'
#' Without an entry of its own, the "All patients" row follows the rows given
#' an estimate or an interval. The overall AIPW estimate is the mean of its
#' subgroups' estimates weighted by their share of the patients (of the
#' observation weights, where the forest has them, and of the estimand
#' weights of [get_hte()] for the ATT, ATC and ATO), so a difference moves by
#' each row's share of its change. A ratio or odds ratio keeps the row's
#' control-arm mean from the forest and moves its treated-arm mean to give
#' the new value. The standard error moves by each row's change in variance
#' times the squared derivative of the overall estimate (delta method), so a
#' bare estimate leaves it as it is. A level the forest left without an
#' estimate starts from its raw arm scores. Rows of two variables would move
#' the overall row two ways: name `"All patients"` as well, where
#' `"conf_<conf_level>"`, e.g. `"conf_0.95"`, keeps the forest's row. Rows of
#' the other variables are left as they are.
#'
#' The "P for interaction" of a variable and its `cate_mean` keep the values
#' from the forest: the Wald test cannot be redone from a replaced row.
#'
#' @return A `ggplot`: the \pkg{forestplot} drawing, captured on the PDF
#'   metrics `RegR::save_plt()` writes with and wrapped by
#'   [ggplotify::as.ggplot()]. \pkg{patchwork} combines it with other plots
#'   as one plot (`p | q`, `p / q`, [patchwork::wrap_plots()]), but it is a
#'   picture of the table: themes and scales added to it do not restyle it.
#'   `attr(p, "subgroup")` holds the subgroup estimates drawn, laid out as
#'   `get_hte()$subgroup` with the rows of `effect` replaced, and
#'   `attr(p, "plot_size")` the `c(width, height)`
#'   in inches the plot is pinned to, or a suggested size with
#'   `fixed_size = FALSE`. If `save` is non-empty, the plot is also written to
#'   PDF through `RegR::save_plt()`. Negative numbers in the table and on the
#'   axis take the minus sign (U+2212) rather than a hyphen.
#'
#' @seealso [get_hte()]; [plt_hte_dep()] for how the CATE varies with a
#'   covariate.
#'
#' @examplesIf requireNamespace("grf", quietly = TRUE) && requireNamespace("forestplot", quietly = TRUE) && requireNamespace("ggplotify", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)
#' \donttest{
#' set.seed(20260923)
#' n <- 600
#' d <- data.frame(age   = round(runif(n, 20, 85)),
#'                 sex   = factor(sample(c("F", "M"), n, replace = TRUE)),
#'                 stage = factor(sample(c("I", "II", "III"), n, replace = TRUE)))
#' d$z <- rbinom(n, 1, 0.5)
#' d$y <- rbinom(n, 1, plogis(-1 + 0.02 * (d$age - 50) +
#'                              d$z * (0.2 + 0.6 * (d$sex == "M"))))
#' res <- get_hte(d, cat_var = "z", adj_var = c("age", "sex", "stage"),
#'                surv = "y", grf_args = list(num.trees = 500, seed = 1))
#'
#' # Every categorical covariate, the overall ATE on top
#' plt_hte_sub(res)
#'
#' # Chosen variables as risk ratios, with both P columns
#' plt_hte_sub(res, sub_var = c("sex", "stage"), measure = "ratio",
#'             show_pvalue = TRUE, show_pinter = TRUE)
#'
#' # A ggplot, so patchwork stacks it over the CATE density by sex
#' patchwork::wrap_plots(plt_hte_sub(res, sub_var = "sex"),
#'                       plt_hte_cate(res, sub_var = "sex", type = "density"),
#'                       ncol = 1)
#'
#' # Replace rows, e.g. with published estimates: an interval is drawn as
#' # given, a bare estimate keeps the row's SE, "conf_" re-levels the row;
#' # a level found under one variable only can go without it
#' plt_hte_sub(res, sub_var = c("sex", "stage"), show_pvalue = TRUE,
#'             effect = list(sex = c(M = "0.150 (0.050, 0.250)", F = "0.05"),
#'                           III = "conf_0.9",
#'                           "All patients" = "0.100 (0.040, 0.160)"))
#'
#' # Left out, "All patients" follows the replaced row: it moves by the
#' # share of men times the change of their estimate
#' plt_hte_sub(res, sub_var = "sex", effect = list(sex = c(M = "0.150")))
#'
#' # Meta-analysis style: squares by inverse variance, a summary diamond
#' plt_hte_sub(res, sub_var = "stage", ci_shape = c("normal", "summary"),
#'             box_col = c("blue4", "#B2182B"))
#' }
#'
#' @export
plt_hte_sub <- function(x,
                        sub_var     = NULL,
                        measure     = c("diff", "ratio", "OR"),
                        estimand    = c("ATE", "ATT", "ATC", "ATO"),
                        conf_level  = 0.95,
                        effect      = NULL,
                        overall     = TRUE,
                        show_n      = TRUE,
                        show_pvalue = FALSE,
                        show_pinter = FALSE,
                        name_map    = NULL,
                        header_list = NULL,
                        xlab        = NULL,
                        axis_args   = list(xlim = NULL, xticks = NULL,
                                           percent = TRUE,
                                           direction_labels = TRUE),
                        title       = NULL,
                        fixed_size  = TRUE,
                        row_height  = 0.3,
                        ci_shape    = "diamond",
                        box_col     = "blue4",
                        ...,
                        save        = list()) {

  if (!inherits(x, "hte_res"))
    stop("`x` must be an `hte_res` object from get_hte().", call. = FALSE)
  # `est_label` and `label_column_list` (now `name_map`) are deprecated and
  # live in `...`, out of the usage; any other name is a typo, not a silent
  # no-op
  dots <- list(...)
  bad  <- if (is.null(names(dots))) rep("", length(dots)) else names(dots)
  bad  <- c(setdiff(bad, c("est_label", "label_column_list")),
            bad[duplicated(bad)])
  if (length(bad))
    stop(sprintf("unused argument(s) in plt_hte_sub(): %s.",
                 paste(unique(ifelse(nzchar(bad), bad, "<unnamed>")),
                       collapse = ", ")),
         call. = FALSE)
  name_map_given <- !missing(name_map)
  if (!is.null(dots[["label_column_list"]])) {
    warning("`label_column_list` is deprecated in plt_hte_sub(); use `name_map` instead.",
            if (name_map_given)
              " `name_map` wins; `label_column_list` is ignored." else "",
            call. = FALSE)
    if (!name_map_given) {
      name_map <- dots[["label_column_list"]]
      name_map_given <- TRUE
    }
  }
  name_map <- .causal_name_map(name_map, name_map_given)
  measure <- match.arg(measure)
  estimand <- match.arg(estimand)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("`conf_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  if (!isTRUE(show_n) && !isFALSE(show_n) && !identical(show_n, "analysed"))
    stop("`show_n` must be TRUE, FALSE or \"analysed\".", call. = FALSE)
  flags <- list(overall = overall, show_pvalue = show_pvalue,
                show_pinter = show_pinter)
  for (nm in names(flags))
    if (!is.logical(flags[[nm]]) || length(flags[[nm]]) != 1L ||
        is.na(flags[[nm]]))
      stop(sprintf("`%s` must be TRUE or FALSE.", nm), call. = FALSE)
  log_x <- measure != "diff"
  # A repeated name keeps its first label, as RegR's colname_map does: the
  # lookup below indexes by name, which takes the first match
  if (length(name_map) &&
      (!(is.list(name_map) || is.character(name_map)) ||
       is.null(names(name_map)) || !all(nzchar(names(name_map))) ||
       !all(vapply(as.list(name_map), function(s)
         is.character(s) && length(s) == 1L && !is.na(s), logical(1L)))))
    stop("`name_map` must be `NULL` or a named list or character vector of single strings, e.g. c(age_55 = \"Age category (year)\").",
         call. = FALSE)
  axis_args <- .merge_named_arg(
    axis_args, list(xlim = NULL, xticks = NULL, percent = TRUE,
                    direction_labels = TRUE), "axis_args")
  xlim     <- axis_args$xlim
  ticks_at <- axis_args$xticks
  percent  <- axis_args$percent
  direction_labels <- axis_args$direction_labels
  if (!is.null(xlim) && (!is.numeric(xlim) || length(xlim) != 2L ||
                         anyNA(xlim) || xlim[1L] >= xlim[2L]))
    stop("`axis_args$xlim` must be `NULL` or two increasing numbers.",
         call. = FALSE)
  if (!is.null(ticks_at) && (!is.numeric(ticks_at) || !length(ticks_at) ||
                             anyNA(ticks_at)))
    stop("`axis_args$xticks` must be `NULL` or a numeric vector.", call. = FALSE)
  if (log_x && any(c(xlim, ticks_at) <= 0))
    stop("`axis_args$xlim` and `axis_args$xticks` must be positive on the log axis of \"ratio\" and \"OR\".",
         call. = FALSE)
  if (!is.logical(percent) || length(percent) != 1L || is.na(percent))
    stop("`axis_args$percent` must be TRUE or FALSE.", call. = FALSE)
  if (!(isTRUE(fixed_size) || isFALSE(fixed_size) ||
        (is.numeric(fixed_size) && length(fixed_size) == 1L &&
         is.finite(fixed_size) && fixed_size > 0)))
    stop("`fixed_size` must be TRUE, FALSE, or a single positive width in inches.",
         call. = FALSE)
  if (!is.numeric(row_height) || length(row_height) != 1L ||
      !is.finite(row_height) || row_height <= 0)
    stop("`row_height` must be a single positive height in inches.",
         call. = FALSE)
  # The header overrides of RegR::plt_eff2(), by its column keys
  heads <- .merge_named_arg(
    header_list, list(label = NULL, count = NULL, effect = NULL,
                      p.value = NULL, p.interaction = NULL), "header_list")
  if (!is.null(dots[["est_label"]])) {
    warning("`est_label` is deprecated in plt_hte_sub(); use `header_list$effect` instead.",
            if (!is.null(heads$effect))
              " `header_list$effect` wins; `est_label` is ignored." else "",
            call. = FALSE)
    if (is.null(heads$effect)) heads$effect <- dots[["est_label"]]
  }
  texts <- c(stats::setNames(heads, paste0("header_list$", names(heads))),
             list(xlab = xlab))
  for (nm in names(texts))
    if (!is.null(texts[[nm]]) && (!is.character(texts[[nm]]) ||
                                  length(texts[[nm]]) != 1L || is.na(texts[[nm]])))
      stop(sprintf("`%s` must be `NULL` or a single string.", nm), call. = FALSE)
  if (!(isTRUE(direction_labels) || isFALSE(direction_labels) ||
        (is.character(direction_labels) && length(direction_labels) == 2L &&
         !anyNA(direction_labels))))
    stop("`axis_args$direction_labels` must be TRUE, FALSE, or two strings: the left and the right label.",
         call. = FALSE)
  # One glyph for every row, or the subgroup rows' and then the overall row's
  if (!is.character(ci_shape) || !length(ci_shape) %in% 1:2 || anyNA(ci_shape) ||
      !ci_shape[1L] %in% c("diamond", "normal") ||
      !ci_shape[length(ci_shape)] %in% c("diamond", "normal", "summary"))
    stop("`ci_shape` must be \"diamond\" or \"normal\", optionally followed by the glyph of the \"All patients\" row: \"diamond\", \"normal\" or \"summary\".",
         call. = FALSE)
  overall_shape <- ci_shape[length(ci_shape)]
  ci_shape <- ci_shape[1L]
  if (!is.character(box_col) || !length(box_col) %in% 1:2 || anyNA(box_col) ||
      inherits(tryCatch(grDevices::col2rgb(box_col), error = identity), "error"))
    stop("`box_col` must be one or two colours: the subgroup rows, then the \"All patients\" row.",
         call. = FALSE)
  box_col <- rep_len(box_col, 2L)
  if (!is.null(save) && !is.list(save))
    stop("`save` must be `NULL` or a list.", call. = FALSE)
  # grf also has to be loaded for predict() on a forest read back from disk
  for (pkg in c("grf", "forestplot", "ggplotify"))
    if (!requireNamespace(pkg, quietly = TRUE))
      stop(sprintf("Package '%s' is required for plt_hte_sub().", pkg),
           call. = FALSE)

  a <- attr(x, "analysis")
  d <- .hte_sub_data(x$data, sub_var, a$cat_var)
  labels <- .hte_sub_labels(a, measure, percent,
                            sprintf("(%s%% CI)", format(100 * conf_level)))
  scale <- labels$scale
  if (measure != "diff" &&
      (length(x$fit$clusters) || !is.null(x$fit$sample.weights)))
    stop("`ratio` and `OR` do not support forests with `clusters` or `sample.weights`; use measure = \"diff\".",
         call. = FALSE)
  if (measure == "OR" && scale %in% c("RMST", "continuous"))
    stop("`measure = \"OR\"` needs an outcome probability: a binary outcome or S(t).",
         call. = FALSE)
  if (estimand != "ATE" && scale %in% c("S", "RMST"))
    stop("A causal survival forest estimates the ATE only; use estimand = \"ATE\".",
         call. = FALSE)

  # ---- Subgroup variables ---------------------------------------------------
  sub_var <- if (is.null(sub_var)) {
    a$covariates[!vapply(d[a$covariates], .hte_is_num, logical(1L))]
  } else {
    .hte_sub_var(sub_var, d, a)
  }
  if (!length(sub_var) && !overall)
    stop("Nothing to draw: `sub_var` holds no categorical variable and `overall = FALSE`.",
         call. = FALSE)

  # ---- Estimates from the stored forest -------------------------------------
  fit  <- x$fit
  s    <- .hte_arm_scores(fit)
  z    <- stats::qnorm(1 - (1 - conf_level) / 2)
  grid <- data.frame(estimand = estimand, measure = measure,
                     stringsAsFactors = FALSE)
  event_risk <- identical(a$target, "survival.probability")
  beyond     <- .hte_beyond(x)
  estimator  <- if (is.null(a$estimator)) "aipw" else a$estimator
  sub <- if (length(sub_var))
    .hte_muffle_ps(.hte_subgroup(fit, s, d, sub_var, grid, event_risk, z,
                                 beyond, estimator,
                                 complete = isTRUE(a$complete_subgroups)))
  ov  <- if (overall)
    .hte_muffle_ps(.hte_estimate(fit, s, rep(TRUE, nrow(d)), grid, event_risk,
                                 z, "Overall", beyond, estimator))

  # ---- Replaced rows ----------------------------------------------------------
  if (!is.null(effect)) {
    all_lab <- "All patients"
    if (!is.list(effect) || !length(effect) || is.null(names(effect)) ||
        !all(nzchar(names(effect))) || anyDuplicated(names(effect)))
      stop("`effect` must be `NULL` or a list with unique names, e.g. list(sex = c(M = \"0.12 (0.05, 0.19)\")).",
           call. = FALSE)
    drawn   <- c(if (overall) all_lab, sub_var)
    # A name that is no variable may be a level drawn under one variable only
    unknown <- setdiff(names(effect), c(drawn, sub$level))
    if (length(unknown))
      stop(sprintf("`effect` names no drawn row: %s. Drawn: %s.",
                   paste(unknown, collapse = ", "),
                   paste(c(if (overall) all_lab,
                           sprintf("%s (%s)", sub_var, vapply(sub_var, function(v)
                             paste(sub$level[sub$sub_var == v], collapse = ", "), ""))),
                         collapse = "; ")),
           call. = FALSE)
    # One row per replaced estimate: variable, level (NA for the overall row)
    # and string
    edits <- do.call(rbind, lapply(names(effect), function(v) {
      e  <- effect[[v]]
      s  <- unlist(e, use.names = FALSE)
      if (is.numeric(s)) s <- as.character(s)   # a number is a bare estimate
      ok <- is.character(s) && length(s) && length(s) == length(e) && !anyNA(s)
      if (!v %in% sub_var) {
        if (!ok || length(s) != 1L)
          stop(sprintf("`effect` for \"%s\" must be a single string.", v),
               call. = FALSE)
        if (v == all_lab)
          return(data.frame(var = v, level = NA_character_, ci = s))
        hits <- unique(sub$sub_var[sub$level == v])
        if (length(hits) > 1L)
          stop(sprintf("`effect`: level \"%s\" is drawn under %s; name its variable, e.g. list(%s = c(\"%s\" = ...)).",
                       v, paste(hits, collapse = ", "), hits[1L], v), call. = FALSE)
        return(data.frame(var = hits, level = v, ci = s))
      }
      lv  <- sub$level[sub$sub_var == v]
      nms <- names(e)
      if (!ok || is.null(nms) || anyDuplicated(nms))
        stop(sprintf("`effect$%s` must hold strings named by distinct levels of `%s`.",
                     v, v), call. = FALSE)
      if (!all(nms %in% lv))
        stop(sprintf("`effect$%s` names no level %s. Levels: %s.", v,
                     paste(setdiff(nms, lv), collapse = ", "),
                     paste(lv, collapse = ", ")), call. = FALSE)
      data.frame(var = v, level = nms, ci = s)
    }))
    dup <- duplicated(edits[c("var", "level")])
    if (any(dup))
      stop(sprintf("`effect` names %s twice.",
                   paste(edits$var[dup], "=", edits$level[dup], collapse = ", ")),
           call. = FALSE)
    arm <- s   # the arm scores, before `s` takes the strings
    # A string is an interval, drawn as given at conf_level; a bare estimate,
    # which keeps the row's SE; or "conf_<level>", which re-levels the row's
    # own interval. All of it is worked on the log scale for a ratio.
    tr <- if (log_x) log else identity
    bt <- if (log_x) exp else identity
    s  <- trimws(edits$ci)
    is_conf <- startsWith(s, "conf_")
    lvl <- suppressWarnings(as.numeric(sub("^conf_", "", s)))
    num <- suppressWarnings(as.numeric(gsub("[\u2212\u2013\u2014]", "-", s)))
    is_est  <- !is_conf & !is.na(num)
    keep_se <- is_conf | is_est
    canon <- suppressWarnings(UtilsR::stat_ci(s, digits = 8, sep = ", "))
    m  <- regmatches(canon, regexec("^(-?[0-9.]+) \\((-?[0-9.]+), (-?[0-9.]+)\\)$",
                                    canon))
    ci <- t(vapply(m, function(k)
      if (length(k) == 4L) as.numeric(k[-1L]) else rep(NA_real_, 3L), numeric(3L)))
    ids <- sprintf("%s (\"%s\")",
                   ifelse(is.na(edits$level), all_lab,
                          paste(edits$var, "=", edits$level)),
                   edits$ci)
    bad <- ifelse(is_conf, !(lvl > 0 & lvl < 1),
                  ifelse(is_est, !is.finite(num) | (log_x & num <= 0),
                         !(ci[, 2L] < ci[, 3L] & ci[, 1L] >= ci[, 2L] &
                             ci[, 1L] <= ci[, 3L] & (!log_x | ci[, 2L] > 0))))
    bad[is.na(bad)] <- TRUE
    if (any(bad))
      stop(sprintf("`effect` for %s: give an interval such as \"0.12 (0.05, 0.19)\" with lower < upper and the estimate between them, an estimate such as \"0.12\" or a level such as \"conf_0.9\"%s.",
                   paste(ids[bad], collapse = "; "),
                   if (log_x) ", all positive for a ratio" else ""),
           call. = FALSE)
    cur <- t(vapply(seq_len(nrow(edits)), function(k) {
      r <- if (is.na(edits$level[k])) ov
           else sub[sub$sub_var == edits$var[k] & sub$level == edits$level[k], ]
      c(r$estimate, r$std.error)
    }, numeric(2L)))
    none <- keep_se & !is.finite(cur[, 2L])
    if (any(none))
      stop(sprintf("`effect` for %s: the row has no estimate to move or re-level; give it an interval.",
                   paste(ids[none], collapse = "; ")), call. = FALSE)
    est <- ifelse(is_conf, cur[, 1L], ifelse(is_est, num, ci[, 1L]))
    se  <- ifelse(keep_se, cur[, 2L], (tr(ci[, 3L]) - tr(ci[, 2L])) / (2 * z))
    zk  <- ifelse(is_conf, stats::qnorm(1 - (1 - lvl) / 2), z)
    new <- data.frame(estimate = est, std.error = se,
                      conf.low  = ifelse(keep_se, bt(tr(est) - zk * se), ci[, 2L]),
                      conf.high = ifelse(keep_se, bt(tr(est) + zk * se), ci[, 3L]),
                      p.value = 2 * stats::pnorm(-abs(tr(est) / se)))
    for (k in seq_len(nrow(edits))) {
      if (is.na(edits$level[k])) {
        ov[names(new)] <- new[k, ]
      } else {
        j <- sub$sub_var == edits$var[k] & sub$level == edits$level[k]
        sub[j, names(new)] <- new[k, ]
      }
    }
    # Without an entry of its own, the "All patients" row follows the rows
    # given an estimate or an interval. The overall AIPW estimate averages
    # the arm scores of its subgroups, so each such row moves it by its share
    # of the patients: a difference directly, a ratio or OR through the row's
    # treated-arm mean, its control-arm mean kept. The variance moves by the
    # rows' change times the squared derivative of the overall estimate
    # (delta method). A level the forest left without an estimate starts
    # from its raw arm scores.
    move <- !is.na(edits$level) & !is_conf
    if (overall && !all_lab %in% edits$var && any(move) &&
        is.finite(ov$std.error)) {
      mv <- unique(edits$var[move])
      if (length(mv) > 1L)
        stop(sprintf("`effect` replaces rows of %s, which would move \"All patients\" two ways; give \"All patients\" as well, e.g. \"conf_%s\" to keep the forest's row.",
                     paste(mv, collapse = " and "), format(conf_level)),
             call. = FALSE)
      k  <- which(move)
      # shares of the estimand's population: tilted as .hte_estimate() does
      wt <- .hte_weights(fit) * .hte_tilt(fit, estimand)
      g1 <- arm$g1
      g0 <- arm$g0
      if (log_x && event_risk) {
        g1 <- 1 - g1
        g0 <- 1 - g0
      }
      idx <- lapply(k, function(j) as.factor(d[[edits$var[j]]]) %in% edits$level[j])
      p   <- vapply(idx, function(i) sum(wt[i]), numeric(1L)) / sum(wt)
      th1 <- tr(new$estimate[k])
      se0 <- vapply(seq_along(k), function(j) {
        if (is.finite(cur[k[j], 2L])) return(cur[k[j], 2L])
        i <- idx[[j]]
        if (!log_x)
          return(sqrt(.hte_score_summary(
            g1 - g0, list(which(i)), wt,
            if (length(fit$clusters)) fit$clusters else seq_along(wt))$vcov[1L]))
        a  <- stats::weighted.mean(g1[i], wt[i])
        b  <- stats::weighted.mean(g0[i], wt[i])
        hn <- wt[i] / mean(wt[i])
        stats::sd(if (measure == "ratio") hn * (g1[i] - a) / a - hn * (g0[i] - b) / b
                  else hn * (g1[i] - a) / (a * (1 - a)) -
                    hn * (g0[i] - b) / (b * (1 - b))) /
          sqrt(sum(i))
      }, numeric(1L))
      if (!log_x) {
        th0 <- ifelse(is.finite(cur[k, 1L]), cur[k, 1L],
                      vapply(idx, function(i) stats::weighted.mean((g1 - g0)[i], wt[i]),
                             numeric(1L)))
        th  <- ov$estimate + sum(p * (th1 - th0))
        dk  <- p
      } else {
        Ak  <- vapply(idx, function(i) stats::weighted.mean(g1[i], wt[i]), numeric(1L))
        Bk  <- vapply(idx, function(i) stats::weighted.mean(g0[i], wt[i]), numeric(1L))
        # NaN where an arm mean leaves the range of the measure, caught below
        Ak1 <- suppressWarnings(if (measure == "ratio") Bk * exp(th1)
                                else stats::plogis(stats::qlogis(Bk) + th1))
        A1  <- stats::weighted.mean(g1, wt) + sum(p * (Ak1 - Ak))
        B   <- stats::weighted.mean(g0, wt)
        th  <- suppressWarnings(if (measure == "ratio") log(A1 / B)
                                else stats::qlogis(A1) - stats::qlogis(B))
        dk  <- if (measure == "ratio") p * Ak1 / A1
               else p * Ak1 * (1 - Ak1) / (A1 * (1 - A1))
      }
      v <- ov$std.error^2 + sum(dk^2 * (new$std.error[k]^2 - se0^2))
      if (!is.finite(th) || !is.finite(v) || v <= 0)
        stop(sprintf("`effect`: \"All patients\" cannot follow %s; give it as well.",
                     paste(ids[k], collapse = "; ")), call. = FALSE)
      se <- sqrt(v)
      ov[names(new)] <- data.frame(estimate = bt(th), std.error = se,
                                   conf.low = bt(th - z * se),
                                   conf.high = bt(th + z * se),
                                   p.value = 2 * stats::pnorm(-abs(th / se)))
    }
  }

  # ---- Table ----------------------------------------------------------------
  ref <- setdiff(levels(factor(d[[a$cat_var]])), a$treated)[1L]
  t_y <- format(a$time / 12)
  # A difference of probabilities reads in percentage points
  pct <- labels$percent
  k_x <- if (pct) 100 else 1
  lab <- labels$name
  # An exposure whose levels read yes / no is named after its column
  arms <- .hte_arm_names(a$cat_var, a$treated, ref)
  # Long arm names (over 24 characters together, e.g. "Beyond strap muscles"
  # and "No gross ETE") break the default count header, axis title and
  # direction labels onto two lines: on one line they widened the forest plot
  # to 13-15 in and the save_hte() page with it (2026-12-04, paper-pac PTC
  # distant metastasis papers 5, 7 and 9).
  wrap <- sum(nchar(arms)) > 24L
  # Left and right of the reference line: the arm a survival effect favours
  # (an event risk ratio below 1 favours the treated arm), otherwise the arm
  # with the higher value
  dir_pre  <- if (scale %in% c("S", "RMST")) "Favours" else "Higher with"
  dir_arms <- if (scale == "S" && log_x) arms else rev(arms)
  dir_lab <- if (isTRUE(direction_labels)) {
    paste(dir_pre, dir_arms)
  } else if (is.character(direction_labels)) {
    direction_labels
  }
  num_d   <- if (pct) 1L else if (!log_x && scale %in% c("S", "binary")) 3L else 2L
  fmt_est <- function(e, l, h) .hte_ci_text(k_x * e, k_x * l, k_x * h, num_d)
  fmt_p <- function(p)
    ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
  fmt_n <- function(n, nt) sprintf("%d / %d", nt, n - nt)
  # The N column counts the cohort as get_hte() received it -- what the
  # baseline table and the flow diagram of the same paper report -- so a
  # reader can line the two up; `show_n = "analysed"` counts the rows the
  # forest used instead. The two differ only where get_hte(trim = ) kept the
  # region of overlap: those rows come back from `analysis$trimmed`, which
  # also lets a subgroup this call recomputes be counted on the same cohort.
  # Results fitted before `trimmed` existed fall back to the analysed counts.
  as_given <- !identical(show_n, "analysed")
  cut_d  <- if (as_given) a$trimmed else NULL
  back   <- function(v, lv) {
    if (is.null(cut_d) || !v %in% names(cut_d$data))
      return(list(n = rep(0L, length(lv)), nt = rep(0L, length(lv))))
    x <- as.character(cut_d$data[[v]])
    i <- lapply(lv, function(l) !is.na(x) & x == l)
    list(n  = vapply(i, sum, integer(1L)),
         nt = vapply(i, function(k) sum(cut_d$treated[k]), integer(1L)))
  }
  row_df <- function(label, n, est, p, p_inter, mean, lower, upper, bold)
    data.frame(label = label, n = n, est = est, p = p, p_inter = p_inter,
               mean = mean, lower = lower, upper = upper, bold = bold,
               stringsAsFactors = FALSE)

  body <- if (overall)
    row_df("All patients",
           fmt_n(if (as_given && !is.null(a$n_all)) a$n_all else nrow(d),
                 if (as_given && !is.null(a$n_treat_all)) a$n_treat_all
                 else sum(fit$W.orig)),
           fmt_est(ov$estimate, ov$conf.low, ov$conf.high), fmt_p(ov$p.value),
           "", ov$estimate, ov$conf.low, ov$conf.high, FALSE)
  for (v in sub_var) {
    r <- sub[sub$sub_var == v, ]
    add <- back(v, r$level)
    body <- rbind(body,
                  row_df(v, "", "", "", fmt_p(r$p_inter[1L]), NA, NA, NA, TRUE),
                  row_df(paste0("   ", r$level),
                         fmt_n(r$n + add$n, r$n_treat + add$nt),
                         fmt_est(r$estimate, r$conf.low, r$conf.high),
                         fmt_p(r$p.value), "", r$estimate, r$conf.low,
                         r$conf.high, FALSE))
  }
  # Display names: name_map on every row, over the SEER dictionary
  # of RegR::plt_eff2() on the variable rows only, as its keys are variable
  # names ("M" is M stage, not a level of sex)
  raw  <- trimws(body$label)
  disp <- raw
  seer <- if (requireNamespace("RegR", quietly = TRUE)) RegR:::.eff_seer_dict()
  maps <- list(seer = seer, user = as.list(name_map))
  for (k in names(maps)) {
    hit <- raw %in% names(maps[[k]]) & (k == "user" | body$bold)
    disp[hit] <- unlist(maps[[k]][raw[hit]], use.names = FALSE)
  }
  flush <- body$bold
  flush[1L] <- flush[1L] || overall   # the "All patients" row
  body$label <- ifelse(flush, disp, paste0("   ", disp))
  cols <- c("label", if (!isFALSE(show_n)) "n", "est", if (show_pvalue) "p",
            if (show_pinter) "p_inter")
  # forestplot draws every row at one height. A header with line breaks is
  # one cell, its lines 1.2 x its 11.56 pt bold type apart whatever
  # `row_height` is, in the last of the table rows it takes: as few as leave
  # it the room a one-line header has in a row of 0.3 in. set_head() below
  # centres the block in those rows, shorter headers on its last baseline.
  # The effect header names the interval on its one line, "Risk difference,
  # % (95% CI)", and the odds ratio of a binary outcome is "OR (95% CI)", as
  # the manuscripts' other forest plots write them (author, 2026-12-05,
  # paper-pac HTC distant metastasis papers 1-8).
  hd <- function(key, auto) if (is.null(heads[[key]])) auto else heads[[key]]
  head <- strsplit(c(hd("label", "Subgroup"),
                     if (!isFALSE(show_n))
                       hd("count", sprintf(if (wrap) "N (%s /\n%s)" else "N (%s / %s)",
                                           a$treated, ref)),
                     hd("effect", labels$header),
                     if (show_pvalue) hd("p.value", "P"),
                     if (show_pinter) hd("p.interaction", "P for interaction")),
                   "\n", fixed = TRUE)
  n_line   <- max(lengths(head), 1L)
  # The direction labels stand on the last header line, so they take two
  # lines only when the header has room for them
  if (isTRUE(direction_labels) && wrap && n_line >= 2L)
    dir_lab <- paste0(dir_pre, "\n", dir_arms)
  cex_bold <- 0.88 + 1 / 12
  n_hdr <- as.integer(ceiling(((n_line - 1) * 1.2 * cex_bold / 6 +
                                 min(row_height, 0.3)) / row_height - 1e-8))
  text  <- rbind(matrix("", n_hdr - 1L, length(head)),
                 vapply(head, paste, "", collapse = "\n"),
                 as.matrix(body[cols]))
  dimnames(text) <- NULL
  mean  <- c(rep(NA, n_hdr), body$mean)
  lower <- c(rep(NA, n_hdr), body$lower)
  upper <- c(rep(NA, n_hdr), body$upper)
  bold  <- c(rep(TRUE, n_hdr), body$bold)
  # The "All patients" row: its glyph, its colour, and with "summary" a
  # summary row of forestplot. Squares are sized by the inverse variance of
  # their estimate, as in a meta-analysis; diamonds keep one size.
  ov_row <- if (overall) n_hdr + 1L else 0L
  is_sum <- bold
  is_sum[ov_row] <- overall_shape == "summary"
  shape  <- rep(ci_shape, length(mean))
  shape[ov_row] <- overall_shape
  row_col <- rep(box_col[1L], length(mean))
  row_col[ov_row] <- box_col[2L]
  tr_x <- if (log_x) log else identity
  se_x <- (tr_x(upper) - tr_x(lower)) / (2 * z)
  sq   <- shape == "normal" & !is_sum & is.finite(se_x) & se_x > 0
  box_size <- rep(0.3, length(mean))
  if (any(sq))
    box_size[sq] <- 0.12 + 0.2 * sqrt(min(se_x[sq])^2 / se_x[sq]^2)
  box_size[ov_row] <- if (overall_shape == "summary") 0.45 else box_size[ov_row]
  glyph <- list(diamond = forestplot::fpDrawDiamondCI,
                normal  = forestplot::fpDrawNormalCI,
                summary = forestplot::fpDrawDiamondCI)
  fn_row <- lapply(seq_along(mean), function(i) {
    f   <- glyph[[shape[i]]]
    col <- row_col[i]
    function(lower_limit, estimate, upper_limit, size, y.offset = 0.5,
             clr.line, clr.marker, ...)
      f(lower_limit, estimate, upper_limit, size, y.offset = y.offset,
        clr.line = col, clr.marker = col, ...)
  })

  # ---- Axis -----------------------------------------------------------------
  zero <- if (log_x) 1 else 0
  # Without `xlim` and `xticks` the axis is that of RegR's forest plots
  # (plt_eff2(axis_args = list(xlim = "auto")), user 2026-11-11), so the
  # papers' forest plots read alike: on a log axis ticks at the powers of two
  # nearest the outermost values, thinned to every other one past five ticks
  # and joined by 1.5 times the powers below three (CIs of 1.47 to 5.99 read
  # 1, 2, 4, 8 instead of 1, 2, 5, 10); on a linear axis 3-5 evenly spaced
  # round ticks with the reference line on one, the fewest decimals as
  # printed. The range reaches every interval; where it runs past the outer
  # tick, a blank tick carries the axis line to its end. A reference line at
  # an end of the axis gets one more tick beyond it, for a direction label.
  ends <- NULL
  auto_axis <- is.null(ticks_at) && is.null(xlim)
  if (auto_axis) {
    v <- c(lower, upper, mean, zero)
    v <- v[is.finite(v) & (!log_x | v > 0)]
    tol <- 1e-9
    if (log_x) {
      lo <- round(log2(min(v)))
      hi <- round(log2(max(v)))
      if (hi <= lo) hi <- lo + 1
      rng <- c(min(2^lo, floor(min(v) * 100 + tol) / 100),
               max(2^hi, ceiling(max(v) - tol)))
      e <- seq(lo, hi)
      if (length(e) > 5L) {
        k <- 2L
        repeat {
          e <- seq(lo, hi)
          e <- e[e %% k == 0]
          if (length(e) <= 5L) break
          k <- k + 1L
        }
        tk <- 2^e
      } else if (length(e) < 3L) {
        e  <- seq(floor(log2(rng[1L])), ceiling(log2(rng[2L])))
        tk <- sort(c(2^e, 1.5 * 2^e))
        tk <- tk[tk >= rng[1L] - tol & tk <= rng[2L] + tol]
      } else {
        tk <- 2^e
      }
      # a whole power of two: the label beside the reference line needs that
      # room, and 0.75 below 1, 1.5, 2, 3 widened the page from 10.9 to 15 in
      # to fit it (PTC M1 paper 6, 2026-12-04)
      if (!is.null(dir_lab)) {
        if (min(tk) >= 1) tk <- c(2^floor(log2(min(tk)) - 1), tk)
        if (max(tk) <= 1) tk <- c(tk, 2^ceiling(log2(max(tk)) + 1))
      }
    } else {
      rng <- c(floor(min(v) * 100 + tol) / 100,
               ceiling(max(v) * 100 - tol) / 100) + 0
      if (!(diff(rng) > 0)) rng <- range(pretty(c(v, zero)))
      decimals <- function(x) {
        s <- format(k_x * x, scientific = FALSE, trim = TRUE, digits = 15)
        max(nchar(sub("0+$", "", sub("^[^.]*\\.?", "", s))))
      }
      tk <- NULL
      key_best <- NULL
      for (step in c(1000, 500, 250, 200, 100, 50, 25, 20, 10, 5, 2.5, 2, 1,
                     0.5, 0.25, 0.2, 0.1, 0.05, 0.025, 0.02, 0.01, 0.005,
                     0.0025, 0.002, 0.001, 5e-04, 2.5e-04, 2e-04, 1e-04)) {
        from <- ceiling(rng[1L] / step - tol) * step
        to   <- floor(rng[2L] / step + tol) * step
        if (from > to + tol) next
        cand <- round(seq(from, to, by = step), 10L) + 0
        if (length(cand) < 3L || length(cand) > 5L) next
        # the reference line on a tick, then at most one decimal as printed,
        # then the fewest ticks
        key <- c(!any(abs(cand - zero) < tol),
                 max(decimals(cand) - 1L, 0L), length(cand))
        d <- if (is.null(key_best)) 1L else which(key != key_best)
        if (is.null(key_best) || (length(d) && key[d[1L]] < key_best[d[1L]])) {
          tk <- cand
          key_best <- key
        }
      }
      if (is.null(tk)) tk <- pretty(rng, n = 4)
      if (!is.null(dir_lab) && length(tk) > 1L) {
        step <- tk[2L] - tk[1L]
        if (min(tk) >= 0) tk <- c(min(tk) - step, tk)
        if (max(tk) <= 0) tk <- c(tk, max(tk) + step)
      }
    }
    ticks_at <- tk
    rng <- range(c(rng, tk))
    ends <- c(if (rng[1L] < min(tk) - tol) rng[1L],
              if (rng[2L] > max(tk) + tol) rng[2L])
  } else if (is.null(ticks_at)) {
    rng <- xlim
    ticks_at <- if (log_x) {
      cand <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
      tk <- cand[cand >= max(c(cand[cand <= rng[1L]], cand[1L])) &
                   cand <= min(c(cand[cand >= rng[2L]], cand[length(cand)]))]
      # 1-2-5 steps crowd a wide range: thin to 1-5 steps, then to powers of
      # 10, always keeping the two outer ticks
      for (drop in list(c(0.02, 0.2, 2, 20), c(0.05, 0.5, 5, 50)))
        if (length(tk) > 7L)
          tk <- tk[!tk %in% drop | seq_along(tk) %in% c(1L, length(tk))]
      # one more tick where the axis would end at 1, for a direction label
      if (!is.null(dir_lab) && is.null(xlim)) {
        below <- cand[cand < min(tk)]
        above <- cand[cand > max(tk)]
        if (min(tk) >= 1 && length(below)) tk <- c(max(below), tk)
        if (max(tk) <= 1 && length(above)) tk <- c(tk, min(above))
      }
      tk
    } else {
      tk <- pretty(rng, n = 4)
      # one more tick where the axis would end at 0, for a direction label
      if (!is.null(dir_lab) && is.null(xlim) && length(tk) > 1L) {
        step <- tk[2L] - tk[1L]
        if (min(tk) >= 0) tk <- c(min(tk) - step, tk)
        if (max(tk) <= 0) tk <- c(tk, max(tk) + step)
      }
      tk
    }
    if (!is.null(xlim)) {
      # pretty() builds ticks by multiplication, so 3 * 0.1 lands a hair past
      # a limit of 0.3: keep ticks within rounding of either end, set on it
      tol <- sqrt(.Machine$double.eps) * diff(xlim)
      ticks_at <- ticks_at[ticks_at >= xlim[1L] - tol & ticks_at <= xlim[2L] + tol]
      ticks_at <- pmin(pmax(ticks_at, xlim[1L]), xlim[2L])
      if (length(ticks_at) < 2L) ticks_at <- xlim
    }
  }
  # forestplot ends the axis at the outer ticks, so a given limit between
  # ticks was cut off: xlim = c(-0.04, 0.10) drew 0 to 10% under ticks every
  # 5% (paper-pac PTC distant metastasis paper 65, 2026-12-10). A blank tick
  # carries the axis to each such limit, as it does to the automatic range.
  if (!is.null(xlim)) {
    tol <- sqrt(.Machine$double.eps) * diff(xlim)
    ends <- c(if (xlim[1L] < min(ticks_at) - tol) xlim[1L],
              if (xlim[2L] > max(ticks_at) + tol) xlim[2L])
  }
  # A given `xlim` narrower than the data clips those intervals and forestplot
  # draws the clip without saying so, while `xlim = NULL` takes the range from
  # the data -- so only an explicit limit can hide a bound (paper-pac pac/TRT
  # 2026-11-17: a 183-patient subgroup reached +24.2% on a +-20% axis, and only
  # a read of the PDF text layer caught it).
  if (!is.null(xlim)) {
    out_of <- which(!is.na(lower) & !is.na(upper) &
                      (lower < xlim[1L] | upper > xlim[2L]))
    if (length(out_of)) {
      rows <- trimws(text[out_of, 1L])
      need <- max(abs(c(lower[out_of], upper[out_of])), na.rm = TRUE)
      cli::cli_warn(c(
        "!" = paste("{length(out_of)} confidence interval{?s} {?is/are} drawn",
                    "clipped at {.arg axis_args$xlim}: {.val {rows}}."),
        "i" = paste("{.arg xlim} holds every interval from",
                    "{.val {signif(need, 3)}}, printed as",
                    "{.val {signif(k_x * need, 3)}}.")))
    }
  }
  # forestplot wants every log-axis value positive, so the open clip starts
  # at the smallest limit or tick rather than at 0
  clip <- if (!is.null(xlim)) {
    xlim
  } else if (log_x) {
    c(min(c(lower, ticks_at), na.rm = TRUE), Inf)
  } else {
    c(-Inf, Inf)
  }
  # 1, not 1.00; percentage points when `percent` applies
  attr(ticks_at, "labels") <- .hte_minus(as.character(round(k_x * ticks_at, 8)))
  # Blank range ends go last, labelled " ": grid drops a tick label that
  # overlaps one drawn before it, and an empty "" hides every label (RegR
  # plt_eff2()).
  if (length(ends)) {
    tick_lab <- c(attr(ticks_at, "labels"), rep(" ", length(ends)))
    ticks_at <- c(as.numeric(ticks_at), ends)
    attr(ticks_at, "labels") <- tick_lab
  }
  if (is.null(xlab))
    xlab <- if (log_x) {
      sprintf("%s%s,%s%s vs %s", lab,
              if (scale == "S") sprintf(" at %s years", t_y) else "",
              if (wrap) "\n" else " ", arms[1L], arms[2L])
    } else {
      sprintf("%s%s,%s%s \u2212 %s",
              if (scale == "S") sprintf("Difference in %s-year DSS", t_y) else lab,
              if (pct) " (%)" else "", if (wrap) "\n" else " ", arms[1L], arms[2L])
    }

  # ---- forestplot, styled as RegR::plt_eff2() -------------------------------
  # forestplot() measures its text as it builds, as does the size estimate
  # below: both run on a null PDF device, so no stray window or Rplots.pdf
  # opens, and the device that was current stays current.
  on_null <- function(expr, ...) {
    prev <- grDevices::dev.cur()
    grDevices::pdf(NULL, ...)
    dev <- grDevices::dev.cur()
    on.exit({
      grDevices::dev.off(dev)
      if (prev > 1L) grDevices::dev.set(prev)
    })
    expr
  }
  n_text <- ncol(text)
  # Sizes as cex of the 12 pt device font: 10.6 pt labels and ticks, 11.56
  # pt bold rows, 11.8 pt axis title, 15.4 pt title. "All patients" is set
  # like the variable names while its row keeps the look of an estimate:
  # forestplot takes a label gpar per non-summary row and column, and derives
  # every default font from the first, so the others are all given.
  cex_lab  <- 0.8 + 1 / 12
  bold_gp  <- grid::gpar(cex = cex_bold, fontface = "bold", lineheight = 1)
  xlab_gp  <- grid::gpar(cex = 0.9 + 1 / 12, fontface = "plain")
  lab_gp <- rep(list(rep(list(grid::gpar(cex = cex_lab)), n_text)), sum(!is_sum))
  if (overall && !is_sum[ov_row])
    lab_gp[[1L]][[1L]] <- grid::gpar(cex = cex_bold, fontface = "bold")
  row_in <- row_height   # pinned, or assumed by the suggested size
  rules  <- stats::setNames(list(grid::gpar(lty = 1, lwd = 2), grid::gpar(lty = 2)),
                            c("1", n_hdr + 1L))
  rules[[as.character(nrow(text) + 1L)]] <-
    grid::gpar(lty = 1, lwd = 2, columns = seq_len(n_text))
  p <- on_null(forestplot::forestplot(
    labeltext  = text, mean = mean, lower = lower, upper = upper,
    is.summary = is_sum, zero = zero, xlog = log_x, xticks = ticks_at,
    clip = clip, graph.pos = "right", align = c("l", rep("r", n_text - 1L)),
    hrzl_lines = rules, xlab = xlab, title = title,
    fn.ci_norm = fn_row, fn.ci_sum = forestplot::fpDrawSummaryCI,
    boxsize = box_size,
    col = forestplot::fpColors(box = box_col[1L], lines = box_col[1L],
                               summary = box_col[2L], zero = "black"),
    txt_gp = forestplot::fpTxtGp(label = lab_gp, summary = bold_gp,
                                 ticks = grid::gpar(cex = cex_lab, fontface = "plain"),
                                 xlab  = xlab_gp,
                                 title = grid::gpar(cex = 1.2 + 1 / 12, fontface = "bold")),
    lwd.zero = 1, lwd.ci = 1.5, lwd.xaxis = 2, ci.vertices = TRUE,
    ci.vertices.height = 0.2, colgap = grid::unit(6, "mm"),
    lineheight = if (isFALSE(fixed_size)) "auto" else grid::unit(row_in, "in")))

  # The header cell of the forest column carries the native x scale of the
  # axis; the labels sit either side of the reference line there.
  dir_gp <- grid::gpar(cex = cex_lab)
  dir_gap <- 1.5   # mm from the reference line
  # the axis title is centred under the forest column, which it must not outgrow
  xlab_in <- function()
    grid::convertWidth(grid::grobWidth(grid::textGrob(xlab, gp = xlab_gp)), "in",
                       valueOnly = TRUE) + 0.1
  head_vp <- function() {
    vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
    grep(sprintf("^Line_%d_", n_hdr), vps, value = TRUE)[1L]
  }
  # forestplot centres every cell on its own row. The cells of a header of
  # several lines are set on one baseline instead, the block centred in the
  # table rows it takes; the direction labels stand on that baseline too.
  head_at <- if (n_line > 1L)
    list(y = grid::unit(n_hdr / 2, "npc") - 0.5 * grid::grobHeight(grid::textGrob(
           paste(rep("A", n_line), collapse = "\n"), gp = bold_gp)),
         vjust = 0)
  set_head <- function() {
    if (is.null(head_at)) return(invisible())
    ls  <- grid::grid.ls(viewports = TRUE, print = FALSE)
    hit <- ls$type == "grobListing" &
      grepl(sprintf("Label_vp_%d_[0-9]+$", n_hdr), ls$vpPath)
    for (nm in ls$name[hit])
      do.call(grid::grid.edit, c(list(nm, redraw = FALSE), head_at))
  }
  draw_dir <- function() {
    if (is.null(dir_lab) || is.na(vp <- head_vp())) return(invisible())
    grid::seekViewport(vp)
    zx <- grid::unit(tr_x(zero), "native")
    do.call(grid::grid.text, c(list(dir_lab[1L], x = zx - grid::unit(dir_gap, "mm"),
                                    hjust = 1, gp = dir_gp, name = "direction_left"),
                               head_at))
    do.call(grid::grid.text, c(list(dir_lab[2L], x = zx + grid::unit(dir_gap, "mm"),
                                    hjust = 0, gp = dir_gp, name = "direction_right"),
                               head_at))
    grid::upViewport(0)
  }

  if (isFALSE(fixed_size)) {
    # Suggested size: the widest cell of every text column (bold rows and
    # "All patients" at cex_bold), a graph column that takes a quarter of the
    # width as in RegR::plt_eff2(), and about 0.3 in a row.
    text_in <- on_null(sum(vapply(seq_len(n_text), function(j)
      max(vapply(seq_len(nrow(text)), function(i) {
        gp <- if (is_sum[i] || (i == ov_row && j == 1L))
                grid::gpar(cex = cex_bold, fontface = "bold")
              else grid::gpar(cex = cex_lab)
        grid::convertWidth(grid::grobWidth(grid::textGrob(text[i, j], gp = gp)),
                           "in", valueOnly = TRUE)
      }, numeric(1L))), numeric(1L)))) + n_text * 6 / 25.4
    size <- round(c(width  = max(text_in / 0.75, text_in + 2,
                                 text_in + on_null(xlab_in())) + 0.4,
                    height = row_in * nrow(text) + 0.9 +
                      if (is.null(title)) 0 else 0.4), 1)
  } else {
    # Pin the drawing. forestplot sizes the text columns from the rendered
    # text but leaves the graph column relative, and surrounds the table with
    # its margins, the title and the x-axis strip: one probe draw, on the PDF
    # metrics RegR::save_plt() writes with and a page wide enough for any
    # table, reads the text columns and that overhead back in inches.
    probe <- on_null({
      print(p)
      grid::seekViewport("BaseGrid")
      w <- grid::convertWidth(grid::current.viewport()$layout$widths, "in",
                              valueOnly = TRUE)
      area <- c(grid::convertWidth(grid::unit(1, "npc"), "in", valueOnly = TRUE),
                grid::convertHeight(grid::unit(1, "npc"), "in", valueOnly = TRUE))
      grid::upViewport(0)
      # the x scale of the forest column and the width of the direction labels
      vp <- head_vp()
      xs <- if (!is.na(vp)) {
        grid::seekViewport(vp)
        sc <- grid::current.viewport()$xscale
        grid::upViewport(0)
        sc
      }
      dir_w <- if (!is.null(dir_lab)) vapply(dir_lab, function(s)
        grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = dir_gp)), "in",
                           valueOnly = TRUE), numeric(1L))
      # the graph is the last layout column
      list(text = sum(w[-length(w)]), over = grDevices::dev.size("in") - area,
           xs = xs, dir_w = dir_w, xlab_w = xlab_in())
    }, width = 40, height = 40)
    # Room for each direction label on its side of the reference line; a side
    # too short to hold one at any width is left as it is
    need <- 0
    if (!is.null(dir_lab) && length(probe$xs) == 2L) {
      fr <- c(tr_x(zero) - probe$xs[1L], probe$xs[2L] - tr_x(zero)) /
        diff(probe$xs)
      ok <- fr > 0.05
      if (any(ok)) need <- max((probe$dir_w[ok] + (dir_gap + 1) / 25.4) / fr[ok])
    }
    base_w <- max(probe$text / 3, 2, probe$xlab_w)
    # An automatic axis whose reference line sits near one end widened the
    # whole column until the direction label on that side fitted: risk
    # differences of -0.5 to 8.9% made a 16.5 in page (paper-pac PTC distant
    # metastasis paper 65, 2026-12-10). Where the labels would take more than
    # twice the column the table needs anyway, that side now takes whole tick
    # steps until both fit that column; a smaller excess still widens it, as
    # in 67 of the 70 papers of the series, whose pages stay as they were.
    if (auto_axis && !is.numeric(fixed_size) && need > 2 * base_w + 1e-9) {
      wider <- .hte_widen_axis(ticks_at, probe$xs, tr_x(zero), log_x,
                               probe$dir_w + (dir_gap + 1) / 25.4, base_w)
      if (!is.null(wider)) {
        lab <- .hte_minus(as.character(round(k_x * wider$ticks, 8)))
        lab[wider$blank] <- " "
        ticks_at <- wider$ticks
        attr(ticks_at, "labels") <- lab
        p$xticks <- ticks_at
        if (log_x) p$clip[1L] <- min(p$clip[1L], ticks_at)
        need <- wider$need
      }
    }
    graph_w <- if (is.numeric(fixed_size)) {
      fixed_size - probe$text - probe$over[1L]
    } else {
      max(base_w, need)
    }
    if (graph_w <= 0)
      stop(sprintf("`fixed_size` leaves no room for the forest column: the labels alone need %.1f in.",
                   probe$text + probe$over[1L]), call. = FALSE)
    p$graphwidth <- grid::unit(graph_w, "in")
    # Rounded up, as a canvas short of the pinned drawing clips it; a width
    # asked for is kept as it is.
    up   <- function(v) ceiling(10 * v - 1e-8) / 10
    size <- c(width  = if (is.numeric(fixed_size)) fixed_size
                       else up(probe$text + graph_w + probe$over[1L]),
              height = up(row_in * nrow(text) + probe$over[2L]))
  }

  # ---- ggplot ---------------------------------------------------------------
  # Captured the way ggplotify captures grid plots, on a null PDF device of
  # `size`, so the text keeps the metrics measured above, then wrapped by
  # as.ggplot() for patchwork. The capture fills the panel it is drawn in: a
  # pinned plot holds that panel to `size`; otherwise it stretches as
  # forestplot does, save for the 5 mm margins, which forestplot turns into a
  # share of the capture. grid.grabExpr() hands back to the device that was
  # current, and selecting the null device opens a new one, hence on_null().
  g <- on_null(grid::grid.grabExpr({print(p); set_head(); draw_dir()}, warn = 0,
                                   width = size[["width"]],
                                   height = size[["height"]]))
  # ggplotify 0.1.2 builds its ggplot with aes_(), deprecated in ggplot2
  p <- withCallingHandlers(ggplotify::as.ggplot(g),
                           lifecycle_warning_deprecated = function(w)
                             invokeRestart("muffleWarning"))
  if (!isFALSE(fixed_size))
    p <- p + ggplot2::theme(panel.widths  = grid::unit(size[["width"]], "in"),
                            panel.heights = grid::unit(size[["height"]], "in"))

  attr(p, "subgroup")  <- sub
  attr(p, "plot_size") <- size
  if (!is.null(save) && length(save) > 0L) {
    if (!requireNamespace("RegR", quietly = TRUE))
      stop("Package 'RegR' is required for a non-empty `save`.", call. = FALSE)
    if (is.null(save$width))  save$width  <- size[[1L]]
    if (is.null(save$height)) save$height <- size[[2L]]
    do.call(RegR::save_plt, c(list(plot = p), save))
  }
  p
}


# The calibration rows of get_hte() with a one-sided P below 0.05, as the
# labels and values of plt_hte_cate(); NULL when none is (or the table is missing).
#' @keywords internal
#' @noRd
.hte_calib_label <- function(cal) {
  if (is.null(cal)) return(NULL)
  cal <- as.data.frame(cal)
  if (!all(c("term", "estimate", "p.value") %in% names(cal))) return(NULL)
  keep <- !is.na(cal$p.value) & cal$p.value < 0.05
  if (!any(keep)) return(NULL)
  nm <- c(mean.forest.prediction = "Mean forest prediction",
          differential.forest.prediction = "Differential forest prediction")
  term <- ifelse(cal$term %in% names(nm), nm[cal$term], cal$term)
  p <- ifelse(cal$p.value < 0.001, "P < 0.001", sprintf("P = %.3f", cal$p.value))
  data.frame(label = paste0(term[keep], ":"),
             value = .hte_minus(sprintf("%.2f, %s", cal$estimate[keep], p[keep])),
             stringsAsFactors = FALSE)
}


# The calibration test as a grob for annotation_custom(), drawn in the corner
# `corner` of the panel ("br", "tl" or "tr"): the title and the labels bold
# and right-aligned on one edge, so the colons line up, the values plain and
# left-aligned after them, on a translucent white box over any line it
# covers, with a little more room under the title than between the rows.
# `top` is the distance of a top block from the top of the panel, 3.5 mm
# unless it goes below a legend. Widths are measured when drawn.
#' @keywords internal
#' @noRd
.hte_calib_grob <- function(rows, corner, top = grid::unit(3.5, "mm")) {
  fs    <- 3.6 * ggplot2::.pt   # 3.6-mm text, about 10 pt
  lh    <- grid::unit(1.3 * fs, "points")
  sep   <- grid::unit(0.35 * fs, "points")   # extra room under the title
  pad   <- grid::unit(3.5, "mm")
  gap   <- grid::unit(1, "mm")
  bold  <- grid::gpar(fontsize = fs, fontface = "bold")
  plain <- grid::gpar(fontsize = fs)
  labs  <- c("Calibration test", rows$label)
  n     <- length(labs)
  width <- function(s, gp) do.call(max, lapply(s, function(z)
    grid::grobWidth(grid::textGrob(z, gp = gp))))
  lab_w <- width(labs, bold)
  val_w <- width(rows$value, plain)
  edge  <- if (corner == "tl") pad + lab_w else
    grid::unit(1, "npc") - pad - val_w - gap
  y_top <- if (corner == "br") pad + n * lh + sep else grid::unit(1, "npc") - top
  y     <- y_top - grid::unit(0.15 * fs, "points") - (seq_len(n) - 1L) * lh -
    as.numeric(seq_len(n) > 1L) * sep
  box   <- grid::rectGrob(
    x = edge - lab_w - grid::unit(1, "mm"), y = y_top,
    width = lab_w + gap + val_w + grid::unit(2, "mm"), height = n * lh + sep,
    hjust = 0, vjust = 1, name = "box",
    gp = grid::gpar(fill = grDevices::adjustcolor("white", 0.85), col = NA))
  txt <- function(s, x, y, hjust, gp, name)
    grid::textGrob(s, x = x, y = y, hjust = hjust, vjust = 1, gp = gp, name = name)
  kids <- c(list(box, txt(labs[1L], edge, y[1L], 1, bold, "title")),
            lapply(seq_len(n - 1L), function(i)
              txt(rows$label[i], edge, y[i + 1L], 1, bold, paste0("label.", i))),
            lapply(seq_len(n - 1L), function(i)
              txt(rows$value[i], edge + gap, y[i + 1L], 0, plain, paste0("value.", i))))
  grid::gTree(children = do.call(grid::gList, kids), name = "calibration")
}


#' Waterfall and density plots of the CATE by subgroup
#'
#' Draws the conditional average treatment effect (CATE) that [get_hte()]
#' estimated for every patient, after `StratifiedMedicine::plot_ple()`: a
#' waterfall of the patients sorted by their CATE, or the density of the CATE,
#' coloured by the levels of a subgroup variable. Dashed lines mark the
#' overall average treatment effect (ATE) and the subgroup ATEs, the doubly
#' robust estimates [plt_hte_sub()] draws.
#'
#' @param x An `hte_res` object from [get_hte()].
#' @param sub_var `NULL` (default) for one panel of every patient, or a
#'   character vector of categorical columns of `x$data`: one panel each,
#'   three per row, coloured by level, with the legend inside the top left
#'   of the panel. The columns follow the rules of
#'   [plt_hte_sub()]; a patient missing the value is left out of that panel.
#'   SPSS user-defined missing values are treated as missing too.
#'   Columns with no non-missing values are omitted with a warning; an error
#'   is raised if none of the requested subgroup columns remain.
#' @param type `"waterfall"` (default) draws one bar per patient, sorted by
#'   the CATE, or per group of patients beyond `max_bars`; `"density"` draws
#'   the density of the CATE per level.
#' @param show_ci Logical. `TRUE` adds grf's pointwise confidence interval of
#'   every patient's CATE (grey), which needs a forest grown with
#'   `ci.group.size` of at least 2, grf's default. Default `FALSE`. Only used
#'   by `type = "waterfall"`.
#' @param conf_level Confidence level of `show_ci`. Default `0.95`. Only used
#'   by `type = "waterfall"`.
#' @param overall Logical. `TRUE` (default) marks the overall ATE with a black
#'   dashed line.
#' @param show_calibration Logical. `TRUE` (default) writes the calibration
#'   test of `x$calibration` ([grf::test_calibration()], see [get_hte()])
#'   inside the first panel, only the rows with a one-sided P below 0.05: the
#'   coefficient and P of the mean and of the differential forest prediction.
#'   Nothing is written when neither is below 0.05. The title and the labels
#'   are bold and right-aligned, so the colons line up, the values plain, on
#'   a translucent white box. A waterfall takes the bottom right or the top
#'   left, whichever its bars leave more room -- the top left when every
#'   patient's CATE is positive, below the legend of `sub_var`; a density
#'   takes the top right.
#' @param range_q Quantiles of the CATE that bound its axis -- the y axis of a
#'   waterfall, the x axis of a density -- so that a few extreme patients do
#'   not flatten everyone else. `"auto"` (default) picks them by the number
#'   of patients: the full range below 1,000, where every bar can be told
#'   apart; the 0.5th to 99.5th percentile below 10,000; the 1st to 99th from
#'   10,000 on. `NULL` keeps the full range, and two probabilities such as
#'   `c(0.01, 0.99)` set the quantiles. Only the axis is zoomed: the bars of
#'   the patients beyond run off its edge, the density is still estimated
#'   from every patient, and the range widens to keep the ATE lines in view.
#'   The colour gradient of a waterfall without `sub_var` spans the zoomed
#'   axis. The caption counts the patients beyond the axis.
#' @param max_bars `NULL` or a whole number, default `1000`: the most bars a
#'   waterfall without `sub_var` draws. Beyond as many patients, they are
#'   split by rank into `max_bars` groups of equal size -- 0.1% each with the
#'   default -- and each bar is the mean CATE of its group. A 7-in waterfall
#'   is about 2,000 pixels wide at 300 dpi, so 146,603 bars looked the same
#'   as 1,000 but made the PDF 13 times larger and 9 times slower to draw.
#'   The axis range of `range_q` and the patients counted beyond it still
#'   come from every patient. `NULL` draws one bar per patient, as do
#'   `sub_var`, whose bars are coloured by level, and `show_ci`, whose
#'   intervals are per patient. Only used by `type = "waterfall"`.
#' @param percent `FALSE` (default) or `TRUE`: label the CATE axis of a
#'   difference of probabilities -- S(t) of a survival outcome, the risk of a
#'   binary one -- in percentage points, as [plt_hte_sub()] does by default,
#'   and name the unit in its title, e.g. `"CATE: risk difference (%),
#'   z - no z"`. Only the labels change: the bars, `attr(p, "cate_range")`
#'   and the calibration test keep the probability scale. Not used for RMST
#'   and continuous outcomes. [save_hte()] sets it to match its forest plot.
#' @param color `NULL` (default) or a character vector of colour names or hex
#'   codes, for example a manuscript palette such as `my_color[c(3, 9)]`.
#'   With `sub_var`, one colour per level for the bars or curves and the
#'   subgroup ATE lines: taken by name when the names cover a panel's levels,
#'   otherwise in level order, so a panel needs at least as many colours as
#'   levels. Without `sub_var`, the waterfall shades the bars from the first
#'   colour (most negative CATE) through white to the second (most positive),
#'   or through the second to the third when three are given; the density
#'   fills its curve with the first colour. `NULL` keeps ggplot2's default
#'   hues by level, a navy-white-firebrick gradient and a grey density.
#' @param title Plot title, or `NULL` (default).
#' @param save `NULL` or a list with `filename`, `width` and `height`, passed
#'   to `RegR::save_plt()` for PDF output. `list()` and `NULL` skip saving; a
#'   `width` or `height` left out is taken from `attr(p, "plot_size")`. Do not
#'   include the `plot` argument; it is supplied internally.
#'
#' @section Reading the plots:
#' The bars and curves are the forest's out-of-bag estimates, one per patient
#' or the mean of a group of patients (`max_bars`), on the `"diff"` scale of
#' [get_hte()]. They describe how the forest spreads
#' the effect and test nothing: forest estimates are shrunk towards the
#' overall mean, and their spread mixes real heterogeneity with estimation
#' noise. The coloured lines are the doubly robust subgroup ATEs, whose
#' intervals and `p_inter` [plt_hte_sub()] shows. A level without an estimate
#' -- fewer than two patients in an arm, or for a survival outcome no patient
#' in an arm followed beyond `time` -- keeps its bars or curve but gets no
#' line, with a warning.
#'
#' @return A `ggplot` for one panel, otherwise a patchwork. The CATE axis is
#'   the S(t) or RMST difference for a survival outcome, the risk difference
#'   for a binary one and the mean difference otherwise; its title names the
#'   arms as the `xlab` of [plt_hte_sub()] does, e.g.
#'   `"CATE: S(60) PORT - no PORT"`, and its negative ticks and the sign
#'   between the arms take the minus sign (U+2212).
#'   `attr(p, "subgroup")` holds the subgroup ATEs drawn, laid out as
#'   `get_hte()$subgroup` (`NULL` without `sub_var`),
#'   `attr(p, "cate_range")` the axis range of `range_q` for the figure
#'   legend -- a list of `probs`, `limits`, `n_below` and `n_above` (the
#'   patients beyond the axis) and `widened` (`TRUE` when the range was
#'   widened to the ATE lines), `NULL` for the full range -- and
#'   `attr(p, "plot_size")` a suggested `c(width, height)` in inches. If
#'   `save` is non-empty, the plot is also written to PDF through
#'   `RegR::save_plt()`.
#'
#' @seealso [plt_hte_sub()] for the subgroup ATEs with their intervals;
#'   [plt_hte_dep()] for how the CATE varies with a covariate.
#'
#' @examplesIf requireNamespace("grf", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)
#' \donttest{
#' set.seed(20260923)
#' n <- 600
#' d <- data.frame(age   = round(runif(n, 20, 85)),
#'                 sex   = factor(sample(c("F", "M"), n, replace = TRUE)),
#'                 stage = factor(sample(c("I", "II", "III"), n, replace = TRUE)))
#' d$z <- rbinom(n, 1, 0.5)
#' d$y <- rbinom(n, 1, plogis(-1 + 0.02 * (d$age - 50) +
#'                              d$z * (0.2 + 0.6 * (d$sex == "M"))))
#' res <- get_hte(d, cat_var = "z", adj_var = c("age", "sex", "stage"),
#'                surv = "y", grf_args = list(num.trees = 500, seed = 1))
#'
#' # Patients sorted by their CATE, coloured by sex
#' plt_hte_cate(res, sub_var = "sex")
#'
#' # The same in a manuscript's colours
#' plt_hte_cate(res, sub_var = "sex", color = c(F = "#D6604D", M = "#4393C3"))
#'
#' # Density of the CATE by sex and by stage
#' plt_hte_cate(res, sub_var = c("sex", "stage"), type = "density")
#' }
#'
#' @export
plt_hte_cate <- function(x,
                         sub_var    = NULL,
                         type       = c("waterfall", "density"),
                         show_ci    = FALSE,
                         conf_level = 0.95,
                         overall    = TRUE,
                         show_calibration = TRUE,
                         range_q    = "auto",
                         max_bars   = 1000,
                         percent    = FALSE,
                         color      = NULL,
                         title      = NULL,
                         save       = list()) {

  if (!inherits(x, "hte_res"))
    stop("`x` must be an `hte_res` object from get_hte().", call. = FALSE)
  type <- match.arg(type)
  if (!is.null(color) &&
      (!is.character(color) || !length(color) || anyNA(color) ||
       inherits(try(grDevices::col2rgb(color), silent = TRUE), "try-error")))
    stop("`color` must be `NULL` or a character vector of colour names or hex codes.",
         call. = FALSE)
  if (type == "density") {
    used <- c(show_ci = !missing(show_ci), conf_level = !missing(conf_level),
              max_bars = !missing(max_bars))
    if (any(used))
      stop(sprintf("%s only applies to type = \"waterfall\".",
                   paste0("`", names(used)[used], "`", collapse = ", ")),
           call. = FALSE)
  }
  flags <- list(show_ci = show_ci, overall = overall,
                show_calibration = show_calibration, percent = percent)
  for (nm in names(flags))
    if (!is.logical(flags[[nm]]) || length(flags[[nm]]) != 1L ||
        is.na(flags[[nm]]))
      stop(sprintf("`%s` must be TRUE or FALSE.", nm), call. = FALSE)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("`conf_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  if (!is.null(range_q) && !identical(range_q, "auto") &&
      (!is.numeric(range_q) || length(range_q) != 2L || anyNA(range_q) ||
       range_q[1L] < 0 || range_q[2L] > 1 || range_q[1L] >= range_q[2L]))
    stop("`range_q` must be \"auto\", `NULL` or two increasing probabilities such as c(0.01, 0.99).",
         call. = FALSE)
  if (!is.null(max_bars) &&
      (!is.numeric(max_bars) || length(max_bars) != 1L || is.na(max_bars) ||
       max_bars < 1 || max_bars != round(max_bars)))
    stop("`max_bars` must be `NULL` or a single whole number of at least 1.",
         call. = FALSE)
  if (!is.null(save) && !is.list(save))
    stop("`save` must be `NULL` or a list.", call. = FALSE)
  # grf also has to be loaded for predict() on a forest read back from disk
  if (!requireNamespace("grf", quietly = TRUE))
    stop("Package 'grf' is required for plt_hte_cate().", call. = FALSE)

  a <- attr(x, "analysis")
  d <- .hte_sub_data(x$data, sub_var, a$cat_var)
  if (!is.null(sub_var)) sub_var <- .hte_sub_var(sub_var, d, a)
  if (length(sub_var)) {
    empty <- sub_var[vapply(d[sub_var], function(v) all(is.na(v)), logical(1L))]
    if (length(empty)) {
      cols <- paste0("`", empty, "`", collapse = ", ")
      if (length(empty) == length(sub_var))
        stop(sprintf("No non-missing observations for `sub_var`: %s.", cols),
             call. = FALSE)
      warning(sprintf("Omitted %s from `sub_var`: no non-missing observations.",
                      cols), call. = FALSE)
      sub_var <- setdiff(sub_var, empty)
    }
  }
  if (length(sub_var) > 1L && !requireNamespace("patchwork", quietly = TRUE))
    stop("Package 'patchwork' is required to combine several panels.",
         call. = FALSE)

  # ---- Estimates: the lines as plt_hte_sub() computes them -------------------
  fit    <- x$fit
  # Share OOB predictions across scores and reference lines on a local copy.
  if ((length(sub_var) || overall) && is.null(fit$predictions)) {
    oob <- stats::predict(fit)
    for (f in intersect(c("predictions", "debiased.error", "excess.error"), names(oob)))
      fit[[f]] <- oob[[f]]
  }
  s      <- if (length(sub_var) || overall) .hte_arm_scores(fit)
  z      <- stats::qnorm(1 - (1 - conf_level) / 2)
  grid   <- data.frame(estimand = "ATE", measure = "diff",
                       stringsAsFactors = FALSE)
  beyond <- .hte_beyond(x)
  estimator <- if (is.null(a$estimator)) "aipw" else a$estimator
  sub <- if (length(sub_var))
    .hte_muffle_ps(.hte_subgroup(fit, s, d, sub_var, grid, FALSE, z,
                                 beyond, estimator,
                                 complete = isTRUE(a$complete_subgroups)))
  ate <- if (overall)
    .hte_muffle_ps(.hte_estimate(fit, s, rep(TRUE, nrow(d)), grid, FALSE, z,
                                 "Overall", beyond, estimator))$estimate
  if (show_ci) .hte_need_trees(x, "plt_hte_cate(show_ci = TRUE)")
  se  <- if (show_ci)
    sqrt(as.numeric(stats::predict(fit, estimate.variance = TRUE)$variance.estimates))

  # ---- One panel per variable ------------------------------------------------
  # A difference of probabilities in percentage points, as plt_hte_sub()
  # draws it: only the axis labels change, the estimates keep their scale
  pct  <- percent && (identical(a$outcome_type, "binary") ||
                        (identical(a$outcome_type, "survival") &&
                           !identical(a$target, "RMST")))
  lab  <- .hte_cate_label(x, pct)
  # The CATE axis writes its negative ticks with the minus sign
  cate_lab <- function(b) minus_lab(round(k * b, 10))
  environment(cate_lab) <- list2env(
    list(k = if (pct) 100 else 1, minus_lab = .hte_minus_lab), parent = baseenv())
  cate <- d$.cate
  # Axis range from every patient, shared by the panels; the ATE lines stay in view
  if (identical(range_q, "auto")) {
    n_pt    <- length(cate)
    range_q <- if (n_pt < 1000L) NULL else if (n_pt < 10000L) c(0.005, 0.995) else c(0.01, 0.99)
  }
  rng <- NULL
  if (!is.null(range_q)) {
    q_lim <- unname(stats::quantile(cate, range_q, na.rm = TRUE))
    lim   <- range(q_lim, ate, sub$estimate, na.rm = TRUE)
    rng   <- list(probs = range_q, limits = lim,
                  n_below = sum(cate < lim[1L], na.rm = TRUE),
                  n_above = sum(cate > lim[2L], na.rm = TRUE),
                  widened = !isTRUE(all.equal(lim, q_lim)))
  }
  # Beyond `max_bars` patients, an ungrouped waterfall draws group means
  binned  <- type == "waterfall" && !length(sub_var) && !show_ci &&
    !is.null(max_bars) && length(cate) > max_bars
  bar_pct <- if (binned) paste0(signif(100 / max_bars, 3), "%")
  oob_keep   <- function(x, ...) x
  oob_squish <- function(x, range, ...) pmin(pmax(x, range[1L]), range[2L])
  environment(oob_keep) <- environment(oob_squish) <- baseenv()
  # ggplot2's default hues, so the lines take the colour of their level
  hue  <- function(k) grDevices::hcl(h = seq(15, 375, length.out = k + 1L)[seq_len(k)],
                                     c = 100, l = 65)
  environment(hue) <- baseenv()
  groups <- stats::setNames(lapply(sub_var, function(v)
    .hte_drop_levels(d[[v]])), sub_var)
  # One colour per level: by name when the names cover the levels, else in order
  level_cols <- lapply(stats::setNames(sub_var, sub_var), function(v) {
    lv <- levels(groups[[v]])
    if (is.null(color)) return(stats::setNames(hue(length(lv)), lv))
    if (!is.null(names(color)) && all(lv %in% names(color))) return(color[lv])
    if (length(color) < length(lv))
      stop(sprintf("`color` has %d colour(s), but `%s` has %d levels.",
                   length(color), v, length(lv)), call. = FALSE)
    stats::setNames(unname(color[seq_along(lv)]), lv)
  })
  grad <- c("navy", "white", "firebrick")
  dens <- c("grey70", "grey30")
  if (!is.null(color) && !length(sub_var)) {
    if (type == "waterfall") {
      if (!length(color) %in% 2:3)
        stop("Without `sub_var`, the waterfall takes 2 colours in `color` (most negative and most positive CATE) or 3 (negative, zero, positive).",
             call. = FALSE)
      grad <- if (length(color) == 2L) c(color[1L], "white", color[2L]) else color
    } else {
      dens <- rep(color[1L], 2L)
    }
  }

  panel <- function(v) {
    g <- if (!is.null(v)) groups[[v]]
    o <- order(cate)
    if (!is.null(g)) o <- o[!is.na(g[o])]
    pd <- data.frame(rank = seq_along(o), cate = cate[o])
    if (binned)
      pd <- data.frame(rank = seq_len(max_bars), cate = as.numeric(
        tapply(pd$cate, ceiling(seq_along(o) * max_bars / length(o)), mean)))
    if (show_ci) {
      pd$conf.low  <- pd$cate - z * se[o]
      pd$conf.high <- pd$cate + z * se[o]
    }
    lines <- NULL
    if (!is.null(g)) {
      pd$level <- g[o]
      pd$panel <- v
      r <- sub[sub$sub_var == v & !is.na(sub$estimate), ]
      lines <- data.frame(level = factor(r$level, levels = levels(g), exclude = NULL),
                          estimate = r$estimate, panel = rep(v, nrow(r)))
    }
    ref <- if (overall) data.frame(ate = ate)

    q <- ggplot2::ggplot()
    if (type == "waterfall") {
      q <- q + ggplot2::geom_hline(yintercept = 0, colour = "grey75")
      # Outlined in their own colour: side by side, bare bars leave hairline
      # gaps once rasterised.
      # With `range_q` the gradient spans the zoomed axis, the bars beyond it
      # taking the end colours; over the full range most bars would be white
      gl <- if (!is.null(rng)) list(limits = rng$limits, oob = oob_squish)
      q <- q + if (is.null(g)) {
        list(ggplot2::geom_col(data = pd, ggplot2::aes(x = rank, y = cate,
                                                       fill = cate,
                                                       colour = cate),
                               width = 1, linewidth = 0.3),
             do.call(ggplot2::scale_fill_gradient2,
                     c(list(low = grad[1L], mid = grad[2L], high = grad[3L],
                            midpoint = 0, guide = "none"), gl)),
             do.call(ggplot2::scale_colour_gradient2,
                     c(list(low = grad[1L], mid = grad[2L], high = grad[3L],
                            midpoint = 0, guide = "none"), gl)))
      } else {
        ggplot2::geom_col(data = pd, ggplot2::aes(x = rank, y = cate,
                                                  fill = level, colour = level),
                          width = 1, linewidth = 0.3)
      }
      if (show_ci)
        q <- q + ggplot2::geom_linerange(
          data = pd, ggplot2::aes(x = rank, ymin = conf.low, ymax = conf.high),
          colour = "grey70", linewidth = 0.3)
      if (overall)
        q <- q + ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = ate),
                                     linetype = 2)
      if (length(lines) && nrow(lines))
        q <- q + ggplot2::geom_hline(data = lines,
                                     ggplot2::aes(yintercept = estimate,
                                                  colour = level),
                                     linetype = 2, linewidth = 0.8)
      q <- q + ggplot2::labs(x = "Patients ranked by CATE", y = lab) +
        UtilsR::theme_my(base_rect_size = 1.5) +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                       axis.ticks.x = ggplot2::element_blank(),
                       panel.grid.major.x = ggplot2::element_blank(),
                       panel.grid.minor.x = ggplot2::element_blank())
    } else {
      q <- q + ggplot2::geom_vline(xintercept = 0, colour = "grey75") +
        if (is.null(g)) {
          ggplot2::geom_density(data = pd, ggplot2::aes(x = cate),
                                fill = dens[1L], colour = dens[2L], alpha = 0.5)
        } else {
          ggplot2::geom_density(data = pd, ggplot2::aes(x = cate, fill = level,
                                                        colour = level),
                                alpha = 0.3)
        }
      if (overall)
        q <- q + ggplot2::geom_vline(data = ref, ggplot2::aes(xintercept = ate),
                                     linetype = 2)
      if (length(lines) && nrow(lines))
        q <- q + ggplot2::geom_vline(data = lines,
                                     ggplot2::aes(xintercept = estimate,
                                                  colour = level),
                                     linetype = 2, linewidth = 0.8)
      q <- q + ggplot2::labs(x = lab, y = "Density") +
        UtilsR::theme_my(base_rect_size = 1.5)
    }
    # 1% of the axis beside the bars or curves instead of ggplot2's 5%. With
    # `range_q` only the axis is zoomed: the bars run off its edge, and the
    # density of every patient is evaluated over the zoomed range.
    # The CATE axis writes its negative ticks with the minus sign
    cs <- list(labels = minus_lab)
    if (!is.null(rng)) cs <- c(cs, list(limits = rng$limits, oob = oob_keep))
    xs <- list(expand = ggplot2::expansion(mult = 0.01))
    if (type == "density") xs <- c(xs, cs)
    else q <- q + do.call(ggplot2::scale_y_continuous, cs)
    q <- q + do.call(ggplot2::scale_x_continuous, xs)
    if (!is.null(g)) {
      cols <- level_cols[[v]]
      # Inside the top left, which the sorted bars and the curves' left tail
      # leave empty, with a translucent fill over any line it covers
      q <- q + ggplot2::scale_fill_manual(values = cols, name = NULL) +
        ggplot2::scale_colour_manual(values = cols, guide = "none") +
        ggplot2::facet_wrap(~panel) +
        ggplot2::theme(
          legend.position = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification.inside = c(0, 1),
          legend.background = ggplot2::element_rect(
            fill = grDevices::adjustcolor("white", 0.85), colour = NA))
    }
    q
  }
  # aes() and facet formulas capture this environment, so keep only plot data.
  environment(panel) <- list2env(
    list(groups = groups, cate = cate, se = se, z = z, sub = sub, ate = ate,
         type = type, show_ci = show_ci, overall = overall, lab = lab,
         level_cols = level_cols, grad = grad, dens = dens, rng = rng,
         oob_keep = oob_keep, oob_squish = oob_squish, binned = binned,
         max_bars = max_bars, minus_lab = cate_lab),
    parent = baseenv())
  plots <- lapply(if (length(sub_var)) sub_var else list(NULL), panel)
  cal_lab <- if (show_calibration) .hte_calib_label(x$calibration)
  if (length(cal_lab)) {
    q      <- plots[[1L]]
    corner <- "tr"
    top    <- grid::unit(3.5, "mm")
    if (type == "waterfall") {
      # The bottom right or the top left, whichever the bars and intervals
      # leave more room: below the right half of them, above the left half
      b   <- ggplot2::ggplot_build(q)
      pp  <- b$layout$panel_params[[1L]]
      ext <- do.call(rbind, lapply(b$data, function(l)
        if (all(c("x", "ymin", "ymax") %in% names(l))) l[c("x", "ymin", "ymax")]))
      yr  <- pp$y.range
      rt  <- (ext$x - pp$x.range[1L]) / diff(pp$x.range) > 0.5
      room_br <- min(c(yr[2L], ext$ymin[rt]))  - yr[1L]
      room_tl <- yr[2L] - max(c(yr[1L], ext$ymax[!rt]))
      corner  <- "br"
      if (room_tl > room_br) {
        corner <- "tl"
        # below the legend of `sub_var`, which sits 2% from the top; its text
        # is measured on a null device, handing back the current one
        if (length(sub_var)) {
          prev <- grDevices::dev.cur()
          grDevices::pdf(NULL)
          dev  <- grDevices::dev.cur()
          h <- tryCatch({
            gt  <- ggplot2::ggplot_gtable(b)
            leg <- gt$grobs[gt$layout$name == "guide-box-inside"]
            if (length(leg) && inherits(leg[[1L]], "gtable"))
              grid::convertHeight(sum(leg[[1L]]$heights), "mm", TRUE) else 0
          }, finally = {
            grDevices::dev.off(dev)
            if (prev > 1L) grDevices::dev.set(prev)
          })
          top <- grid::unit(0.02, "npc") + grid::unit(h + 1.5, "mm")
        }
      }
    }
    # Added from a bare environment, so the plot does not keep `x` alive
    add_cal <- function(q, g) q + ggplot2::annotation_custom(g)
    environment(add_cal) <- baseenv()
    plots[[1L]] <- add_cal(q, .hte_calib_grob(cal_lab, corner, top))
  }

  caption <- paste(c(
    if (binned) {
      k <- range(tabulate(ceiling(seq_along(cate) * max_bars / length(cate))))
      sprintf("bars: mean out-of-bag CATE of each %s of patients (%s patients), sorted",
              bar_pct, if (k[1L] == k[2L]) k[1L] else paste(k, collapse = "-"))
    } else if (type == "waterfall") "bars: out-of-bag CATE per patient, sorted"
    else "curves: density of the out-of-bag CATE",
    if (show_ci) sprintf("grey: %g%% CI", 100 * conf_level),
    if (overall) "black dashed: ATE",
    if (length(sub_var)) "coloured dashed: subgroup ATE (doubly robust)",
    if (length(cal_lab)) "text: calibration test, rows with one-sided P < 0.05",
    if (!is.null(rng)) {
      ord <- function(p) {
        v <- as.character(round(100 * p, 4))
        k <- if (grepl(".", v, fixed = TRUE)) 0L else as.integer(v)
        paste0(v, if (k %% 100L %in% 11:13) "th" else
          switch(as.character(k %% 10L), "1" = "st", "2" = "nd", "3" = "rd", "th"))
      }
      sprintf("axis: %s-%s percentile of the CATE%s, %s patients below and %s above",
              ord(rng$probs[1L]), ord(rng$probs[2L]),
              if (rng$widened) " widened to the ATE lines" else "",
              format(rng$n_below, big.mark = ","), format(rng$n_above, big.mark = ","))
    }),
    collapse = "; ")
  caption <- paste0(toupper(substr(caption, 1L, 1L)), substring(caption, 2L))
  ncol <- min(3L, length(plots))
  size <- if (length(plots) == 1L) c(if (type == "waterfall") 7 else 6, 4.5) else
    c(3.6 * ncol + 0.6, 3.6 * ceiling(length(plots) / ncol) + 0.8)
  # About 10 caption characters fit per inch; wrap so nothing is cut off.
  caption <- paste(strwrap(caption, width = floor(10 * size[1L])),
                   collapse = "\n")

  p <- if (length(plots) == 1L) {
    plots[[1L]] + ggplot2::labs(title = title, caption = caption)
  } else {
    patchwork::wrap_plots(plots, ncol = ncol) +
      patchwork::plot_layout(axis_titles = "collect") +
      patchwork::plot_annotation(title = title, caption = caption,
                                 theme = UtilsR::theme_my(base_rect_size = 1.5))
  }

  p <- UtilsR::fmt_frame(p)
  attr(p, "subgroup")   <- sub
  attr(p, "cate_range") <- rng
  attr(p, "plot_size")  <- stats::setNames(size, c("width", "height"))
  if (!is.null(save) && length(save) > 0L) {
    if (!requireNamespace("RegR", quietly = TRUE))
      stop("Package 'RegR' is required for a non-empty `save`.", call. = FALSE)
    if (is.null(save$width))  save$width  <- size[1L]
    if (is.null(save$height)) save$height <- size[2L]
    do.call(RegR::save_plt, c(list(plot = p), save))
  }
  p
}
