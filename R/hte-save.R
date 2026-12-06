# =============================================================================
# hte-save.R -- the heterogeneity figure of a causal forest, ready to save
# =============================================================================
#
# save_hte() stacks a top panel -- the variable importance bars of
# MLR::plt_bar_per() or the CATE waterfall of plt_hte_cate() -- over the
# subgroup forest plot of plt_hte_sub(), and sizes the page from the forest
# plot, which is pinned to the size its text needs.
# =============================================================================


#' Save the heterogeneity figure of a causal forest
#'
#' Stacks a top panel over the subgroup forest plot of [plt_hte_sub()]: the
#' variable importance bars of `x$importance` drawn by `MLR::plt_bar_per()`,
#' or the CATE waterfall of [plt_hte_cate()]. The page takes the width of the
#' forest plot, so it is no wider than the table needs, and is written to PDF
#' through `RegR::save_plt()` when `save` is given.
#'
#' @param x An `hte_res` object from [get_hte()].
#' @param sub_var A single categorical covariate: the subgroups of the forest
#'   plot, and with `panel = "auto"` the variable whose importance picks the
#'   top panel.
#' @param panel The top panel. `"auto"` (default) draws the importance bars
#'   when `sub_var` is among the three most important variables of
#'   `x$importance`, and the CATE waterfall otherwise; `"importance"` and
#'   `"cate"` draw one of them. `"none"` draws the forest plot alone, untagged
#'   and at its own size, for a paper that reports a ratio or odds ratio:
#'   both top panels are on the difference scale. `imp_args`, `cate_args` and
#'   `top_height` are then not used.
#' @param name_map `NULL` (default) or the display names of variables and
#'   levels, passed as `name_map` to [plt_hte_sub()] and
#'   `MLR::plt_bar_per()`. The map recorded by `RegR::set_paper(name_map = )` follows a map given
#'   here, the first entry for a name winning; `NULL` given ignores it.
#' @param sub_args Named list of arguments of [plt_hte_sub()], other than
#'   `x`, `sub_var`, `name_map` and `save`. A partial list is merged over the
#'   defaults written out in the usage, so only the fields given change;
#'   unknown or duplicated fields are rejected.
#'   The default effect column heading always displays `(95% CI)`.
#'   `sub_args$conf_level` controls the intervals in the table and forest plot.
#'   \describe{
#'     \item{`show_n`}{`TRUE` (default): the patients per arm.}
#'     \item{`fixed_size`}{`TRUE` (default): the plot is pinned to the size its
#'       text needs, which sets the page width.}
#'     \item{`row_height`}{Height of a table row in inches, default `0.5`.}
#'     \item{`ci_shape`}{Default `c("normal", "summary")`: squares by inverse
#'       variance for the subgroups, a summary diamond for all patients.}
#'     \item{`header_list`, `xlab`}{For a difference of survival
#'       probabilities (the default `measure = "diff"` of a survival forest
#'       of `S(time)`), the count and effect headers and the axis title of
#'       [plt_hte_sub()] break onto two lines, e.g. `"N\n(PORT / no PORT)"`,
#'       `"5-year DSS\ndifference, % (95% CI)"` and `"Difference in 5-year DSS
#'       (%),\nPORT - no PORT"`, so the table is narrower. A `header_list`
#'       given here is merged over these headers; `xlab = NULL` restores the
#'       one-line title. Other measures and outcomes keep the one-line
#'       defaults.}
#'     \item{others}{Any other argument of [plt_hte_sub()], e.g. `box_col`
#'       for the colours or `axis_args = list(xlim = c(-0.15, 0.15))` for an
#'       axis centred on 0.}
#'   }
#' @param imp_args Named list of arguments of `MLR::plt_bar_per()` for the
#'   importance bars, other than `data`, `name_map` and `save`, merged over
#'   the defaults in the usage as `sub_args` is. Fields are checked against
#'   `MLR::plt_bar_per()` only when the importance bars are drawn.
#'   \describe{
#'     \item{`mode`}{`"bar_per2"` (default): bars with two rings of shares.}
#'     \item{`per_position`}{Default `c(0.26, 0.08, 0.93, 0.93)`: left,
#'       bottom, width and height of the rings, as fractions of the panel.}
#'     \item{`labs_args`}{Default `list(x = "Variable importance", y = NULL)`.}
#'     \item{`label_args`}{Default `list(min_per = 0.04)`: a sector of the
#'       rings under 4 percent of the importance gets neither its name nor its
#'       percentage, which in the inset ran into those of the next sectors
#'       (paper-pac HTC distant metastasis papers 4 and 7). `min_per = 0`
#'       labels every sector; other fields style the labels as in
#'       `MLR::plt_bar_per()`, merged with this one.}
#'     \item{others}{Any other argument of `MLR::plt_bar_per()`, e.g.
#'       `bar_per_palette` or `fmt_args`.}
#'   }
#' @param cate_args Named list of arguments of [plt_hte_cate()] for the CATE
#'   waterfall, other than `x` and `save`; `list()` (default) keeps all of
#'   its defaults. The caption of [plt_hte_cate()] is dropped, to be written
#'   in the figure legend; `attr(p, "cate_range")` keeps the patients it
#'   counts beyond the axis. `percent` follows the forest plot: `TRUE` when
#'   it draws a difference of probabilities in percentage points
#'   (`measure = "diff"` and `axis_args$percent`, the defaults), so both
#'   panels read in one unit.
#' @param top_height `NULL` (default) or a single positive number: the height
#'   of the top panel in inches. `NULL` gives the importance bars 0.52 of the
#'   page width, at least 4.1 in (5 in on a 9.6 in page), and the CATE
#'   waterfall 0.43 of it, at least 3.6 in (4.6 in on a 10.8 in page).
#' @param color `NULL` (default) or one palette for the three plots, of at
#'   least 9 colours: a palette name of `UtilsR::pal_get()` -- an RColorBrewer
#'   palette such as `"PiYG"`, or any name `UtilsR::pal_list()` shows -- or a
#'   vector of colours. An 11-colour diverging palette suits, its sixth colour
#'   the light middle: colours 3 and 9 go to the subgroup rows and the "All
#'   patients" row of the forest plot (`box_col` of [plt_hte_sub()]), 5 to 3
#'   and 7 to 9 to the bars and rings of the importance plot
#'   (`bar_per_palette` of `MLR::plt_bar_per()`), and 9 and 3 to the most
#'   negative and most positive CATE of the waterfall (`color` of
#'   [plt_hte_cate()]). A colour given in `sub_args`, `imp_args` or
#'   `cate_args` wins; `NULL` leaves the plots their own colours.
#' @param save `NULL` or a list with `filename`, `width` and `height`, passed
#'   to `RegR::save_plt()` for PDF output. `list()` and `NULL` skip saving; a
#'   `width` or `height` left out is taken from `attr(p, "plot_size")`. Do not
#'   include the `plot` argument; it is supplied internally. A bare label
#'   such as `filename = "Supplementary Figure 13"` is completed from
#'   `RegR::set_paper()` into "Supplementary Figure 13. Heterogeneity analysis
#'   of the effect of sex on disease-specific survival based on causal
#'   survival forest", with the `treat` and `outcome` of `set_paper()` and the
#'   forest the [get_hte()] result records ("causal forest" for other
#'   outcomes).
#'
#' @section Page size:
#' The width is that of the forest plot, `attr(, "plot_size")` of
#' [plt_hte_sub()], plus 0.5 in for the panel tags and margins under the
#' importance bars, or 1.2 in under the CATE waterfall, whose axis title and
#' tick labels push the forest plot to the right, widened to the width the
#' stacked panels take when the top panel's axis title and ticks need more
#' (rounded up to 0.1 in). The height is the top
#' panel, the forest plot and 0.6 in of margins. Each panel has a margin of 20
#' points at the top and left, and the panels are tagged A and B outside their
#' top left corner. With `panel = "none"` the page is the forest plot's own
#' size.
#'
#' @return A \pkg{patchwork} of the two panels, or with `panel = "none"` the
#'   plot of [plt_hte_sub()], with `attr(p, "plot_size")`
#'   the `c(width, height)` of the page in inches and, under a CATE
#'   waterfall, `attr(p, "cate_range")` that of [plt_hte_cate()]. If `save`
#'   is non-empty, the figure is also written to PDF through
#'   `RegR::save_plt()`.
#'
#' @seealso [plt_hte_sub()], [plt_hte_cate()]; `MLR::plt_bar_per()`.
#'
#' @examplesIf requireNamespace("grf", quietly = TRUE) && requireNamespace("forestplot", quietly = TRUE) && requireNamespace("ggplotify", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)
#' \donttest{
#' set.seed(20261115)
#' n <- 600
#' d <- data.frame(age = round(runif(n, 20, 85)),
#'                 sex = factor(sample(c("F", "M"), n, replace = TRUE)),
#'                 x1  = rnorm(n))
#' d$PORT <- factor(sample(c("No", "Yes"), n, replace = TRUE),
#'                  levels = c("No", "Yes"))
#' ev   <- rexp(n, 0.02 * exp(-0.8 * (d$PORT == "Yes") * (d$sex == "M")))
#' cens <- pmin(rexp(n, 0.01), 120)
#' d$time <- pmin(ev, cens)
#' d$DSS  <- as.integer(ev <= cens)
#' res <- get_hte(d, cat_var = "PORT", sub_var = "sex", adj_var = c("age", "x1"),
#'                surv = TRUE, time = 60,
#'                grf_args = list(num.trees = 500, seed = 1))
#'
#' # The CATE waterfall over the forest plot, the axis centred on 0, both
#' # coloured from one diverging palette
#' p <- save_hte(res, sub_var = "sex", panel = "cate",
#'               sub_args = list(axis_args = list(xlim = c(-0.3, 0.3))),
#'               color = "PiYG")
#' attr(p, "plot_size")
#'
#' # The importance bars on top, written to PDF at the page size
#' if (requireNamespace("MLR", quietly = TRUE) &&
#'     requireNamespace("RegR", quietly = TRUE))
#'   save_hte(res, sub_var = "sex", panel = "importance",
#'            save = list(filename = file.path(tempdir(), "Supplementary Figure 5")))
#' }
#'
#' @export
save_hte <- function(x,
                     sub_var,
                     panel      = c("auto", "importance", "cate", "none"),
                     name_map   = NULL,
                     sub_args   = list(show_n = TRUE, fixed_size = TRUE,
                                       row_height = 0.5,
                                       ci_shape = c("normal", "summary")),
                     imp_args   = list(mode = "bar_per2",
                                       per_position = c(0.26, 0.08, 0.93, 0.93),
                                       labs_args = list(x = "Variable importance",
                                                        y = NULL),
                                       label_args = list(min_per = 0.04)),
                     cate_args  = list(),
                     top_height = NULL,
                     color      = NULL,
                     save       = list()) {
  name_map <- .causal_name_map(name_map, !missing(name_map))

  if (!inherits(x, "hte_res"))
    stop("`x` must be an `hte_res` object from get_hte().", call. = FALSE)
  if (!is.character(sub_var) || length(sub_var) != 1L || is.na(sub_var) ||
      !nzchar(sub_var))
    stop("`sub_var` must be a single column name.", call. = FALSE)
  panel <- match.arg(panel)
  if (!is.null(top_height) &&
      (!is.numeric(top_height) || length(top_height) != 1L ||
       !is.finite(top_height) || top_height <= 0))
    stop("`top_height` must be `NULL` or a single positive height in inches.",
         call. = FALSE)
  if (!is.null(color)) {
    color <- tryCatch(UtilsR::pal_get(color), error = function(e)
      stop("`color`: ", conditionMessage(e), call. = FALSE))
    if (!is.character(color) || length(color) < 9L)
      stop("`color` must be `NULL`, a palette name of UtilsR::pal_get() or a ",
           "colour vector, of at least 9 colours.", call. = FALSE)
  }
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("Package 'patchwork' is required for save_hte().", call. = FALSE)

  # A partial list changes only the fields it names; `x`, `sub_var`,
  # `name_map` and `save` belong to save_hte() itself
  usage    <- formals(save_hte)
  sub_args <- .merge_named_arg(
    sub_args, eval(usage$sub_args), "sub_args",
    setdiff(names(formals(plt_hte_sub)), c("x", "sub_var", "name_map", "save", "...")))
  cate_args <- .merge_named_arg(
    cate_args, list(), "cate_args",
    setdiff(names(formals(plt_hte_cate)), c("x", "save")))

  imp <- x$importance
  if (panel == "auto") {
    top3  <- utils::head(imp$variable[order(-imp$importance)], 3L)
    panel <- if (sub_var %in% top3) "importance" else "cate"
  }
  if (panel == "importance") {
    if (!requireNamespace("MLR", quietly = TRUE))
      stop("Package 'MLR' is required for the importance bars of save_hte(); ",
           "install it with remotes::install_github(\"HUI950319/MLR\"), ",
           "or use `panel = \"cate\"`.", call. = FALSE)
    imp_args <- .merge_named_arg(
      imp_args, eval(usage$imp_args), "imp_args",
      setdiff(names(formals(MLR::plt_bar_per)), c("data", "name_map", "add_name", "save")))
  }

  # One palette colours the three plots, at the positions the manuscripts
  # take from an 11-colour diverging palette whose sixth colour is the light
  # middle; a colour named in `sub_args`, `imp_args` or `cate_args` wins
  if (!is.null(color)) {
    if (!"box_col" %in% names(sub_args)) sub_args$box_col <- color[c(3L, 9L)]
    if (panel == "importance" && !"bar_per_palette" %in% names(imp_args))
      imp_args$bar_per_palette <- list(color[5:3], color[7:9])
    if (!"color" %in% names(cate_args)) cate_args$color <- color[c(9L, 3L)]
  }

  # Two-line headers and axis title for a difference of survival
  # probabilities, written as plt_hte_sub() writes them on one line
  a       <- attr(x, "analysis")
  measure <- if (is.null(sub_args[["measure"]])) "diff" else sub_args[["measure"]][1L]
  pct     <- sub_args[["axis_args"]][["percent"]]
  pct     <- is.null(pct) || isTRUE(pct)
  labels <- .hte_sub_labels(a, match.arg(measure, c("diff", "ratio", "OR")),
                            pct, ci_label = "(95% CI)")
  header <- labels$header
  # The waterfall reads in percentage points when the forest plot does
  # (paper-pac PTC distant metastasis papers 11-20 had 0.025 over 2.5%,
  # 2026-12-06); a `percent` in `cate_args` wins
  if (!"percent" %in% names(cate_args)) cate_args$percent <- labels$percent
  if (identical(a$outcome_type, "survival") && !identical(a$target, "RMST") &&
      identical(measure, "diff")) {
    ref  <- setdiff(levels(factor(x$data[[a$cat_var]])), a$treated)[1L]
    arms <- .hte_arm_names(a$cat_var, a$treated, ref)
    t_y  <- format(a$time / 12)
    two  <- list(
      header_list = list(count  = sprintf("N\n(%s / %s)", arms[1L], arms[2L]),
                         effect = sub(" difference", "\ndifference", header, fixed = TRUE)),
      xlab = sprintf("Difference in %s-year DSS%s,\n%s \u2212 %s", t_y,
                     if (pct) " (%)" else "", arms[1L], arms[2L]))
    sub_args <- utils::modifyList(two, sub_args, keep.null = TRUE)
  }
  # NULL selects the ordinary one-line effect heading, including when it
  # explicitly replaces the two-line survival heading.
  heads <- sub_args[["header_list"]]
  if (is.null(heads) ||
      (is.list(heads) && !is.data.frame(heads) && is.null(heads[["effect"]]))) {
    sub_args$header_list$effect <- header
  }

  # `x` goes in by name, so the calls do not carry the whole result
  p_sub <- do.call(plt_hte_sub,
                   c(list(quote(x), sub_var = sub_var, name_map = name_map),
                     sub_args))
  rng <- NULL
  sz  <- attr(p_sub, "plot_size")
  if (panel == "importance") {
    p_top <- do.call(MLR::plt_bar_per,
                     c(list(quote(imp), name_map = name_map), imp_args))
    w_pad <- 0.5
    # The bars take 0.52 of the page width, at least 4.1 in: a fixed 4.1 in
    # made a wide page a flat one (author, 2026-12-04, who preferred paper-pac
    # FTC M1 paper 6 at 5 in on a 9.6 in page)
    h_of  <- function(w) max(4.1, round(0.52 * w, 1))
  } else if (panel == "cate") {
    p_top <- do.call(plt_hte_cate, c(list(quote(x)), cate_args))
    rng   <- attr(p_top, "cate_range")
    p_top <- p_top + ggplot2::labs(caption = NULL)
    # the waterfall's axis title and tick labels push the forest plot right
    w_pad <- 1.2
    # 0.43 of the page width, at least 3.6 in, as FTC M1 papers 3 and 4 were
    # set by hand (4.5 and 4.6 in on 10.2 and 10.8 in pages; author, 2026-12-04)
    h_of  <- function(w) max(3.6, round(0.43 * w, 1))
  }

  if (panel == "none") {
    p    <- p_sub
    size <- c(width = sz[[1L]], height = sz[[2L]])
  } else {
    stack <- function(h_top) {
      p <- (p_top + p_sub +
              patchwork::plot_layout(ncol = 1, heights = c(h_top, sz[[2L]])) &
              ggplot2::theme(plot.margin = ggplot2::margin(20, 5.5, 5.5, 20)))
      p <- UtilsR::fmt_strip(p, strip = FALSE)
      UtilsR::fmt_tag(p, label_position = "tl-out")
    }
    # At least the width the stacked panels take: a two-line axis title and
    # wide ticks of the top panel pushed the forest plot past a page of its
    # width plus `w_pad`, cutting off the right border of the waterfall and
    # the last tick of the forest axis (paper-pac PTC distant metastasis
    # papers 11, 12 and 20, 2026-12-06)
    width <- max(sz[[1L]] + w_pad, .hte_stack_width(stack(1)))
    h_top <- if (is.null(top_height)) h_of(width) else top_height
    p     <- stack(h_top)
    size  <- c(width = width, height = h_top + sz[[2L]] + 0.6)
  }
  attr(p, "plot_size")  <- size
  attr(p, "cate_range") <- rng
  if (!is.null(save) && length(save) > 0L) {
    if (!requireNamespace("RegR", quietly = TRUE))
      stop("Package 'RegR' is required for a non-empty `save`.", call. = FALSE)
    save <- .hte_paper_fill(save, x)
    if (is.null(save[["width"]]))  save$width  <- size[[1L]]
    if (is.null(save[["height"]])) save$height <- size[[2L]]
    do.call(RegR::save_plt, c(list(plot = p), save))
  }
  p
}

# The width in inches, rounded up to 0.1 in, that a patchwork of a pinned
# forest plot takes: its columns are fixed but for the null widths of free
# panels. Measured on a null PDF device, the metrics RegR::save_plt() writes
# with, handing back the device that was current.
#' @keywords internal
#' @noRd
.hte_stack_width <- function(p) {
  prev <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(dev)
    if (prev > 1L) grDevices::dev.set(prev)
  })
  w <- sum(grid::convertWidth(patchwork::patchworkGrob(p)$widths, "in",
                              valueOnly = TRUE))
  ceiling(10 * w - 1e-8) / 10
}

# A bare `save$filename` label ("Supplementary Figure 13") is completed from
# RegR::set_paper() into the heterogeneity sentence of the manuscripts, "...
# Heterogeneity analysis of the effect of <treat> on <outcome> based on causal
# survival forest", naming the forest get_hte() recorded. RegR is a Suggests
# package, already required for a non-empty `save`; its sentences are reached
# through `RegR:::`, as plt_hte_sub() reaches its SEER labels.
.hte_paper_fill <- function(save, x) {
  if (!is.list(save) || !RegR:::.paper_is_label(save[["filename"]])) {
    return(save)
  }
  forest <- attr(x, "analysis", exact = TRUE)[["forest"]]
  learner <- if (is.null(forest)) NULL else switch(
    forest,
    causal_survival_forest = "causal survival forest",
    causal_forest          = "causal forest",
    NULL)
  if (is.null(learner)) {
    stop(sprintf(paste0(
      "save_hte(): \"%s\" is a bare label, but this result does not record ",
      "its forest; write the full name."), save[["filename"]][[1L]]),
      call. = FALSE)
  }
  RegR:::.paper_fill(save, "filename", "hte", caller = "save_hte()",
                     learner = learner)
}
