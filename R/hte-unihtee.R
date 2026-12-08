# =============================================================================
# hte-unihtee.R -- effect-modifier screening by univariate TEM-VIP projections
# =============================================================================
#
# Architecture:
#
#   L1  get_hte_unihtee()  validate, obtain per-row AIPW arm scores from a
#                          causal forest (get_hte()) or from cross-fitted
#                          GLMs, then regress one pseudo-outcome per measure
#                          on each candidate alone
#   L1  plt_hte_unihtee()  bar / volcano of the table, or one panel per
#                          candidate with its projection line
#   L2  .uni_glm_fit()     cross-fitted propensity and per-arm outcome GLMs
#   L2  .uni_project()     the projection on one candidate, shared by the
#                          table and its plotted line
#   L2  .uni_draw()        construct plots from prepared data without forests
#
# =============================================================================

# Cross-fitted nuisances for method = "glm": a logistic propensity model and
# one outcome GLM per arm, each predicted on the fold it was not fitted on.
# Folds are drawn within each arm so every training set holds both arms; the
# caller sets the seed and restores the RNG.
#' @keywords internal
#' @noRd
.uni_glm_fit <- function(data, covars, W, Y, family, folds, ps_trim) {
  n    <- length(W)
  fold <- integer(n)
  for (a in 0:1) fold[W == a] <- sample(rep_len(seq_len(folds), sum(W == a)))
  rhs <- .sens_quote_names(covars)
  dd  <- data[covars]
  if (any(covars %in% c(".", "...") | grepl("^\\.\\.[0-9]+$", covars))) {
    rhs <- paste0(".uni_x", seq_along(covars))
    names(dd) <- rhs
  }
  response <- tail(make.unique(c(names(dd), ".w", ".y")), 2L)
  dd[[response[1L]]] <- W
  dd[[response[2L]]] <- Y
  e <- mu1 <- mu0 <- numeric(n)
  fit_predict <- function(rows, response, family, role) {
    context <- sprintf("Fold %d %s", k, role)
    y <- dd[[response]][rows]
    if (family$family == "binomial" && length(unique(y)) < 2L)
      stop(sprintf("%s needs both events and non-events in its training rows.",
                   context), call. = FALSE)
    for (j in seq_along(covars)) {
      if (is.factor(dd[[j]]) || is.character(dd[[j]])) {
        seen <- unique(as.character(dd[[j]][rows]))
        if (length(seen) < 2L || any(!as.character(te[[j]]) %in% seen))
          stop(sprintf("%s: column `%s` has fewer than two training levels or an unseen validation level.",
                       context, covars[j]), call. = FALSE)
      }
    }
    notes <- character()
    result <- tryCatch(withCallingHandlers({
      fit <- stats::glm(stats::reformulate(rhs, response), family = family,
                         data = dd[rows, , drop = FALSE])
      if (!isTRUE(fit$converged))
        stop("GLM did not converge.", call. = FALSE)
      pred <- stats::predict(fit, te, type = "response")
      if (length(attr(pred, "non-estim")))
        stop("GLM returned non-estimable validation predictions.", call. = FALSE)
      if (length(pred) != nrow(te) || any(!is.finite(pred)))
        stop("GLM returned non-finite or incomplete predictions.", call. = FALSE)
      pred
    }, warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e)
      stop(sprintf("%s: %s", context, conditionMessage(e)), call. = FALSE))
    for (note in unique(notes))
      warning(sprintf("%s: %s", context, note), call. = FALSE)
    result
  }
  for (k in seq_len(folds)) {
    tr <- fold != k
    te <- dd[!tr, , drop = FALSE]
    e[!tr] <- fit_predict(tr, response[1L], stats::binomial(), "propensity")
    mu1[!tr] <- fit_predict(tr & W == 1L, response[2L], family, "treated outcome")
    mu0[!tr] <- fit_predict(tr & W == 0L, response[2L], family, "control outcome")
  }
  list(e = pmin(pmax(e, ps_trim), 1 - ps_trim), mu1 = mu1, mu0 = mu0,
       n_clip = sum(e < ps_trim | e > 1 - ps_trim))
}

# Least-squares projection of a pseudo-outcome `phi` on one candidate `x`
# (numeric, or 0/1 for a binary candidate). Continuous designs are centered
# and scaled internally; the table reports the slope per SD and the plot
# restores the original x scale, with the same rows, weights and covariance.
# With `beyond` (survival) a continuous candidate keeps the values both arms
# reach among patients followed past `time`, and a binary one needs both
# levels in both arms there, as .hte_dr_var() does. Returns the fit, its
# covariance, the rows used, the candidate's SD and range, or `why`.
#' @keywords internal
#' @noRd
.uni_project <- function(x, phi, W, wt, cl, beyond, cont) {
  if (!is.null(beyond)) {
    beyond <- beyond & wt > 0
    if (cont) {
      x1  <- x[beyond & W == 1 & !is.na(x)]
      x0  <- x[beyond & W == 0 & !is.na(x)]
      lim <- if (length(x1) && length(x0))
        c(max(min(x1), min(x0)), min(max(x1), max(x0))) else c(Inf, -Inf)
      x[!is.na(x) & (x < lim[1L] | x > lim[2L])] <- NA
    } else if (!all(vapply(0:1, function(l)
      any(beyond & W == 1 & x %in% l) && any(beyond & W == 0 & x %in% l),
      logical(1L))))
      return(list(why = "a level has no patient in one arm followed past `time`"))
  }
  i <- which(!is.na(x) & is.finite(phi) & wt > 0)
  enough <- if (cont) length(unique(x[i])) >= 3L else
    all(vapply(0:1, function(l) sum(x[i] == l & W[i] == 1) >= 2 &&
                 sum(x[i] == l & W[i] == 0) >= 2, logical(1L)))
  if (!enough)
    return(list(why = if (cont) "fewer than three distinct values remain"
                else "a level has fewer than two patients in one arm"))
  unit <- if (cont) max(abs(x[i])) else 1
  if (unit >= sqrt(.Machine$double.xmin) && unit <= sqrt(.Machine$double.xmax))
    unit <- 1
  sd <- if (cont)
    sqrt(stats::cov.wt(cbind(x[i] / unit), wt[i])$cov[1L, 1L]) * unit else NA_real_
  center <- if (cont) stats::weighted.mean(x[i], wt[i]) else 0
  scale <- if (cont) sd else 1
  if (cont && (!is.finite(sd) || sd <= 0 || !is.finite(center)))
    return(list(why = "the candidate has no finite positive scale"))
  fit <- tryCatch(stats::lm(p ~ x, weights = w,
                   data = data.frame(p = phi[i], x = (x[i] - center) / scale,
                                     w = wt[i])), error = identity)
  if (inherits(fit, "error")) return(list(why = conditionMessage(fit)))
  if (fit$rank < 2L || fit$df.residual <= 0L ||
      (length(cl) && length(unique(cl[i])) < 2L))
    return(list(why = "the regression is rank deficient or has too few clusters"))
  if (length(cl)) {
    # HC3 inverts I - H for each cluster; this requires the design left
    # after deleting that cluster to retain both intercept and slope.
    ranges <- vapply(split(x[i], cl[i]), range, numeric(2L))
    lo <- order(ranges[1L, ])
    hi <- order(ranges[2L, ], decreasing = TRUE)
    left_lo <- rep(ranges[1L, lo[1L]], ncol(ranges))
    left_hi <- rep(ranges[2L, hi[1L]], ncol(ranges))
    left_lo[lo[1L]] <- ranges[1L, lo[2L]]
    left_hi[hi[1L]] <- ranges[2L, hi[2L]]
    if (any(left_lo == left_hi))
      return(list(why = "deleting a cluster removes all candidate variation needed for HC3"))
  }
  V <- .hte_vcov_hc3(fit, if (length(cl)) cl[i])
  if (inherits(V, "error")) return(list(why = conditionMessage(V)))
  list(fit = fit, V = V, i = i, range = range(x[i]), sd = sd,
       center = center, scale = scale)
}


# Construct returned plots in an environment containing only plot data.
# Evaluating the specification releases promises to the analysis frame.
#' @keywords internal
#' @noRd
.uni_draw <- function(spec) {
  force(spec)
  with(spec, {
    if (type != "dep") {
      # About 10 caption characters fit per inch of the 6.5-inch figure, as in
      # plt_hte_dep().
      wrap <- function(s) paste(strwrap(s, width = 65L), collapse = "\n")
      if (type == "bar") {
        pd$label <- factor(pd$label, levels = pd$label[order(
          if (rel) log(pd$estimate) else pd$estimate)])
        p <- ggplot2::ggplot() +
          ggplot2::geom_col(data = pd, ggplot2::aes(x = estimate, y = label,
                                                    fill = sig), width = 0.7) +
          ggplot2::geom_errorbar(data = pd, ggplot2::aes(xmin = conf.low,
                                                         xmax = conf.high,
                                                         y = label),
                                 width = 0.25, orientation = "y") +
          ggplot2::geom_vline(xintercept = null, colour = "grey40") +
          ggplot2::scale_fill_manual(values = cols, name = NULL) +
          ggplot2::labs(x = xlab, y = NULL, title = title,
                        caption = wrap(sprintf("Bars: estimate with %g%% CI; coloured: BH p.adj < %g",
                                               conf, sig_level)))
        size <- c(6.5, max(3, 1.2 + 0.35 * nrow(pd)))
      } else {
        p <- ggplot2::ggplot() +
          ggplot2::geom_vline(xintercept = null, colour = "grey40")
        if (any(pass))
          p <- p + ggplot2::geom_hline(yintercept = p_cut,
                                       linetype = 2, colour = "grey40")
        p <- p +
          ggplot2::geom_point(data = pd, ggplot2::aes(x = estimate, y = neglog10p,
                                                      colour = sig), size = 2.5) +
          ggplot2::geom_text(data = pd[pd$sig != "n.s.", , drop = FALSE],
                             ggplot2::aes(x = estimate, y = neglog10p,
                                          label = display),
                             vjust = -0.8, size = 3.2) +
          ggplot2::scale_colour_manual(values = cols, name = NULL) +
          # room above the top point for its label
          ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.12))) +
          ggplot2::labs(x = xlab, y = "-log10(p)", title = title,
                        caption = wrap(sprintf("Coloured and labelled: BH p.adj < %g%s",
                                               sig_level, if (any(pass))
                                                 "; dashed: the largest raw p that passes" else "")))
        size <- c(6.5, 5)
      }
      if (rel) p <- p + ggplot2::scale_x_log10()
      p <- p + UtilsR::theme_my(base_rect_size = 1.5)
    } else {
      plots <- Map(function(b, r) {
        label <- b$label
        cont <- b$cont
        ln <- b$ln
        sc <- b$sc
        bn <- b$bn
        q  <- ggplot2::ggplot(data.frame(panel = label)) +
          ggplot2::geom_hline(yintercept = 0, colour = "grey75") +
          ggplot2::geom_hline(yintercept = mid, linetype = 2)
        if (!is.null(ln)) {
          q <- q + if (cont) list(
            ggplot2::geom_ribbon(data = ln, ggplot2::aes(x = x, ymin = conf.low,
                                                         ymax = conf.high),
                                 fill = "firebrick", alpha = 0.15),
            ggplot2::geom_line(data = ln, ggplot2::aes(x = x, y = estimate),
                               colour = "firebrick", linewidth = 0.8)) else
            ggplot2::geom_pointrange(data = ln, ggplot2::aes(x = x, y = estimate,
                                                             ymin = conf.low,
                                                             ymax = conf.high),
                                     colour = "firebrick")
        }
        if (!is.null(sc)) {
          q  <- q + ggplot2::geom_line(data = sc, ggplot2::aes(x = x, y = spline),
                                       colour = "grey30", linetype = "longdash",
                                       linewidth = 0.7)
        }
        if (!is.null(bn)) {
          q <- q + ggplot2::geom_pointrange(
            data = bn, ggplot2::aes(x = x, y = estimate, ymin = conf.low,
                                    ymax = conf.high),
            colour = "grey20", size = 0.3)
        }
        q + ggplot2::facet_wrap(~panel) +
          ggplot2::labs(x = b$xlab, y = ylab) +
          UtilsR::theme_my(base_rect_size = 1.5) +
          ggplot2::coord_cartesian(ylim = r)
      }, built, rng)
      caption <- paste(c(
        sprintf("red: projection on the candidate with %g%% CI (level means for a binary one)",
                conf),
        if (has_spline) sprintf("grey dashed: natural spline, df = %d",
                                spline_df),
        if (has_bins) sprintf("grey points: pseudo-outcome mean per quantile bin with %g%% CI",
                              conf),
        sprintf("dashed: mean pseudo-outcome%s", if (rel) "" else " (ATE)")),
        collapse = "; ")
      caption <- paste0(toupper(substr(caption, 1L, 1L)), substring(caption, 2L))
      ncol <- min(3L, length(plots))
      size <- if (length(plots) == 1L) c(5, 4.2) else
        c(3.4 * ncol + 0.6, 3 * ceiling(length(plots) / ncol) + 0.8)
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
    attr(p, "plot_size") <- stats::setNames(size, c("width", "height"))
    p
  })
}


# ---- L1 public entry point -------------------------------------------------

#' Screen effect modifiers by univariate TEM-VIP projections
#'
#' For each candidate covariate \eqn{W_j}, estimates the treatment effect
#' modifier variable importance parameter (TEM-VIP) of Boileau et al. (2025)
#' -- the parameter of the `unihtee` package -- with a confidence interval
#' and a Benjamini-Hochberg adjusted p-value. It is the least-squares slope of
#' the conditional average treatment effect (CATE) projected on \eqn{W_j}
#' alone,
#' \deqn{\Psi_j = \mathrm{Cov}[\tau(X), W_j] / \mathrm{Var}[W_j],}
#' estimated by regressing cross-fitted AIPW pseudo-outcomes on \eqn{W_j}.
#' The doubly robust scores come from the causal forest of [get_hte()]
#' (`method = "grf"`) or from cross-fitted generalized linear models
#' (`method = "glm"`). The `unihtee` package itself is not used.
#'
#' @param data A data frame holding every column named below. The output
#'   column names `.ps`, `.mu1`, `.mu0`, `.score_diff`, `.score_ratio`,
#'   `.score_OR`, `.cate` and `.dr_score` are reserved; rename any existing
#'   columns with these names before calling. Analysis columns must be
#'   one-dimensional numeric, logical, factor or character vectors. Haven
#'   labels are removed for analysis and SPSS user-missing values become `NA`;
#'   other classed numeric storage (such as `integer64`) and infinite values
#'   must be converted explicitly before calling.
#'   Formula-special column names are handled internally and retained in output.
#'   Continuous diagnostics rescale extreme units internally without changing
#'   the reported or plotted scales. Failed projections retain other candidates.
#' @param cat_var Length-1 character. The binary exposure column, coded as in
#'   [get_hte()]: `0`/`1`, logical, or a two-level factor or character column
#'   whose second level is the treated arm. It must not be an outcome column.
#' @param tree_var Character vector of the candidate modifiers, one table
#'   row each, or `NULL` (default) for every `adj_var` column. A numeric
#'   column with more than two distinct values is a continuous candidate; any
#'   column with exactly two values (numeric, logical, factor or character) is
#'   binary. Categorical columns with three or more levels, constant columns
#'   and `cat_var` itself are rejected.
#' @param adj_var Character vector of covariates the nuisance models condition
#'   on. The models adjust for the union of `adj_var` and `tree_var`, so
#'   every candidate is adjusted for.
#' @param surv Outcome selector, as in [get_hte()]: `TRUE` (default) for the
#'   survival columns `time` and `DSS` (`method = "grf"` only), or a single
#'   continuous or 0/1 binary outcome column.
#' @param method Where the AIPW scores come from. `"grf"` (default) fits one
#'   [get_hte()] forest and uses its out-of-bag scores; `"glm"` fits a
#'   logistic propensity model and one outcome GLM per arm (Gaussian or
#'   binomial) by `glm_args$folds`-fold cross-fitting, with no forest.
#' @param measure Character vector, any of `"diff"` (default), `"ratio"` and
#'   `"OR"`, on the outcome scales of [get_hte()]: for a survival probability
#'   `"ratio"` and `"OR"` refer to the event risk \eqn{1 - S(t)}. `"OR"` is
#'   skipped, with a message, for a continuous outcome or RMST.
#' @param conf_level Confidence level of the Wald intervals. Default `0.95`.
#' @param time Time point of a survival outcome, as in [get_hte()]. Default
#'   `120`. Only accepted with `surv = TRUE`.
#' @param grf_args Named list forwarded to [get_hte()] and so to grf, for
#'   example `num.trees`. Without `seed`, `seed` below is used. Non-empty
#'   arguments are accepted only for `method = "grf"`. Arm scores reuse the
#'   OOB predictions from `get_hte()` when the forest cache is disabled;
#'   the returned forest retains the requested cache setting.
#' @param glm_args Named list for `method = "glm"`; partial overrides keep the
#'   other defaults. Non-empty arguments are accepted only for this method.
#'   \describe{
#'     \item{`folds`}{Whole number from 2 to 100, default `5`: cross-fitting
#'       folds, drawn within each arm.}
#'     \item{`ps_trim`}{Number in \eqn{[0, 0.5)}, default `0.01`: propensities
#'       are clipped to \eqn{[ps\_trim, 1 - ps\_trim]}, with a warning that
#'       counts the clipped rows.}
#'   }
#'   Each training fold must support its factor levels and, for a binomial
#'   model, contain events and non-events. An unestimable fold, failed GLM or
#'   non-finite or non-estimable prediction stops with the fold and model role identified;
#'   folds are not redrawn and no fallback model is substituted.
#' @param seed Nonnegative whole number, default `123`. It draws the
#'   cross-fitting folds (the global random-number state is restored
#'   afterwards) or seeds the forest when `grf_args` has no `seed`. The
#'   analysis metadata records the seed actually used, including an override
#'   in `grf_args`.
#' @param verbose Logical. `TRUE` reports dropped incomplete rows. Default
#'   `FALSE`.
#'
#' @section Estimate and scale:
#' A continuous candidate gets the slope per standard deviation of the
#' candidate (`contrast = "+1 SD"`; weighted by the forest's observation
#' weights when `grf_args` sets `sample.weights`), so candidates are
#' comparable within one table. A binary candidate gets the difference
#' between its second and first level (`contrast`, for example `"M vs F"`;
#' factor levels, otherwise sorted values), which is the same slope per
#' unit of a 0/1 indicator. `"diff"` projects \eqn{\tau(X)} itself. `"ratio"`
#' and `"OR"` project the log risk (or mean) ratio and log odds ratio
#' \eqn{\log \mu_1(X) - \log \mu_0(X)} and \eqn{\mathrm{logit}\,\mu_1(X) -
#' \mathrm{logit}\,\mu_0(X)}, through the pseudo-outcome
#' \eqn{\log \hat\mu_1 - \log \hat\mu_0 + (\Gamma_1 - \hat\mu_1) / \hat\mu_1 -
#' (\Gamma_0 - \hat\mu_0) / \hat\mu_0} (with \eqn{\hat\mu_a(1 - \hat\mu_a)} for
#' the odds), where \eqn{\Gamma_a} are the arm-specific AIPW scores.
#' As in [get_hte()], `estimate` and the interval are then exponentiated --
#' the factor by which the ratio changes per SD or between the two levels --
#' while `std.error` stays on the log scale. Rows whose arm prediction falls
#' outside the range a log ratio or log odds needs are left out of that
#' measure, with a warning. Predictions within square-root machine precision
#' of a boundary also warn (relative to the largest arm mean for continuous
#' outcomes or RMST), without clipping or removing them. Non-finite scores
#' and zero or non-finite exponentiated estimates or bounds are reported;
#' these warnings do not change the scores or the estimation formula.
#' Survival candidates keep only values (continuous)
#' or require levels (binary) that both arms reach among positive-weight
#' patients followed past `time`, as `p_het` in [get_hte()] does.
#'
#' Standard errors are HC3 heteroskedasticity-robust (cluster-robust with
#' `grf_args$clusters`) errors of the least-squares slope, so for
#' `method = "grf"` and `"diff"` the row of a continuous candidate equals
#' `grf::best_linear_projection(res$fit, A = x / sd(x))` on the [get_hte()]
#' forest. `p.adj` is Benjamini-Hochberg across the candidates of one
#' measure. A candidate is reported as `NA` with a warning if deleting any
#' positive-weight cluster removes all of its variation, making HC3 undefined.
#' A failed or non-finite HC3 covariance also makes only that candidate
#' unavailable; valid candidates and average-effect results are retained.
#'
#' @section Reading the table:
#' Each \eqn{\Psi_j} is marginal, not partial: a covariate correlated with a
#' true modifier gets a nonzero slope of its own. It is also linear: a
#' U-shaped modification can have a true slope of zero. [get_hte()] tests the
#' same univariate projection without the linearity -- `$importance$p_het`
#' uses a natural spline with 2 degrees of freedom and a joint test of all
#' levels of a categorical covariate -- and on a [get_hte()] result
#' `plt_hte_dep(res, display = "dr", dr_args = list(spline_df = 1))` draws
#' the straight line whose slope, per unit of the covariate, is the
#' `"diff"` estimate here divided by `sd`. [plt_hte_unihtee()] draws the
#' table and these lines, with a spline beside each line to show what the
#' slope leaves out. The table screens candidates; it
#' does not confirm modifiers, and on observational data its ranking also
#' reflects how well `adj_var` captures confounding.
#'
#' Compared with `unihtee::unihtee()`, the estimand and the one-step
#' estimator are the same, but the nuisance models differ (a forest or
#' per-arm GLMs instead of one main-effects GLM, which makes unihtee's
#' plug-in estimate exactly zero), the standard error is the least-squares
#' influence function rather than one built on that plug-in estimate, and
#' continuous outcomes are not rescaled to \eqn{[0, 1]}, so `"ratio"` is a
#' ratio of means.
#'
#' @return A list of class `c("hte_unihtee", "list")`, printed as the
#'   effect-modifier table, of
#'   \describe{
#'     \item{`vip`}{Tibble with one row per candidate and measure, sorted by
#'       `p.value` within each measure: `variable`, `type` (`"continuous"` or
#'       `"binary"`), `contrast`, `n` (rows in the regression), `sd` (the
#'       candidate's SD, `NA` for binary), `measure`, `estimate`,
#'       `std.error`, `conf.low`, `conf.high`, `p.value` and `p.adj`.}
#'     \item{`data`}{The rows analysed plus `.ps` (propensity), `.mu1` and
#'       `.mu0` (predicted outcome under each arm, on the survival scale for
#'       a survival outcome) and one `.score_<measure>` pseudo-outcome per
#'       measure. With `method = "grf"` it also holds the [get_hte()] columns
#'       `.cate` and `.dr_score` (equal to `.score_diff`).}
#'     \item{`hte`}{With `method = "grf"`, the [get_hte()] result the scores
#'       come from, so its forest can be reused without refitting, for
#'       example by [plt_hte_sub()]; `NULL` with `method = "glm"`.}
#'   }
#'   Analysis metadata is attached as `attr(x, "analysis")`, including the
#'   covariates adjusted for and the arguments of the backend. The named
#'   `candidate_levels` list stores levels for binary candidates and `NULL`
#'   for continuous candidates, avoiding a copy of every unique numeric value.
#'
#' @references
#' Boileau P, Leng N, Hejazi NS, van der Laan M, Dudoit S (2025). A
#' nonparametric framework for treatment effect modifier discovery in high
#' dimensions. \emph{Journal of the Royal Statistical Society Series B}
#' 87(1):157-185.
#'
#' Hines O, Diaz-Ordaz K, Vansteelandt S (2022). Variable importance measures
#' for heterogeneous causal effects. arXiv:2204.06030.
#'
#' @seealso [plt_hte_unihtee()] to plot the result; [get_hte()] for the
#'   forest, its spline test `p_het` and subgroup effects; [plt_hte_dep()]
#'   for the doubly robust curves; [get_hte_select()] for benefit-score
#'   variable selection.
#'
#' @examplesIf requireNamespace("sandwich", quietly = TRUE)
#' set.seed(1)
#' n <- 600
#' d <- data.frame(w1 = rnorm(n), w2 = rnorm(n), w3 = rnorm(n),
#'                 sex = factor(sample(c("F", "M"), n, replace = TRUE)))
#' d$a <- rbinom(n, 1, plogis(0.5 * d$w1))
#' d$y <- d$w1 + d$w2 + d$a * (d$w3 + (d$sex == "M")) + rnorm(n)
#'
#' # Forest-free screening: per-arm GLMs, 5-fold cross-fitting
#' get_hte_unihtee(d, cat_var = "a", adj_var = c("w1", "w2", "w3", "sex"),
#'                 surv = "y", method = "glm")$vip
#'
#' \donttest{
#' if (requireNamespace("grf", quietly = TRUE)) {
#'   # Scores from the get_hte() causal forest
#'   res <- get_hte_unihtee(d, cat_var = "a", adj_var = c("w1", "w2", "w3", "sex"),
#'                          surv = "y", grf_args = list(num.trees = 500))
#'   res$vip
#' }
#' }
#'
#' @export
get_hte_unihtee <- function(data,
                            cat_var,
                            tree_var   = NULL,
                            adj_var    = NULL,
                            surv       = TRUE,
                            method     = c("grf", "glm"),
                            measure    = "diff",
                            conf_level = 0.95,
                            time       = 120,
                            grf_args   = list(),
                            glm_args   = list(),
                            seed       = 123,
                            verbose    = FALSE) {

  method  <- match.arg(method)
  if (method == "glm" && length(grf_args))
    stop("Non-empty `grf_args` apply only to method = \"grf\".", call. = FALSE)
  if (method == "grf" && length(glm_args))
    stop("Non-empty `glm_args` apply only to method = \"glm\".", call. = FALSE)
  measure <- .HTE_MEASURES[.HTE_MEASURES %in%
                             match.arg(measure, .HTE_MEASURES, several.ok = TRUE)]
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("`conf_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  seed <- .hte_select_count(seed, "seed", 0, .Machine$integer.max)
  if (!requireNamespace("sandwich", quietly = TRUE))
    stop("Package 'sandwich' is required for the robust standard errors.",
         call. = FALSE)
  if (!is.data.frame(data) || !nrow(data))
    stop("`data` must be a non-empty data frame.", call. = FALSE)
  if (anyNA(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data)))
    stop("`data` must have unique, non-empty column names.", call. = FALSE)
  reserved <- intersect(names(data), c(".ps", ".mu1", ".mu0", ".score_diff",
                                       ".score_ratio", ".score_OR", ".cate", ".dr_score"))
  if (length(reserved))
    stop(sprintf("`data` contains reserved output columns: %s. Rename them before calling.",
                 paste(reserved, collapse = ", ")), call. = FALSE)
  cat_var <- .sens_check_col(cat_var, data, "cat_var", n = 1L)
  if (length(cat_var) != 1L)
    stop("`cat_var` must name one exposure column.", call. = FALSE)
  adj_var <- setdiff(.sens_check_col(adj_var, data, "adj_var"), cat_var)
  tree_var <- .sens_check_col(tree_var, data, "tree_var")
  if (cat_var %in% tree_var)
    stop("`tree_var` must not include `cat_var`.", call. = FALSE)
  if (anyDuplicated(tree_var))
    stop("`tree_var` must not contain duplicates.", call. = FALSE)
  if (is.null(tree_var)) tree_var <- adj_var
  if (!length(tree_var))
    stop("Supply the candidate modifiers through `tree_var` or `adj_var`.",
         call. = FALSE)
  covars <- unique(c(adj_var, tree_var))
  is_surv <- isTRUE(surv)
  if (is_surv && method == "glm")
    stop("method = \"glm\" does not handle survival outcomes; use method = \"grf\", which fits a causal survival forest.",
         call. = FALSE)
  if (!is_surv && !missing(time))
    stop("`time` only applies to survival outcomes (`surv = TRUE`).",
         call. = FALSE)

  outcome_cols <- .sens_check_col(if (is_surv) c("time", "DSS") else surv,
                                  data, "surv", n = if (is_surv) 2L else 1L)
  if (cat_var %in% outcome_cols)
    stop("`cat_var` must not be an outcome column.", call. = FALSE)
  for (v in unique(c(cat_var, covars, outcome_cols))) {
    x <- data[[v]]
    if (inherits(x, "haven_labelled")) {
      na_values <- attr(x, "na_values", exact = TRUE)
      na_range <- attr(x, "na_range", exact = TRUE)
      x <- unclass(x)
      attributes(x) <- NULL
      user_na <- x %in% na_values
      if (length(na_range) == 2L)
        user_na <- user_na | (!is.na(x) & x >= na_range[1L] & x <= na_range[2L])
      x[user_na] <- NA
    }
    if (!is.null(dim(x)) ||
        !(is.factor(x) || (!is.object(x) &&
          (is.numeric(x) || is.logical(x) || is.character(x)))))
      stop(sprintf("Column `%s` has unsupported storage (%s); convert it to a numeric, logical, factor or character vector before calling.",
                   v, paste(class(x), collapse = "/")), call. = FALSE)
    if (is.numeric(x) && any(!is.na(x) & !is.finite(x)))
      stop(sprintf("Column `%s` contains infinite values; replace them before calling.",
                   v), call. = FALSE)
    if (is.factor(x) && anyNA(levels(x)))
      x <- droplevels(x, exclude = NA)
    data[[v]] <- x
  }

  # Candidate type and levels are fixed on the full data, before any fit.
  kind <- vapply(tree_var, function(v) {
    x <- data[[v]]
    if (!(is.numeric(x) || is.factor(x) || is.character(x) || is.logical(x)))
      stop(sprintf("`tree_var` column `%s` must be numeric, logical, factor or character.",
                   v), call. = FALSE)
    k <- length(unique(x[!is.na(x)]))
    if (k < 2L)
      stop(sprintf("`tree_var` column `%s` is constant.", v), call. = FALSE)
    if (k == 2L) return("binary")
    if (is.numeric(x)) return("continuous")
    stop(sprintf("`tree_var` column `%s` has %d levels, but a categorical candidate needs exactly two levels: code the others as 0/1 indicators, or read its joint test in get_hte()$importance$p_het.",
                 v, k), call. = FALSE)
  }, character(1L), USE.NAMES = FALSE)
  levs <- lapply(seq_along(tree_var), function(j) {
    if (kind[j] == "continuous") return(NULL)
    x <- data[[tree_var[j]]]
    if (is.factor(x)) levels(droplevels(x)) else
      as.character(sort(unique(x[!is.na(x)])))
  })

  # ---- AIPW arm scores -----------------------------------------------------
  if (method == "grf") {
    if (is.null(grf_args)) grf_args <- list()
    if (is.list(grf_args) && is.null(grf_args[["seed"]])) grf_args$seed <- seed
    res <- if (is_surv)
      get_hte(data, cat_var, adj_var = covars, surv = TRUE, measure = measure,
              conf_level = conf_level, time = time, grf_args = grf_args,
              keep_trees = TRUE, verbose = verbose) else
      get_hte(data, cat_var, adj_var = covars, surv = surv, measure = measure,
              conf_level = conf_level, grf_args = grf_args, keep_trees = TRUE,
              verbose = verbose)
    fit  <- res$fit
    an   <- attr(res, "analysis")
    d    <- res$data
    # get_hte() already computed the OOB CATE, even without a forest cache.
    if (is.null(fit$predictions)) fit$predictions <- matrix(d$.cate, ncol = 1L)
    s    <- .hte_arm_scores(fit)
    W    <- fit$W.orig
    e    <- fit$W.hat
    mu1  <- fit$Y.hat + (1 - e) * s$tau
    mu0  <- fit$Y.hat - e * s$tau
    g1   <- s$g1
    g0   <- s$g0
    wt   <- .hte_weights(fit)
    cl   <- fit$clusters
    type <- an$outcome_type
    target  <- an$target
    treated <- an$treated
    outcome <- an$outcome
    backend_args <- an$grf_args
    seed <- fit$seed
    beyond <- if (is_surv) {
      if (identical(target, "RMST")) d$time >= time else d$time > time
    }
    # get_hte() has already reported the skipped combination.
    if (type == "continuous" || identical(target, "RMST"))
      measure <- setdiff(measure, "OR")
  } else {
    if (!is.character(surv) || length(surv) != 1L || is.na(surv))
      stop("`surv` must be TRUE (columns `time` / `DSS`) or a single outcome column name.",
           call. = FALSE)
    outcome <- .sens_check_col(surv, data, "surv", n = 1L)
    if (outcome %in% covars)
      stop("`adj_var` / `tree_var` must not include the outcome column.",
           call. = FALSE)
    backend_args <- .merge_named_arg(glm_args, list(folds = 5L, ps_trim = 0.01),
                                     "glm_args")
    backend_args$folds <- .hte_select_count(backend_args$folds, "glm_args$folds",
                                            2, 100)
    pt <- backend_args$ps_trim
    if (!is.numeric(pt) || length(pt) != 1L || is.na(pt) || pt < 0 || pt >= 0.5)
      stop("`glm_args$ps_trim` must be a single number in [0, 0.5).",
           call. = FALSE)
    d  <- .sens_complete(data, c(cat_var, outcome, covars), verbose)
    tz <- .psw_treat(d[[cat_var]], cat_var, arg = "cat_var")
    W  <- tz$z
    treated <- tz$treated
    Y  <- d[[outcome]]
    if (is.logical(Y)) Y <- as.integer(Y)
    if (!is.numeric(Y))
      stop(sprintf("Outcome column `%s` must be numeric or logical; code a binary outcome as 0/1.",
                   outcome), call. = FALSE)
    u <- unique(Y)
    if (length(u) == 2L && !all(u %in% c(0, 1)))
      stop(sprintf("Outcome column `%s` has two values; code a binary outcome as 0/1.",
                   outcome), call. = FALSE)
    type <- if (all(u %in% c(0, 1))) "binary" else "continuous"
    if (min(sum(W == 1L), sum(W == 0L)) < 2L * backend_args$folds)
      stop("Each arm of `cat_var` needs at least 2 x `glm_args$folds` complete rows.",
           call. = FALSE)
    if ("OR" %in% measure && type == "continuous") {
      measure <- setdiff(measure, "OR")
      if (!length(measure))
        stop("`measure = \"OR\"` needs a binary outcome.", call. = FALSE)
      cli::cli_inform(c("i" = "Skipped {.val OR}: it needs an outcome probability."))
    }

    genv <- globalenv()
    old_seed <- if (exists(".Random.seed", envir = genv, inherits = FALSE))
      get(".Random.seed", envir = genv, inherits = FALSE)
    on.exit({
      if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = genv)
      else if (exists(".Random.seed", envir = genv, inherits = FALSE))
        rm(".Random.seed", envir = genv)
    }, add = TRUE)
    set.seed(seed)
    nu <- .uni_glm_fit(d, covars, W, Y,
                       if (type == "binary") stats::binomial() else stats::gaussian(),
                       backend_args$folds, pt)
    if (nu$n_clip)
      warning(sprintf("%d estimated propensit%s of `%s` fell outside [%s, %s] and %s clipped (`glm_args$ps_trim`).",
                      nu$n_clip, if (nu$n_clip == 1L) "y" else "ies", cat_var,
                      format(pt), format(1 - pt),
                      if (nu$n_clip == 1L) "was" else "were"), call. = FALSE)
    e   <- nu$e
    mu1 <- nu$mu1
    mu0 <- nu$mu0
    g1  <- mu1 + W / e * (Y - mu1)
    g0  <- mu0 + (1 - W) / (1 - e) * (Y - mu0)
    wt  <- rep(1, length(W))
    cl  <- NULL
    target <- NULL
    beyond <- NULL
  }

  # ---- Pseudo-outcome per measure --------------------------------------------
  event_risk <- identical(target, "survival.probability")
  scores <- lapply(stats::setNames(measure, measure), function(m) {
    if (m == "diff") return(g1 - g0)
    a1 <- mu1
    a0 <- mu0
    b1 <- g1
    b0 <- g0
    if (event_risk) {
      a1 <- 1 - mu1
      a0 <- 1 - mu0
      b1 <- 1 - g1
      b0 <- 1 - g0
    }
    ok <- is.finite(a1) & is.finite(a0) & a1 > 0 & a0 > 0 &
      (m == "ratio" | (a1 < 1 & a0 < 1))
    if (any(!ok))
      warning(sprintf("`%s`: %d of %d rows have an arm prediction outside the range a %s needs and are left out.",
                      m, sum(!ok), length(ok),
                      if (m == "ratio") "log ratio" else "log odds"),
              call. = FALSE)
    a1[!ok] <- NA_real_
    a0[!ok] <- NA_real_
    if (any(ok)) {
      tol <- sqrt(.Machine$double.eps) *
        if (type == "continuous" || identical(target, "RMST"))
          max(abs(c(a1[ok], a0[ok]))) else 1
      near <- pmin(a1[ok], a0[ok]) <= tol |
        (m == "OR" & pmax(a1[ok], a0[ok]) >= 1 - tol)
      if (any(near))
        warning(sprintf("`%s`: %d arm-prediction pairs are near a numerical boundary; relative-effect scores may be unstable. Predictions are unchanged.",
                         m, sum(near)), call. = FALSE)
    }
    if (m == "ratio")
      log(a1 / a0) + (b1 - a1) / a1 - (b0 - a0) / a0
    else stats::qlogis(a1) - stats::qlogis(a0) +
      (b1 - a1) / (a1 * (1 - a1)) - (b0 - a0) / (a0 * (1 - a0))
  })

  for (m in measure) {
    n_bad <- sum(is.infinite(scores[[m]]) | is.nan(scores[[m]]))
    if (n_bad)
      warning(sprintf("`%s`: %d non-finite pseudo-outcomes cannot enter the projections; inspect the arm predictions and propensities.",
                       m, n_bad), call. = FALSE)
  }

  # ---- One least-squares projection per candidate x measure ----------------
  # n, sd, and the slope with its HC3 standard error -- per SD for a
  # continuous candidate -- or NA with a warning.
  project <- function(j, phi, m) {
    cont <- kind[j] == "continuous"
    x    <- d[[tree_var[j]]]
    if (!cont) x <- match(as.character(x), levs[[j]]) - 1L
    pr <- .uni_project(x, phi, W, wt, cl, beyond, cont)
    if (!is.null(pr$why)) {
      warning(sprintf("`%s` (%s): %s; estimate set to NA.", tree_var[j],
                      m, pr$why), call. = FALSE)
      return(rep(NA_real_, 4L))
    }
    k <- (if (cont) pr$sd else 1) / pr$scale
    c(length(pr$i), pr$sd, stats::coef(pr$fit)[[2L]] * k,
      sqrt(pr$V[2L, 2L]) * k)
  }

  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  contrast <- ifelse(kind == "continuous", "+1 SD",
                     vapply(levs, function(l) paste(l[2L], "vs", l[1L]),
                            character(1L)))
  vip <- do.call(rbind, lapply(measure, function(m) {
    vals <- vapply(seq_along(tree_var),
                   function(j) project(j, scores[[m]], m), numeric(4L))
    b  <- vals[3L, ]
    se <- vals[4L, ]
    tr <- if (m == "diff") identity else exp
    p  <- 2 * stats::pnorm(-abs(b / se))
    out <- data.frame(variable = tree_var, type = kind,
                      contrast = contrast, n = as.integer(vals[1L, ]),
                      sd = vals[2L, ], measure = m, estimate = tr(b),
                      std.error = se, conf.low = tr(b - z * se),
                      conf.high = tr(b + z * se), p.value = p,
                      p.adj = stats::p.adjust(p, method = "BH"),
                      stringsAsFactors = FALSE)
    if (m != "diff") {
      bad_scale <- !is.na(b) &
        (!is.finite(out$estimate) | out$estimate == 0 |
         !is.finite(out$conf.low) | out$conf.low == 0 |
         !is.finite(out$conf.high) | out$conf.high == 0)
      if (any(bad_scale))
        warning(sprintf("`%s`: %d candidates have zero or non-finite estimates or confidence bounds after exponentiation; inspect relative-effect instability.",
                         m, sum(bad_scale)), call. = FALSE)
    }
    out[order(out$p.value), , drop = FALSE]
  }))
  rownames(vip) <- NULL

  d$.ps  <- e
  d$.mu1 <- mu1
  d$.mu0 <- mu0
  for (m in measure) d[[paste0(".score_", m)]] <- scores[[m]]

  structure(
    list(vip = tibble::as_tibble(vip), data = d,
         hte = if (method == "grf") res),
    class = c("hte_unihtee", "list"),
    analysis = list(
      method = method, outcome_type = type, cat_var = cat_var,
      treated = treated, surv = surv, tree_var = tree_var,
      adj_var = adj_var, covariates = covars, measure = measure,
      target = target, time = if (is_surv) time else NULL, outcome = outcome,
      conf_level = conf_level, n = length(W), n_treat = sum(W),
      ps_range = range(e), seed = seed, backend_args = backend_args,
      candidate_type = stats::setNames(kind, tree_var),
      candidate_levels = stats::setNames(levs, tree_var),
      weights = if (any(wt != 1)) wt, clusters = if (length(cl)) cl))
}

# ---- L1 plot -----------------------------------------------------------------

#' Plot an effect-modifier screen from get_hte_unihtee()
#'
#' Draws the table of [get_hte_unihtee()] for one measure as a bar chart of
#' the signed estimates with their confidence intervals (`"bar"`) or as a
#' volcano plot (`"volcano"`), or draws one panel per candidate with the
#' projection behind its row (`"dep"`). Candidates whose Benjamini-Hochberg
#' `p.adj` is below `sig_level` are coloured by the direction of the
#' estimate.
#'
#' @param x The list returned by [get_hte_unihtee()].
#' @param type `"bar"` (default), `"volcano"` or `"dep"`.
#' @param x_var Candidates to draw: `NULL` (default) for every candidate, in
#'   the `p.value` order of the table, or a character vector of candidate
#'   names in the order to draw; an empty selection is rejected.
#'   Rows whose estimate is `NA` are left out of
#'   `"bar"` and `"volcano"`.
#' @param measure The measure to draw, one of those in `x`; `NULL` (default)
#'   takes the first.
#' @param sig_level Threshold on `p.adj`, strictly between 0 and 1. Default
#'   `0.05`. Candidates below it are red (positive) or blue (negative) and, in
#'   the volcano plot, labelled; the volcano's dashed line marks the largest
#'   raw p-value that passes it.
#'   If a finite Wald statistic has a p-value that underflows to zero, its
#'   plotted height is computed directly on the log-probability scale;
#'   the table's p-values and BH decisions are unchanged.
#' @param dr_args Named list for `type = "dep"` only; partial overrides keep
#'   the other defaults:
#'   \describe{
#'     \item{`spline_df`}{Finite whole number of at least 1, default `2`, as
#'       in [plt_hte_dep()]: degrees of freedom of the natural spline drawn
#'       beside the line of a continuous candidate with more than 5 distinct
#'       values.}
#'     \item{`bins`}{`0` (default, none) or a whole number from 2 to 50: cut
#'       a continuous candidate at that many quantiles and add the mean
#'       pseudo-outcome of each bin with its confidence interval (grey), a
#'       check of the line that assumes no shape. Tied quantiles merge
#'       bins.}
#'   }
#' @param axis_arg Named list with `share_y`, only used by `type = "dep"`:
#'   `"all"` (default) for one y range across panels, covering the lines and
#'   bin means but not the intervals, as in [plt_hte_dep()]; `"none"` for a
#'   range per panel that also covers its intervals.
#' @param name_map Display labels keyed by candidate name, a named list or
#'   character vector such as `c(bmi = "Body mass index")`, as in
#'   [get_bal()]; `character()` (default) gives none of your own. When RegR
#'   is installed they are merged into `RegR::name_map_seer`, your labels
#'   winning; a name given more than once keeps its first label. A candidate
#'   in neither keeps its column name. `NULL` keeps every column name. Two
#'   candidates may not share a label. The map recorded by `RegR::set_paper(name_map = )` follows a map given
#'   here, the first entry for a name winning.
#' @param var_names Former name of `name_map`, which still works with a
#'   warning.
#' @param title Plot title, or `NULL` (default).
#' @param save `NULL` or a list with `filename`, `width` and `height`, passed
#'   to `RegR::save_plt()` for PDF output. `list()` and `NULL` skip saving; a
#'   list naming only the file is completed with this figure's pinned size.
#'   Do not include the `plot` argument; it is supplied internally.
#'
#' @section What the panels show:
#' In `"dep"` the red line and band are the least-squares projection of the
#' pseudo-outcome `.score_<measure>` on the candidate with the confidence
#' band of its HC3 covariance: the slope times `sd` is the table's estimate
#' (on the log scale for `"ratio"` and `"OR"`). A binary candidate gets the
#' fitted mean of each level instead, whose difference is the estimate. The
#' grey dashed curve is a natural spline of the same pseudo-outcome, the
#' `"dr"` layer of [plt_hte_dep()]; where it bends away from the line the
#' slope summarises the modification poorly, and a U shape can hide behind a
#' flat line; `dr_args$bins` adds quantile-bin means as a second such
#' check. The dashed horizontal line is the mean pseudo-outcome, the doubly
#' robust ATE for `"diff"`.
#'
#' @return A `ggplot`, or for `"dep"` with several candidates a patchwork
#'   with one panel per candidate, three per row. The pinned size is in
#'   `attr(p, "plot_size")`. If `save` is non-empty, the same plot is also
#'   written to PDF through `RegR::save_plt()`.
#'
#' @seealso [get_hte_unihtee()]; [plt_hte_dep()] for the forest's own CATE.
#'
#' @examplesIf requireNamespace("sandwich", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)
#' set.seed(1)
#' n <- 600
#' d <- data.frame(w1 = rnorm(n), w2 = rnorm(n), w3 = rnorm(n),
#'                 sex = factor(sample(c("F", "M"), n, replace = TRUE)))
#' d$a <- rbinom(n, 1, plogis(0.5 * d$w1))
#' d$y <- d$w1 + d$w2 + d$a * (d$w3 + (d$sex == "M")) + rnorm(n)
#' res <- get_hte_unihtee(d, cat_var = "a", adj_var = c("w1", "w2", "w3", "sex"),
#'                        surv = "y", method = "glm")
#'
#' plt_hte_unihtee(res)                      # signed estimates with CIs
#' plt_hte_unihtee(res, type = "volcano")
#' plt_hte_unihtee(res, type = "dep", x_var = c("w3", "sex", "w2"),
#'                 name_map = NULL)
#'
#' # Quantile-bin means as a shape check, one y range per panel, own labels
#' plt_hte_unihtee(res, type = "dep", x_var = c("w3", "sex"),
#'                 dr_args = list(bins = 5), axis_arg = list(share_y = "none"),
#'                 name_map = c(w3 = "Biomarker", sex = "Sex"))
#'
#' @export
plt_hte_unihtee <- function(x,
                            type      = c("bar", "volcano", "dep"),
                            x_var     = NULL,
                            measure   = NULL,
                            sig_level = 0.05,
                            dr_args   = list(spline_df = 2, bins = 0),
                            axis_arg  = list(share_y = "all"),
                            name_map  = character(),
                            title     = NULL,
                            var_names = NULL,
                            save      = list()) {
  name_map <- .causal_name_map(name_map, !missing(name_map), var_names,
                              !missing(var_names), "var_names", "plt_hte_unihtee")

  a <- attr(x, "analysis")
  if (!is.list(x) || !all(c("vip", "data") %in% names(x)) ||
      is.null(a$candidate_levels))
    stop("`x` must be the list returned by get_hte_unihtee().", call. = FALSE)
  type <- match.arg(type)
  if (type != "dep") {
    used <- c(dr_args = !missing(dr_args), axis_arg = !missing(axis_arg))
    if (any(used))
      stop(sprintf("%s only applies to type = \"dep\".",
                   paste0("`", names(used)[used], "`", collapse = ", ")),
           call. = FALSE)
  }
  dr_args <- .merge_named_arg(dr_args, list(spline_df = 2, bins = 0), "dr_args")
  if (!is.numeric(dr_args$spline_df) || length(dr_args$spline_df) != 1L ||
      !is.finite(dr_args$spline_df) || dr_args$spline_df < 1 ||
      dr_args$spline_df != floor(dr_args$spline_df))
    stop("`dr_args$spline_df` must be a finite whole number of at least 1.",
         call. = FALSE)
  nb <- dr_args$bins
  if (!is.numeric(nb) || length(nb) != 1L || !is.finite(nb) || nb != floor(nb) ||
      !(nb == 0 || (nb >= 2 && nb <= 50)))
    stop("`dr_args$bins` must be 0 (no bins) or a whole number from 2 to 50.",
         call. = FALSE)
  axis_arg <- .merge_named_arg(axis_arg, list(share_y = "all"), "axis_arg")
  if (!is.character(axis_arg$share_y) || length(axis_arg$share_y) != 1L ||
      !axis_arg$share_y %in% c("all", "none"))
    stop("`axis_arg$share_y` must be \"all\" or \"none\".", call. = FALSE)
  if (is.null(measure)) measure <- a$measure[1L]
  if (!is.character(measure) || length(measure) != 1L ||
      !measure %in% a$measure)
    stop(sprintf("`measure` must be one measure of `x`: %s.",
                 paste0("\"", a$measure, "\"", collapse = ", ")), call. = FALSE)
  if (!is.numeric(sig_level) || length(sig_level) != 1L || is.na(sig_level) ||
      sig_level <= 0 || sig_level >= 1)
    stop("`sig_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  if (!is.null(save) && !is.list(save))
    stop("`save` must be `NULL` or a list.", call. = FALSE)

  v    <- x$vip[x$vip$measure == measure, , drop = FALSE]
  vars <- if (is.null(x_var)) v$variable else {
    if (!is.character(x_var) || anyNA(x_var))
      stop("`x_var` must be `NULL` or candidate names.", call. = FALSE)
    miss <- setdiff(x_var, v$variable)
    if (length(miss))
      stop(sprintf("`x_var` names no candidate of `x`: %s. Candidates are %s.",
                   paste0("`", miss, "`", collapse = ", "),
                   paste0("`", v$variable, "`", collapse = ", ")), call. = FALSE)
    unique(x_var)
  }
  if (!length(vars))
    stop("`x_var` must select at least one candidate.", call. = FALSE)
  v   <- v[match(vars, v$variable), , drop = FALSE]
  rel <- measure != "diff"

  # name_map as in get_bal(): the caller's labels first, then
  # RegR::name_map_seer, the first of a repeated name winning; a candidate in
  # neither keeps its column name.
  disp <- stats::setNames(v$variable, v$variable)
  if (!is.null(name_map)) {
    one_lab <- function(s) is.character(s) && length(s) == 1L && !is.na(s)
    if (!(is.list(name_map) || is.character(name_map)) ||
        (length(name_map) &&
         (is.null(names(name_map)) || any(!nzchar(names(name_map))) ||
          !all(vapply(name_map, one_lab, logical(1L))))))
      stop("`name_map` must be NULL or a named list or character vector of single labels.",
           call. = FALSE)
    vn <- c(as.list(name_map),
            if (requireNamespace("RegR", quietly = TRUE)) RegR::name_map_seer)
    vn <- unlist(vn[!duplicated(names(vn)) & names(vn) %in% v$variable])
    if (length(vn)) disp[names(vn)] <- vn
  }
  clash <- disp %in% disp[duplicated(disp)]
  if (any(clash))
    stop(sprintf("`name_map` gives candidates the same display label: %s. Give them distinct labels.",
                 paste(sprintf("`%s` -> \"%s\"", names(disp)[clash], disp[clash]),
                       collapse = ", ")), call. = FALSE)

  # the measures as get_hte() names them
  ref   <- setdiff(levels(factor(x$data[[a$cat_var]])), a$treated)[1L]
  scale <- switch(
    a$outcome_type,
    survival   = if (identical(a$target, "RMST"))
      c(diff = "RMST difference", ratio = "RMST ratio")[[measure]] else
      c(diff = sprintf("S(%s) difference", format(a$time)),
        ratio = "event-risk ratio", OR = "event odds ratio")[[measure]],
    binary     = c(diff = "risk difference", ratio = "risk ratio",
                   OR = "odds ratio")[[measure]],
    continuous = c(diff = "mean difference", ratio = "ratio of means")[[measure]])
  conf <- 100 * a$conf_level
  sig  <- factor(ifelse(!is.na(v$p.adj) & v$p.adj < sig_level,
                        ifelse((if (rel) log(v$estimate) else v$estimate) > 0,
                               "Positive", "Negative"), "n.s."),
                 levels = c("Positive", "Negative", "n.s."))
  cols <- c(Positive = "firebrick", Negative = "steelblue", n.s. = "grey70")
  null <- if (rel) 1 else 0

  # ---- Bar and volcano ------------------------------------------------------
  if (type != "dep") {
    ok <- is.finite(v$estimate)
    if (!any(ok))
      stop("No candidate of `x` has an estimate for this measure.", call. = FALSE)
    neglog10p <- -log10(v$p.value)
    b <- if (rel) log(v$estimate) else v$estimate
    underflow <- !is.na(v$p.value) & v$p.value == 0 &
      is.finite(b) & is.finite(v$std.error) & v$std.error > 0
    neglog10p[underflow] <- -(log(2) + stats::pnorm(
      -abs(b[underflow] / v$std.error[underflow]), log.p = TRUE)) / log(10)
    pd <- data.frame(variable = v$variable, display = unname(disp[v$variable]),
                     label = paste0(disp[v$variable], " (", v$contrast, ")"),
                     estimate = v$estimate, conf.low = v$conf.low,
                     conf.high = v$conf.high, neglog10p = neglog10p,
                     sig = sig, stringsAsFactors = FALSE)[ok, , drop = FALSE]
    xlab <- sprintf("%s the %s per SD or between levels",
                    if (rel) "Factor on" else "Change in", scale)
    pass <- !is.na(v$p.adj[ok]) & v$p.adj[ok] < sig_level
    p <- .uni_draw(list(type = type, pd = pd, rel = rel, null = null,
                        cols = cols, xlab = xlab, title = title, conf = conf,
                        sig_level = sig_level, pass = pass,
                        p_cut = if (any(pass)) min(pd$neglog10p[pass]) else NA_real_))

  # ---- One panel per candidate ---------------------------------------------
  } else {
    if (!requireNamespace("sandwich", quietly = TRUE))
      stop("Package 'sandwich' is required for the projection bands.",
           call. = FALSE)
    if (length(vars) > 1L && !requireNamespace("patchwork", quietly = TRUE))
      stop("Package 'patchwork' is required to combine several panels.",
           call. = FALSE)
    d      <- x$data
    W      <- as.integer(as.character(d[[a$cat_var]]) == a$treated)
    phi    <- d[[paste0(".score_", measure)]]
    wt     <- if (is.null(a$weights)) rep(1, nrow(d)) else a$weights
    beyond <- .hte_beyond(x)
    z      <- stats::qnorm(1 - (1 - a$conf_level) / 2)
    mid    <- stats::weighted.mean(phi, wt, na.rm = TRUE)
    ylab   <- if (rel) sprintf("log %s: %s vs %s", scale, a$treated, ref)
              else .hte_cate_label(x)
    fmt_p  <- function(p) if (is.na(p)) "NA" else if (p < 0.001) "< 0.001"
                          else sprintf("= %.3f", p)
    dd     <- d
    dd$.dr_score <- phi
    has_spline <- has_bins <- FALSE

    panel <- function(j) {
      vn    <- vars[j]
      cont  <- a$candidate_type[[vn]] == "continuous"
      lv    <- a$candidate_levels[[vn]]
      xv    <- d[[vn]]
      if (!cont) xv <- match(as.character(xv), lv) - 1L
      pr    <- .uni_project(xv, phi, W, wt, a$clusters, beyond, cont)
      # two strip lines, so a long display label is not cut off
      label <- sprintf("%s:\n%s %s, p.adj %s", disp[[vn]], v$contrast[j],
                       format(signif(v$estimate[j], 3)), fmt_p(v$p.adj[j]))
      ln <- sc <- bn <- NULL
      yv  <- c(0, mid)
      yci <- numeric(0)
      if (is.null(pr$why)) {
        g   <- if (cont) seq(pr$range[1L], pr$range[2L], length.out = 100L) else 0:1
        M   <- cbind(1, (g - pr$center) / pr$scale)
        est <- drop(M %*% stats::coef(pr$fit))
        se  <- sqrt(rowSums((M %*% pr$V) * M))
        ln  <- data.frame(x = if (cont) g else factor(lv, levels = lv),
                          estimate = est, conf.low = est - z * se,
                          conf.high = est + z * se, panel = label)
        yv  <- c(yv, est)
        yci <- c(ln$conf.low, ln$conf.high)
        if (cont && .hte_is_num(d[[vn]])) {
          sp <- .hte_dr_var(dd, vn, W, z, dr_args$spline_df, beyond, wt,
                            a$clusters)$curve
          if (NROW(sp)) {
            sc <- data.frame(x = sp$x, spline = sp$estimate, panel = label)
            yv <- c(yv, sc$spline)
            has_spline <<- TRUE
          }
        }
        # Quantile bins of the rows the line uses, their weighted means and
        # joint covariance as get_hte()'s subgroup rows compute them.
        if (cont && nb > 0) {
          xi <- xv[pr$i]
          br <- unique(stats::quantile(xi, seq(0, 1, length.out = nb + 1L),
                                       names = FALSE))
          if (length(br) > 2L) {
            grp <- split(pr$i, cut(xi, br, include.lowest = TRUE))
            grp <- grp[lengths(grp) > 1L]
            sm  <- .hte_score_summary(phi, grp, wt,
                                      if (length(a$clusters)) a$clusters
                                      else seq_along(phi))
            bse <- sqrt(diag(sm$vcov))
            bn  <- data.frame(
              x = vapply(grp, function(i) stats::weighted.mean(xv[i], wt[i]),
                         numeric(1L)),
              estimate = sm$estimate, conf.low = sm$estimate - z * bse,
              conf.high = sm$estimate + z * bse, bin = seq_along(grp),
              panel = label, row.names = NULL)
            yv  <- c(yv, bn$estimate)
            yci <- c(yci, bn$conf.low, bn$conf.high)
            has_bins <<- TRUE
          }
        }
      }
      list(ln = ln, sc = sc, bn = bn, cont = cont, label = label,
           xlab = disp[[vn]], yv = yv, yci = yci)
    }

    built <- lapply(seq_along(vars), panel)
    rng <- if (axis_arg$share_y == "all") {
      rep(list(range(unlist(lapply(built, `[[`, "yv")), na.rm = TRUE)),
          length(built))
    } else {
      lapply(built, function(b) range(c(b$yv, b$yci), na.rm = TRUE))
    }
    p <- .uni_draw(list(type = type, built = built, rng = rng, mid = mid,
                        ylab = ylab, conf = conf, rel = rel, title = title,
                        has_spline = has_spline, has_bins = has_bins,
                        spline_df = as.integer(dr_args$spline_df)))
  }

  p <- UtilsR::fmt_frame(p)
  size <- attr(p, "plot_size")
  if (!is.null(save) && length(save) > 0L) {
    if (!requireNamespace("RegR", quietly = TRUE))
      stop("Package 'RegR' is required for a non-empty `save`.", call. = FALSE)
    if (is.null(save$width))  save$width  <- size[1L]
    if (is.null(save$height)) save$height <- size[2L]
    do.call(RegR::save_plt, c(list(plot = p), save))
  }
  p
}


# ---- print -------------------------------------------------------------------

#' @export
#' @noRd
print.hte_unihtee <- function(x, ...) {
  a <- attr(x, "analysis")
  v <- as.data.frame(x$vip)
  UtilsR::pr_head("hte_unihtee", "Univariate effect modification", a$method,
                  a$outcome_type, sprintf("n = %d", a$n))
  UtilsR::pr_kv(list(
    treated  = a$n_treat,
    measure  = a$measure,
    time     = a$time,
    adjusted = sprintf("%d covariates", length(a$covariates))
  ))
  shown <- intersect(c("variable", "contrast", "measure", "estimate", "conf.low",
                       "conf.high", "p.value", "p.adj"), names(v))
  if (length(unique(v$measure)) == 1L) shown <- setdiff(shown, "measure")
  UtilsR::pr_section("Effect modifiers")
  UtilsR::pr_table(v[shown], p_col = intersect(c("p.value", "p.adj"), shown),
                   digits = 3)
  UtilsR::pr_note("plt_hte_unihtee(<result>) draws them; $data holds the ",
                  "pseudo-outcomes")
  UtilsR::pr_note("Components: {names(x)}; see {.code UtilsR::pr_tree()}.")
  invisible(x)
}
