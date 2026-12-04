# =============================================================================
# hte-get.R -- heterogeneous treatment effects from causal forests
# =============================================================================
#
# Architecture:
#
#   L1  get_hte()          validate, fit one grf forest, assemble the result
#   L2  .hte_surv_yd()     survival times and events as grf gets them
#                          (shared with plt_hte_rate())
#   L2  .hte_arm_scores()  arm-specific AIPW scores backed out of the forest
#   L2  .hte_tilt()        estimand weights of the arm scores for ratio / OR
#   L2  .hte_vcov_hc3()    HC3 covariance or a diagnostic for unavailable inference
#   L2  .test_calibration()
#                          grf's calibration test, for either forest
#   L2  .hte_estimate()    one row per estimand x measure for a set of units
#   L2  .hte_subgroup()    those rows per sub_var level + p_inter
#                          (shared with plt_hte_sub())
#   L2  .hte_dr_var()      doubly robust CATE along one covariate + p_het
#                          (shared with plt_hte_dep())
#   L3  print.hte_res()
#
# =============================================================================

# Estimand -> grf `target.sample`, in the order rows are reported.
.HTE_ESTIMANDS <- c(ATE = "all", ATT = "treated", ATC = "control",
                    ATO = "overlap")
.HTE_MEASURES  <- c("diff", "ratio", "OR")
# Natural-spline df of the doubly robust curve for a continuous covariate.
.HTE_SPLINE_DF <- 2L


# ---- L2 survival input -----------------------------------------------------

# For S(t) grf fits its nuisance survival and censoring forests to the whole
# follow-up, though only times up to `time` enter the estimate. With rare
# events its event forest then never splits: one leaf of every patient, 58 s
# per prediction pass at 130,923 patients with 1,043 events. Patients
# followed beyond `time` are passed as events just after it, as grf itself
# does for RMST: every curve up to `time` keeps its estimator and the
# estimand is unchanged, while the forests split on who survives past
# `time` (there 236 s fell to 41 s, and a CATE correlated 0.82 across seeds
# instead of 0.44).
# A `failure.times` grid gets that time too when no grid point lies between
# `time` and it: grf puts every time on the last grid point at or before
# it, so a grid ending at `time` made those patients deaths at the horizon
# (effects off by up to 0.03 in simulations, standard errors 19% larger).
#' @keywords internal
#' @noRd
.hte_surv_yd <- function(Y, D, time, target, grid = NULL) {
  past <- Y > time
  if (identical(target, "survival.probability") && any(past)) {
    after <- min(Y[past])
    Y[past] <- after
    D[past] <- 1
    if (!is.null(grid) && !any(grid > time & grid <= after))
      grid <- sort(c(grid, after))
  }
  list(Y = Y, D = D, grid = grid)
}


# ---- L2 scores and estimates -----------------------------------------------

# The grf fields that hold the trees, read only to predict at new covariate
# values. Dropping them keeps every per-patient field the estimates use; the
# out-of-bag predictions `fit` computed are cached when grf did not cache them.
#' @keywords internal
#' @noRd
.HTE_TREE_FIELDS <- c("_drawn_samples", "_leaf_samples", "_pv_values",
                      "_child_nodes", "_split_vars", "_split_values",
                      "_send_missing_left", "_root_nodes")

#' @keywords internal
#' @noRd
.hte_drop_trees <- function(raw_fit, fit) {
  for (f in c("predictions", "debiased.error", "excess.error"))
    if (is.null(raw_fit[[f]]) && !is.null(fit[[f]])) raw_fit[[f]] <- fit[[f]]
  raw_fit[intersect(.HTE_TREE_FIELDS, names(raw_fit))] <- NULL
  raw_fit
}

# Stop before a prediction at new covariate values on a forest without trees.
#' @keywords internal
#' @noRd
.hte_need_trees <- function(x, what) {
  if (is.null(x$fit[["_root_nodes"]]))
    stop(sprintf("%s needs the forest's trees, which get_hte() drops by default; refit with get_hte(..., keep_trees = TRUE).",
                 what), call. = FALSE)
  invisible(NULL)
}

# Observation weights shared by all summaries of the forest.
.hte_weights <- function(fit) {
  if (!is.null(fit$sample.weights)) return(fit$sample.weights)
  cl <- fit$clusters
  if (length(cl) && isTRUE(fit$equalize.cluster.weights))
    return(1 / as.numeric(table(cl)[as.character(cl)]))
  rep(1, length(fit$W.orig))
}

# Weighted means and their joint covariance, with grf's finite-cluster
# correction applied to each level. Independent rows are singleton clusters.
.hte_score_summary <- function(s, groups, weights, clusters) {
  mu <- vapply(groups, function(i) stats::weighted.mean(s[i], weights[i]),
               numeric(1L))
  rows <- unlist(groups, use.names = FALSE)
  # Disjoint groups of independent observations have zero cross-covariance.
  if (!anyNA(clusters) && !anyDuplicated(clusters) && !anyDuplicated(rows) &&
      all(is.finite(mu)) && all(is.finite(s[rows])) && all(is.finite(weights[rows]))) {
    variance <- vapply(seq_along(groups), function(j) {
      i <- groups[[j]]
      k <- sum(weights[i] > 0)
      if (k < 2L) return(NA_real_)
      u <- weights[i] * (s[i] - mu[j]) / sum(weights[i]) * sqrt(k / (k - 1))
      sum(u^2)
    }, numeric(1L))
    if (all(is.finite(variance)))
      return(list(estimate = mu, vcov = diag(variance, length(groups))))
  }
  influence <- vapply(seq_along(groups), function(j) {
    i <- groups[[j]]
    u <- numeric(length(s))
    k <- length(unique(clusters[i][weights[i] > 0]))
    if (k < 2L) return(rep(NA_real_, length(unique(clusters))))
    u[i] <- weights[i] * (s[i] - mu[j]) / sum(weights[i])
    as.numeric(rowsum(u, clusters)) * sqrt(k / (k - 1))
  }, numeric(length(unique(clusters))))
  list(estimate = mu, vcov = crossprod(influence))
}

# Shared covariance boundary for projections, spline diagnostics and calibration.
# Keep upstream warnings, but let each caller report a failed candidate or term.
#' @keywords internal
#' @noRd
.hte_vcov_hc3 <- function(fit, clusters = NULL) {
  tryCatch({
    V <- if (!length(clusters)) {
      sandwich::vcovHC(fit, type = "HC3")
    } else if (length(unique(clusters)) == stats::nobs(fit) || anyNA(clusters)) {
      sandwich::vcovCL(fit, cluster = clusters, type = "HC3")
    } else {
      X <- stats::model.matrix(fit)
      X <- X[, !is.na(stats::coef(fit)), drop = FALSE]
      w <- stats::weights(fit)
      if (is.null(w)) w <- rep(1, nrow(X))
      B <- chol2inv(qr.R(qr(X * sqrt(w))))
      ef <- sandwich::estfun(fit)
      res <- rowMeans(ef / X, na.rm = TRUE)
      res[apply(abs(ef) < .Machine$double.eps, 1L, all)] <- 0
      groups <- split(seq_len(nrow(X)), clusters, drop = TRUE)
      # Match meatCL's weighted residual adjustment exactly. Woodbury replaces
      # the cluster-sized inverse (I - Xg B Xg' Wg)^-1 by a p x p solve.
      # Its HC3 cluster adjustment cancels with the default cadjust = TRUE.
      S <- vapply(groups, function(i) {
        A <- X[i, , drop = FALSE]
        U <- A %*% B
        adjusted <- res[i] + drop(U %*% solve(
          diag(ncol(X)) - crossprod(A, w[i] * U),
          crossprod(A, w[i] * res[i])))
        colSums(A * adjusted)
      }, numeric(ncol(X)))
      V <- B %*% tcrossprod(matrix(S, nrow = ncol(X))) %*% B
      dimnames(V) <- list(colnames(X), colnames(X))
      V
    }
    if (any(!is.finite(V))) stop("non-finite HC3 covariance", call. = FALSE)
    V
  }, error = identity)
}

.hte_wald_p <- function(b, V) {
  if (!length(b) || any(!is.finite(b)) || any(!is.finite(V)) ||
      rcond(V) < .Machine$double.eps) return(NA_real_)
  R <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(R)) return(NA_real_)
  stats::pchisq(sum(backsolve(R, b, transpose = TRUE)^2), length(b),
                lower.tail = FALSE)
}

.hte_equal_p <- function(th, V) {
  variance <- diag(V)
  if (length(th) > 2L && all(is.finite(th)) && all(is.finite(V)) &&
      all(variance > 0) && all(V == diag(variance, length(th)))) {
    # The diagonal-covariance Wald test equals inverse-variance weighted
    # dispersion. Keep the original numerical guard for ill-conditioned cases.
    bound <- (max(variance[-1L]) + (length(th) - 1L) * variance[1L]) /
      min(variance[-1L])
    center <- stats::weighted.mean(th, min(variance) / variance)
    if (is.finite(bound) && bound < 1 / sqrt(.Machine$double.eps) &&
        is.finite(center) && all(is.finite(th - th[1L])))
      return(stats::pchisq(sum(((th - center) / sqrt(variance))^2),
                            length(th) - 1L, lower.tail = FALSE))
  }
  C <- cbind(-1, diag(length(th) - 1L))
  b <- drop(C %*% th)
  .hte_wald_p(b, C %*% V %*% t(C))
}

# grf keeps m(x) = E[Y | X] (`Y.hat`), e(x) (`W.hat`) and the out-of-bag CATE,
# and mu_w(x) = m(x) + (w - e(x)) tau(x) recovers both arms -- the identity grf
# itself uses for its ATT / ATC estimators. The residual Y - mu_W(X) is the
# plain outcome residual for causal_forest; causal_survival_forest keeps only
# its censoring-adjusted form, `_psi$numerator` = (W - e) (Y* - m), whose
# `denominator` is (W - e)^2. Either way g1 - g0 reproduces grf::get_scores()
# to machine precision, so the ratio measures and grf's difference share one
# set of scores.
#' @keywords internal
#' @noRd
.hte_arm_scores <- function(fit) {
  tau <- as.numeric(if (!is.null(fit$predictions)) fit$predictions
                    else stats::predict(fit)$predictions)
  e   <- fit$W.hat
  # Boundary observations have no ordinary AIPW score, but do not prevent
  # grf's division-free overlap regression from estimating the ATO.
  e[e <= 0 | e >= 1] <- NA_real_
  wc  <- fit$W.orig - e
  r   <- if (inherits(fit, "causal_survival_forest"))
    fit[["_psi"]]$numerator / wc - wc * tau
  else fit$Y.orig - fit$Y.hat - wc * tau
  list(tau = tau,
       g1  = fit$Y.hat + (1 - e) * tau + fit$W.orig / e * r,
       g0  = fit$Y.hat - e * tau + (1 - fit$W.orig) / (1 - e) * r)
}

# The estimand of a ratio or OR is set by tilting the arm scores, as the
# balancing weights of PSweight do: h(x) = 1 (ATE), e (ATT), 1 - e (ATC) or
# e (1 - e) (ATO), and sum(h g_w) / sum(h) estimates E[Y(w)] in that
# population. For the ATO the propensities in the score denominators cancel,
# so patients near 0 or 1 weigh little instead of a lot. The propensity is
# taken as known in the standard error, as grf takes it.
#' @keywords internal
#' @noRd
.hte_tilt <- function(fit, estimand) {
  e <- fit$W.hat
  switch(estimand, ATE = rep(1, length(e)), ATT = e, ATC = 1 - e,
         ATO = e * (1 - e))
}

# grf::test_calibration() regresses the outcome residual Y - m(x) on
# (W - e(x)) times the mean out-of-bag CATE and times each CATE's deviation
# from it, but accepts a causal_forest only. A causal_survival_forest keeps
# its censoring-adjusted residual as `_psi$numerator` / (W - e), the one
# .hte_arm_scores() uses, so the same regression runs on either forest and
# reproduces grf on a causal_forest, observation weights, clusters, HC3
# errors and one-sided p-values (coefficient > 0) included. Simulated with a
# constant effect, it rejected at 5% in 10 of 200 survival data sets; grf's
# own test, on the uncensored 0/1 outcome, in 6.
#' @keywords internal
#' @noRd
.test_calibration <- function(fit) {
  if (!inherits(fit, c("causal_forest", "causal_survival_forest")))
    stop("`fit` must be a grf causal_forest or causal_survival_forest.",
         call. = FALSE)
  tau <- as.numeric(stats::predict(fit)$predictions)
  wc  <- as.numeric(fit$W.orig - fit$W.hat)
  r   <- if (inherits(fit, "causal_survival_forest"))
    fit[["_psi"]]$numerator / wc else as.numeric(fit$Y.orig - fit$Y.hat)
  # grf's observation weights: the sample weights or, with equalized
  # clusters, one over the cluster size; scaled to sum to 1
  cl <- fit$clusters
  wt <- if (!is.null(fit$sample.weights)) fit$sample.weights
        else if (length(cl) && isTRUE(fit$equalize.cluster.weights))
          1 / as.numeric(table(cl)[as.character(cl)])
        else rep(1, length(tau))
  # lm() omits zero weights from its QR decomposition; sandwich's scores can
  # retain those rows. Align the regression and its covariance up front.
  keep <- wt > 0
  tau <- tau[keep]
  wc <- wc[keep]
  r <- r[keep]
  if (length(cl)) cl <- cl[keep]
  wt <- wt[keep]
  wt <- wt / sum(wt)
  m <- tryCatch({
    if (any(!is.finite(c(tau, wc, r, wt))))
      stop("non-finite predictions or residuals on positive-weight rows", call. = FALSE)
    mp <- stats::weighted.mean(tau, wt)
    stats::lm(r ~ 0 + mean.forest.prediction +
                differential.forest.prediction, weights = wt,
              data = data.frame(r = r, mean.forest.prediction = wc * mp,
                                differential.forest.prediction = wc * (tau - mp)),
              na.action = stats::na.fail)
  }, error = identity)
  if (inherits(m, "error")) {
    warning(sprintf("Calibration inference is unavailable (%s).", conditionMessage(m)),
            call. = FALSE)
    return(tibble::tibble(
      term = c("mean.forest.prediction", "differential.forest.prediction"),
      estimate = NA_real_, std.error = NA_real_, statistic = NA_real_, p.value = NA_real_))
  }
  b  <- stats::coef(m)
  se <- stats::setNames(rep(NA_real_, length(b)), names(b))
  cov_error <- NULL
  if (m$rank > 0L && m$df.residual > 0L) {
    V <- .hte_vcov_hc3(m, if (length(cl)) cl else seq_along(r))
    if (inherits(V, "error")) cov_error <- conditionMessage(V)
    else se[rownames(V)] <- sqrt(diag(V))
  }
  if (any(!is.finite(b)) || any(!is.finite(se) | se <= 0))
    warning(paste0("Calibration inference is unavailable for one or more degenerate terms",
                   if (!is.null(cov_error)) paste0(" (", cov_error, ")"), "."),
            call. = FALSE)
  se[!is.finite(se) | se <= 0] <- NA_real_
  tibble::tibble(term = names(b), estimate = unname(b),
                 std.error = unname(se), statistic = unname(b / se),
                 p.value = stats::pt(unname(b / se), m$df.residual,
                                     lower.tail = FALSE))
}

# `diff` is grf's own average_treatment_effect(), which also honours clusters
# and sample weights; `estimator = "tmle"` (get_hte_tree() only) asks it for
# TMLE instead of AIPW. `ratio` and `OR` average the arm scores, tilted to
# the estimand by .hte_tilt(), and take a Wald interval on the log scale, the
# standard error coming from the influence function (delta method).
# `event_risk` turns S(t) into the event risk 1 - S(t) first, so a ratio
# below 1 favours treatment as a hazard ratio does.
# `beyond` flags the survival patients still followed at `time`; where an arm
# has none, grf extrapolates to a near-null effect, so the rows are NA.
#' @keywords internal
#' @noRd
.hte_estimate <- function(fit, s, idx, grid, event_risk, z, label,
                          beyond = NULL, estimator = "aipw") {
  active <- idx & .hte_weights(fit) > 0
  w <- fit$W.orig[active]
  one <- function(estimand, measure) {
    if ((estimand != "ATO" || measure != "diff") &&
        any(!is.finite(s$g1[active] - s$g0[active]))) {
      warning(sprintf("%s: AIPW scores are unavailable; `%s` set to NA.",
                      label, estimand), call. = FALSE)
      return(rep(NA_real_, 5L))
    }
    if (measure == "diff") {
      a  <- grf::average_treatment_effect(
        fit, target.sample = .HTE_ESTIMANDS[[estimand]],
        method = toupper(estimator), subset = which(active))
      est <- a[["estimate"]]
      se  <- a[["std.err"]]
      return(c(est, se, est - z * se, est + z * se,
               2 * stats::pnorm(-abs(est / se))))
    }
    g1 <- s$g1[idx]
    g0 <- s$g0[idx]
    if (event_risk) {
      g1 <- 1 - g1
      g0 <- 1 - g0
    }
    # every patient counts alike for the ATE; ATT, ATC and ATO tilt them
    hn <- .hte_tilt(fit, estimand)[idx]
    hn <- hn / mean(hn)
    a <- mean(hn * g1)
    b <- mean(hn * g0)
    if (!(a > 0 && b > 0 && (measure == "ratio" || (a < 1 && b < 1)))) {
      warning(sprintf("%s: `%s` is undefined because an arm mean is out of range; set to NA.",
                      label, measure), call. = FALSE)
      return(rep(NA_real_, 5L))
    }
    if (measure == "ratio") {
      th  <- log(a / b)
      inf <- hn * (g1 - a) / a - hn * (g0 - b) / b
    } else {
      th  <- stats::qlogis(a) - stats::qlogis(b)
      inf <- hn * (g1 - a) / (a * (1 - a)) - hn * (g0 - b) / (b * (1 - b))
    }
    se <- stats::sd(inf) / sqrt(length(inf))
    c(exp(th), se, exp(th - z * se), exp(th + z * se),
      2 * stats::pnorm(-abs(th / se)))
  }
  vals <- if (sum(w == 1) < 2L || sum(w == 0) < 2L) {
    warning(sprintf("%s: fewer than two units in one arm; estimates set to NA.",
                    label), call. = FALSE)
    matrix(NA_real_, nrow(grid), 5L)
  } else if (length(fit$clusters) &&
             length(unique(fit$clusters[active])) < 2L) {
    warning(sprintf("%s: fewer than two positive-weight clusters; estimates set to NA.",
                    label), call. = FALSE)
    matrix(NA_real_, nrow(grid), 5L)
  } else if (!is.null(beyond) &&
             (!any(beyond[active] & w == 1) || !any(beyond[active] & w == 0))) {
    warning(sprintf("%s: no patient in one arm is followed past `time`; estimates set to NA.",
                    label), call. = FALSE)
    matrix(NA_real_, nrow(grid), 5L)
  } else {
    t(vapply(seq_len(nrow(grid)),
             function(i) one(grid$estimand[i], grid$measure[i]), numeric(5L)))
  }
  data.frame(estimand = grid$estimand, measure = grid$measure,
             estimate = vals[, 1L], std.error = vals[, 2L],
             conf.low = vals[, 3L], conf.high = vals[, 4L],
             p.value = vals[, 5L], stringsAsFactors = FALSE)
}

# One .hte_estimate() row set per level of each `sub_var`, read from `data`
# (the original levels, whatever factor_encoding the forest used), with a
# descriptive estimand-weighted CATE mean and `p_inter`, the Wald test that
# the levels are equal. get_hte() and plt_hte_sub() share it, so a subgroup
# gets the same numbers in both.
#
# grf's ATT/ATC variance adds the plug-in CATE variance to the variance of
# its normalized residual correction. Retain that convention, adding the
# cross-group cluster covariance of the residual corrections. For ATO use
# the slope influence of grf's weighted residual regression (HC1 clusters).
.hte_subgroup_vcov <- function(fit, s, groups, estimand, se) {
  cl <- fit$clusters
  if (!length(cl)) return(diag(se^2, length(se)))
  wt <- .hte_weights(fit)
  groups <- lapply(groups, function(i) i[wt[i] > 0])
  if (estimand == "ATE")
    return(.hte_score_summary(s$g1 - s$g0, groups, wt, cl)$vcov)
  influence <- vapply(groups, function(i) {
    w <- fit$W.orig[i]
    e <- fit$W.hat[i]
    a <- wt[i]
    u <- numeric(length(wt))
    k <- length(unique(cl[i]))
    if (estimand == "ATO") {
      x <- w - e
      y <- fit$Y.orig[i] - fit$Y.hat[i]
      m <- stats::lm(y ~ x, weights = a)
      xc <- x - stats::weighted.mean(x, a)
      u[i] <- a * xc * stats::residuals(m) / sum(a * xc^2) *
        sqrt((length(i) - 1) / (length(i) - 2))
    } else {
      r <- fit$Y.orig[i] - fit$Y.hat[i] - (w - e) * s$tau[i]
      h1 <- if (estimand == "ATT") w else w * (1 - e) / e
      h0 <- if (estimand == "ATT") (1 - w) * e / (1 - e) else 1 - w
      u[i] <- a * r * (h1 / sum(a * h1) - h0 / sum(a * h0))
    }
    as.numeric(rowsum(u, cl)) * sqrt(k / (k - 1))
  }, numeric(length(unique(cl))))
  V <- crossprod(influence)
  # Preserve the exact marginal variances reported by grf, including its
  # additional plug-in variance for ATT and ATC.
  diag(V) <- se^2
  V
}

# Drop unused levels without merging missing codes into an explicit NA level,
# as droplevels.factor() does when it rebuilds the factor from its labels.
.hte_drop_levels <- function(x) {
  g <- as.factor(x)
  codes <- as.integer(g)
  used <- sort(unique(codes[!is.na(codes)]))
  structure(match(codes, used), levels = levels(g)[used], class = "factor")
}

#' @keywords internal
#' @noRd
.hte_subgroup <- function(fit, s, data, sub_var, grid, event_risk, z,
                          beyond = NULL, estimator = "aipw", complete = FALSE) {
  W <- fit$W.orig
  # Plug-in weights matching each estimand, for the descriptive cate_mean.
  h <- list(ATE = rep(1, length(W)), ATT = W, ATC = 1 - W,
            ATO = fit$W.hat * (1 - fit$W.hat))
  obs_wt <- .hte_weights(fit)
  h <- lapply(h, function(wt) wt * obs_wt)
  tbl <- do.call(rbind, lapply(sub_var, function(v) {
    g <- .hte_drop_levels(data[[v]])
    codes <- as.integer(g)
    rows <- do.call(rbind, lapply(seq_along(levels(g)), function(j) {
      lv <- levels(g)[j]
      idx <- codes %in% j             # FALSE for genuinely missing codes
      est <- .hte_estimate(fit, s, idx, grid, event_risk, z,
                           sprintf("%s = %s", v, lv), beyond, estimator)
      cate_mean <- vapply(seq_len(nrow(est)), function(i) {
        if (est$measure[i] != "diff") return(NA_real_)
        wt <- h[[est$estimand[i]]][idx]
        if (sum(wt) > 0) stats::weighted.mean(s$tau[idx], wt) else NA_real_
      }, numeric(1L))
      data.frame(sub_var = v, level = lv, est[c("estimand", "measure")],
                 n = sum(idx), n_treat = sum(W[idx]),
                 est[c("estimate", "std.error", "conf.low", "conf.high",
                       "p.value")],
                 cate_mean = cate_mean, stringsAsFactors = FALSE)
    }))
    # Equal subgroup effects: Wald chi-square on the analysis scale.
    rows$p_inter <- NA_real_
    key <- paste(rows$estimand, rows$measure)
    for (k in unique(key)) {
      j  <- which(key == k)
      th <- if (rows$measure[j[1L]] == "diff") rows$estimate[j]
            else log(rows$estimate[j])
      se <- rows$std.error[j]
      ok <- is.finite(th) & is.finite(se) & se > 0
      if (complete && (!all(ok) || nlevels(as.factor(data[[v]])) > nlevels(g))) {
        warning(sprintf("Interaction test omitted for `%s`: not every subgroup has an estimable effect.",
                        v), call. = FALSE)
        next
      }
      if (sum(ok) >= 2L) {
        groups <- lapply(match(rows$level[j][ok], levels(g)),
                          function(k) which(codes == k))
        V <- .hte_subgroup_vcov(fit, s, groups, rows$estimand[j[1L]], se[ok])
        rows$p_inter[j] <- .hte_equal_p(th[ok], V)
      }
    }
    rows
  }))
  rownames(tbl) <- NULL
  tibble::as_tibble(tbl)
}


# Numeric covariates with more than 5 distinct values are continuous, the
# threshold get_hte() already applies to `sub_var`.
#' @keywords internal
#' @noRd
.hte_is_num <- function(x) is.numeric(x) && length(unique(x[!is.na(x)])) > 5L

# Doubly robust CATE along one covariate, from the AIPW scores in
# `data$.dr_score`. A categorical covariate gets the score mean per level --
# grf::average_treatment_effect(subset = level) -- and a K - 1 df Wald test
# that the levels are equal, the subgroup p_inter of get_hte(). A continuous
# one gets a natural spline with HC3 errors and a joint Wald test of the
# spline terms. Both test a univariate projection on the ATE difference scale.
# `beyond` flags the survival patients followed past `time`: a level in which
# an arm has none is left out, as in the get_hte() subgroups, and a continuous
# covariate keeps only the values both arms reach among them.
#' @keywords internal
#' @noRd
.hte_dr_var <- function(data, v, w, z, spline_df, beyond = NULL,
                        weights = rep(1, length(w)), clusters = NULL,
                        curve = TRUE) {
  x <- data[[v]]
  s <- data$.dr_score
  bad_scores <- any(!is.finite(s[weights > 0]))
  if (bad_scores) {
    warning(sprintf("`%s`: AIPW scores are unavailable; heterogeneity inference set to NA.",
                    v), call. = FALSE)
    s[] <- NA_real_
  }
  if (.hte_is_num(x)) {
    empty <- list(type = "continuous", df = NA_integer_, p_het = NA_real_,
                  curve = data.frame(x = numeric(0), estimate = numeric(0),
                                     conf.low = numeric(0), conf.high = numeric(0)))
    if (bad_scores) return(empty)
    unavailable <- function(reason) {
      warning(sprintf("`%s`: heterogeneity inference is unavailable (%s).", v, reason),
              call. = FALSE)
      empty
    }
    if (!is.null(beyond)) {
      x1 <- x[beyond & w == 1 & !is.na(x) & weights > 0]
      x0 <- x[beyond & w == 0 & !is.na(x) & weights > 0]
      lim <- if (length(x1) && length(x0))
        c(max(min(x1), min(x0)), min(max(x1), max(x0))) else c(Inf, -Inf)
      x[!is.na(x) & (x < lim[1L] | x > lim[2L])] <- NA
      if (length(unique(x[!is.na(x)])) <= spline_df + 1L)
        return(empty)
    }
    i <- which(!is.na(x) & is.finite(s) & weights > 0)
    unit <- max(abs(x[i]), 0)
    if (unit == 0 || (unit >= sqrt(.Machine$double.xmin) &&
                       unit <= sqrt(.Machine$double.xmax))) unit <- 1
    fit <- tryCatch(
      stats::lm(s ~ splines::ns(x, df = spline_df), weights = wt,
                 data = data.frame(s = s[i], x = x[i] / unit, wt = weights[i])),
      error = function(e) e)
    if (inherits(fit, "error")) return(unavailable(conditionMessage(fit)))
    if (fit$rank < length(stats::coef(fit)) || fit$df.residual <= 0L ||
        (length(clusters) && length(unique(clusters[i])) < 2L))
      return(unavailable("insufficient rank, residual degrees of freedom or clusters"))
    V <- .hte_vcov_hc3(fit, if (length(clusters)) clusters[i])
    if (inherits(V, "error")) return(unavailable(conditionMessage(V)))
    b   <- stats::coef(fit)[-1L]
    p_het <- .hte_wald_p(b, V[-1L, -1L, drop = FALSE])
    if (is.na(p_het)) return(unavailable("singular or non-finite covariance"))
    if (!curve)
      return(list(type = "continuous", df = length(b), p_het = p_het))
    g   <- data.frame(x = seq(min(x[i]), max(x[i]),
                              length.out = 100L))
    M   <- stats::model.matrix(stats::delete.response(stats::terms(fit)),
                               data.frame(x = g$x / unit))
    est <- drop(M %*% stats::coef(fit))
    se  <- sqrt(rowSums((M %*% V) * M))
    return(list(
      type  = "continuous", df = length(b),
      p_het = p_het,
      curve = data.frame(x = g$x, estimate = est, conf.low = est - z * se,
                         conf.high = est + z * se)))
  }
  g  <- .hte_drop_levels(x)
  codes <- as.integer(g)
  if (!length(clusters)) clusters <- seq_along(s)
  groups <- lapply(seq_along(levels(g)),
                    function(j) which(codes == j & weights > 0))
  # Apply the existing support floors before allocating the joint covariance.
  # Unsupported levels retain their rows below without an influence column.
  eligible <- vapply(groups, function(i) {
    nt <- sum(w[i])
    nt >= 2 && length(i) - nt >= 2 &&
      (is.null(beyond) || (any(beyond[i] & w[i] == 1) &&
                             any(beyond[i] & w[i] == 0)))
  }, logical(1L))
  position <- cumsum(eligible)
  summary <- if (any(eligible))
    .hte_score_summary(s, groups[eligible], weights, clusters)
  lv <- do.call(rbind, lapply(levels(g), function(l) {
    j <- match(l, levels(g))
    i  <- groups[[j]]
    nt <- sum(w[i])
    k <- position[j]
    est <- if (eligible[j]) summary$estimate[k] else NA_real_
    se  <- if (eligible[j]) sqrt(summary$vcov[k, k]) else NA_real_
    data.frame(level = l, n = length(i), n_treat = nt, estimate = est,
               std.error = se, conf.low = est - z * se,
               conf.high = est + z * se, stringsAsFactors = FALSE)
  }))
  ok <- is.finite(lv$std.error) & lv$std.error > 0
  if (sum(ok) < 2L)
    return(list(type = "categorical", df = NA_integer_, p_het = NA_real_,
                levels = lv))
  th <- lv$estimate[ok]
  list(type = "categorical", df = sum(ok) - 1L,
       p_het = .hte_equal_p(th, summary$vcov[ok[eligible], ok[eligible], drop = FALSE]),
       levels = lv)
}


# ---- L1 public entry point -------------------------------------------------

#' Heterogeneous treatment effects with causal forests
#'
#' Fits one generalized random forest for a binary exposure and returns, in
#' one object, the average treatment effect on an absolute or relative scale,
#' subgroup averages of the conditional average treatment effect (CATE), the
#' per-row CATE and doubly robust scores for drawing CATE curves, and the
#' fitted forest. Arguments follow [RegR::get_eff()] where the two overlap.
#'
#' @param data A data frame with unique column names holding every column named
#'   below. Used columns must be vectors; matrix, array, complex and infinite
#'   values are rejected. The output names
#'   `.cate` and `.dr_score` are reserved and must not already be columns.
#'   Formula-special column names are handled internally and retained in output.
#'   Continuous diagnostics rescale extreme units internally without changing
#'   the reported or plotted scales.
#' @param cat_var Length-1 character. The binary exposure column: `0`/`1`,
#'   logical, or a two-level factor or character column whose **second** level
#'   is the treated arm, as in [get_PSW()]. Unlike [RegR::get_eff()], exactly
#'   one exposure is analysed. It must not be an outcome column.
#' @param sub_var Character vector of categorical subgroup columns, or `NULL`
#'   (default). Each level gets one `$subgroup` row per estimand and measure.
#'   Numeric columns with more than 5 distinct values are rejected; cut them
#'   into groups first. Columns missing from `adj_var` are added to the forest
#'   covariates with a message, because a subgroup estimate is only guaranteed
#'   for variables the forest conditions on. A patient whose value is missing
#'   is left out of that column's rows.
#' @param adj_var Character vector of covariates the forest conditions on, or
#'   `NULL`. Factor, character and logical columns are encoded as
#'   `factor_encoding` sets. Missing values are kept and left to grf, which
#'   splits on missingness; a missing factor value leaves its column or
#'   columns missing. A categorical covariate with one observed level becomes
#'   a constant column, preserving its missing values. Other column types,
#'   such as dates, are rejected:
#'   convert them to numbers first.
#'   Labelled columns use their underlying values; SPSS user-defined missing
#'   values become `NA`. `integer64` columns need the optional bit64 package
#'   and must lie in the exactly representable range from -2^53 to 2^53.
#' @param surv Outcome selector, following [RegR::get_eff()]:
#'   \itemize{
#'     \item `TRUE` (default): survival outcome in the fixed columns `time`
#'       (follow-up) and `DSS` (event, 0/1), fitted with
#'       [grf::causal_survival_forest()]. Every `DSS = 0` counts as
#'       censoring, a death from another cause included, so \eqn{S(t)} is
#'       net survival: the chance of no disease-specific death by \eqn{t} had
#'       other-cause deaths not occurred, assuming they are independent of it
#'       given the covariates. It is not one minus the cumulative incidence.
#'     \item A single column name: binary (coded 0/1) or continuous outcome,
#'       fitted with [grf::causal_forest()].
#'     \item `FALSE` (competing risks in `get_eff()`) is rejected: grf has no
#'       competing-risk forest.
#'   }
#' @param method Backend. Only `"grf"` is available.
#' @param factor_encoding How factor, character and logical covariates enter
#'   the forest:
#'   \describe{
#'     \item{`"integer"` (default)}{One column of level codes 1, ..., K in the
#'       order of the levels -- the factor's own order, alphabetical for
#'       character, `FALSE` before `TRUE` -- so trees split on thresholds of
#'       that order. It keeps the order of an ordered factor such as stage, but
#'       imposes an arbitrary one on a nominal factor.}
#'     \item{`"onehot"`}{One indicator column per level, with no reference
#'       level dropped, so a tree can split any single level off from the
#'       rest.}
#'   }
#'   Numeric covariates are unaffected. `$subgroup`, `p_het` and
#'   [plt_hte_dep()] use the original levels either way; only the forest and
#'   `$importance$n_col` see the encoding.
#' @param estimand Character vector, any of `"ATE"` (default), `"ATT"`,
#'   `"ATC"`, `"ATO"`, passed to grf as `target.sample` `"all"`, `"treated"`,
#'   `"control"` and `"overlap"`. Survival outcomes support `"ATE"` only.
#' @param measure Character vector, any of `"diff"` (default), `"ratio"`,
#'   `"OR"`; see the Effect measures section. Every measure takes every
#'   `estimand` that the outcome allows.
#' @param conf_level Confidence level of the Wald intervals. Default `0.95`.
#' @param time Single positive number: the time point \eqn{t} of a survival
#'   outcome, passed to grf as `horizon`. It defines the estimand and is fixed
#'   when the forest is grown, so another time point needs another call.
#'   Default `120`, as in [RegR::get_eff()]. Only accepted with `surv = TRUE`.
#'   Both arms need patients still followed beyond `time` (up to it for
#'   RMST): with none in an arm the call stops, because grf would return a
#'   near-null effect without warning, and with fewer than 10 it warns.
#'   For \eqn{S(t)} those patients reach grf as events just after `time`, as
#'   grf itself does for RMST: the estimand is unchanged, but grf's nuisance
#'   survival forest can split when events are rare (at 130,923 patients with
#'   1,043 events, 41 s instead of 236 s, and a CATE more stable across
#'   seeds). `$data` keeps the observed times.
#' @param ps Propensity score \eqn{e(x)} for the backend, or `NULL` (default)
#'   to let grf grow its own regression forest for it. A single string is
#'   either a column of `data` holding the score, or one of the [get_PSW()]
#'   methods `"glm"` / `"gbm"` / `"cbps"` / `"bart"` / `"super"`, fitted with
#'   [WeightIt::weightit()] on `cat_var ~ adj_var + sub_var` over the analysed
#'   rows; a numeric vector gives one score per row of `data`, or per analysed
#'   row. The score reaches the backend as `grf_args$W.hat`, so the two cannot
#'   both be given. A fitted score needs complete covariates, while grf itself
#'   splits on missing ones. Use it when grf's own forest reaches a propensity
#'   of exactly 0 or 1 -- it does wherever a covariate region holds one arm
#'   only, and the doubly robust scores are then undefined; a logistic score
#'   cannot reach the boundary.
#' @param trim Overlap region to keep, or `NULL` (default) to keep every row.
#'   `c(lower, upper)` drops the rows whose propensity falls outside, and
#'   `"cr"` takes Crump's optimal cut from the scores themselves, as
#'   [get_PSW()]'s `trim_args` does. It needs a propensity to work on, from
#'   `ps` or from `grf_args$W.hat`. Trimming changes the estimand to the
#'   effect in the region kept, so report how many rows went: `print()` and
#'   `attr(x, "analysis")$n_trimmed` carry the count.
#' @param grf_args Named list forwarded to [grf::causal_forest()] or
#'   [grf::causal_survival_forest()], for example `num.trees`, `seed`,
#'   `tune.parameters` or a known propensity `W.hat` (as in a trial). `X`,
#'   `Y`, `W`, `D` and `horizon` are set by `get_hte()`. For survival outcomes
#'   `target` defaults to `"survival.probability"` (grf's own default is
#'   `"RMST"`); `target = "RMST"` switches to restricted mean survival time up
#'   to `time`. Per-row fields (`W.hat`, `Y.hat`, `sample.weights`,
#'   `clusters`) may be given for every row of `data` -- rows dropped for a
#'   missing `cat_var` or outcome are dropped from them too -- or for the
#'   rows analysed only. `clusters` and `sample.weights` are only supported
#'   with `measure = "diff"`. Each arm needs at least two positive-weight
#'   complete rows. Required out-of-bag predictions are computed once
#'   and reused internally if grf has not cached them; the returned forest
#'   retains the backend's original cache setting with `keep_trees = TRUE`
#'   and carries them without its trees.
#'   Without `num.trees`, grf grows its default 2000 trees, or 200 when more
#'   than 10,000 rows are analysed, with a message:
#'   at 100,000 survival rows that took 13 s instead of 83 s with the same
#'   ATE, while the per-patient CATE is noisier. For a survival outcome with
#'   many distinct times, a coarse `failure.times` grid (for example `0:120`
#'   for months) is what bounds time and memory. Patients followed past
#'   `time` reach grf as events at the first such follow-up; a grid with no
#'   point between `time` and it gets that point, since grf moves every time
#'   down to the grid point at or before it and would otherwise count them
#'   as deaths at `time`.
#' @param keep_trees Logical. `FALSE` (default) drops the forest's trees from
#'   `$fit` before returning. The per-patient fields stay, with the
#'   out-of-bag predictions cached, so every estimate, `plt_hte_sub()`,
#'   `plt_hte_rate()`, `plt_hte_cate()` and the `"cate"` / `"dr"` layers of
#'   `plt_hte_dep()` give the same results; at 40,825 survival rows and 2000
#'   trees the saved result shrank from 209 MB to 4 MB. Predicting at new
#'   covariate values needs the trees: `get_hte_pdp()`, `get_hte_ale()`,
#'   `get_hte_shp()`, `plt_hte_dep()` with `display = "pdp"` or
#'   `type = "heat"`, and `plt_hte_cate(show_ci = TRUE)` stop with a message
#'   on a result without them. `TRUE` keeps the complete grf forest.
#' @param verbose Logical. `TRUE` reports how many rows were dropped for a
#'   missing `cat_var` or outcome. Default `FALSE`.
#'
#' @section Effect measures:
#' Every measure compares the mean outcome of the two arms:
#'
#' | Outcome | `"diff"` | `"ratio"` | `"OR"` |
#' |:--|:--|:--|:--|
#' | continuous | mean difference | ratio of means (needs positive means) | -- |
#' | binary (0/1) | risk difference | risk ratio | odds ratio |
#' | survival, `target = "survival.probability"` | \eqn{S_1(t) - S_0(t)} | event-risk ratio \eqn{(1 - S_1(t)) / (1 - S_0(t))} | odds ratio of the event by \eqn{t} |
#' | survival, `target = "RMST"` | RMST difference | RMST ratio | -- |
#'
#' `"diff"` is [grf::average_treatment_effect()] itself. `"ratio"` and `"OR"`
#' come from arm-specific AIPW scores backed out of the forest, whose
#' difference reproduces [grf::get_scores()] exactly. Their intervals and
#' p-values are Wald tests on the log scale with an influence-function
#' (delta-method) standard error, and `std.error` is reported on that log
#' scale. For a survival probability the relative measures compare the event
#' risk \eqn{1 - S(t)}, so a value below 1 favours treatment, as a hazard
#' ratio would, while `"diff"` stays on the survival scale of
#' [RegR::get_eff()]. A hazard ratio itself is not available: a causal forest
#' estimates contrasts of mean outcomes, which a hazard ratio is not.
#'
#' For the ATT, ATC and ATO, `"ratio"` and `"OR"` weight each patient's arm
#' scores by \eqn{h(x)} = \eqn{e(x)}, \eqn{1 - e(x)} or
#' \eqn{e(x)(1 - e(x))}, the balancing weights of the PSweight package, so the
#' arm means \eqn{\sum h g_w / \sum h} are those of the treated, the controls
#' or the overlap population; the standard error takes \eqn{e(x)} as known,
#' as grf does. `"diff"` stays grf's own estimate of each estimand, which for
#' the ATO is a residual regression rather than a weighted mean of the
#' scores, so the two can differ slightly. The ATO keeps every patient where
#' propensities come close to 0 or 1, while the ATE leans on the few treated
#' patients whose propensity is near 0: among 161,829 patients with
#' propensities from 0.003 to 0.919, the ratio of two subgroup odds ratios
#' was 0.79 (P = 0.14) for the ATE, 0.50 (P < 0.001) for the ATO and 0.45 in
#' a logistic interaction model (PTC M1, paper 1, 2026-12-04).
#'
#' If a propensity (`W.hat`, estimated or supplied) is exactly 0 or 1, ordinary
#' AIPW scores are undefined. A call requesting only `ATO` on the difference
#' scale still returns grf's overlap estimate: boundary `.dr_score` values and
#' all `p_het` values are `NA`, with a warning. Other requests stop.
#' Boundary propensities on zero-weight patients do not invalidate inference
#' for the positive-weight patients; their own `.dr_score` remains `NA`.
#' Propensities at or beyond 0.05 and 0.95 give
#' one warning with their range, which grf itself would repeat for every
#' estimand and subgroup.
#'
#' Requested combinations that are not available -- `"OR"` for a continuous
#' outcome or RMST, a survival estimand other than the ATE -- are skipped
#' with a message; the call stops
#' only when none remains.
#'
#' @section Subgroups:
#' `estimate` is the doubly robust effect within the subgroup:
#' [grf::average_treatment_effect()] with `subset` for `"diff"`, and the arm
#' scores averaged over the subgroup, tilted to the estimand, for `"ratio"`
#' and `"OR"`. `cate_mean` is
#' mean of the out-of-bag CATE using both estimand weights and the forest's
#' observation weights (including equal cluster weights). It is given
#' for `"diff"` rows only and only as a description: forest estimates are
#' shrunk towards the overall mean, so it carries no interval. `p_inter` tests
#' whether the subgroup estimates of one `sub_var` are equal (Wald
#' chi-square with K - 1 degrees of freedom, on the log scale for `"ratio"`
#' and `"OR"`). Shared clusters contribute cross-group covariance; marginal
#' variances retain grf's convention (including its plug-in variance for
#' ATT/ATC). A subgroup in which an arm has no patient followed beyond
#' `time` gets `NA`, like one with fewer than two patients in an arm.
#' These support checks count positive-weight patients only. A subgroup with
#' fewer than two positive-weight clusters is also unavailable, with a warning;
#' valid overall and other subgroup estimates are retained.
#' Zero-weight patients are excluded before estimating differences and their
#' covariance, including the overlap regression for ATO.
#' They also do not contribute to follow-up support or the common covariate
#' range of survival CATE curves.
#' Explicit `NA` factor levels are included in subgroup and categorical
#' heterogeneity tests; genuinely missing factor codes are excluded.
#'
#' @section CATE curves:
#' `$data` supports two univariate curves over a covariate `x`. Regressing
#' `.dr_score` on a smooth function of `x`, for example
#' `lm(.dr_score ~ splines::ns(x, 4), data = res$data)` with heteroskedasticity
#' robust standard errors, estimates a projection of \eqn{E[\tau(X) \mid x]}.
#' Its pointwise Wald intervals rely on identification, nuisance-estimation
#' and projection assumptions; they are not simultaneous confidence bands.
#' Plotting `.cate` against `x` shows the forest's own
#' out-of-bag estimates, whose smoother bands are not confidence intervals.
#' `p_het` and the doubly robust layer of [plt_hte_dep()] use the forest's
#' observation weights and cluster-robust covariance when clusters are supplied.
#' A degenerate spline or calibration regression, or a failed or non-finite
#' HC3 covariance calculation, gives an unavailable diagnostic
#' (`NA`, with a warning) without discarding valid average-effect estimates.
#'
#' @section Interpreting heterogeneity tests:
#' `p_het` describes a separate, univariate projection for each covariate on
#' the ATE difference scale, with the forest's observation weights. It does
#' not switch to ATT, ATC, ATO, ratio or OR when those effects are requested.
#' A non-significant spline test does not rule out other nonlinear patterns
#' or interactions, and a significant result does not establish that this
#' covariate modifies the effect independently of correlated covariates.
#' The reported p-values are unadjusted. When screening several covariates,
#' pre-specify the testing family and consider a correction such as
#' `p.adjust(res$importance$p_het, method = "BH")`. [get_hte_unihtee()]
#' reports the linear version of this projection -- a signed slope per SD
#' (the TEM-VIP of the `unihtee` package) with its interval and a BH-adjusted
#' p-value, on the difference, ratio or OR scale.
#'
#' @section Calibration:
#' `$calibration` is the calibration test of [grf::test_calibration()]: the
#' outcome residual \eqn{Y - m(X)} is regressed on \eqn{W - e(X)} times the
#' mean out-of-bag CATE and times each patient's deviation from that mean,
#' with grf's cluster-robust HC3 standard errors. A `mean.forest.prediction`
#' coefficient of 1 says the average CATE is right; a
#' `differential.forest.prediction` coefficient of 1 says its variation
#' around that average is well calibrated, and one significantly above 0 is
#' an omnibus test that the effect varies at all. `p.value` is one-sided
#' (coefficient > 0), as in grf. grf runs the test on a `causal_forest` only,
#' where, with positive observation weights, `$calibration` equals
#' `grf::test_calibration(res$fit)`; for a
#' survival outcome the same regression runs on the censoring-adjusted
#' residual the `causal_survival_forest` keeps.
#' Zero-weight patients are excluded from this regression and its covariance.
#' Non-finite predictions or residuals on positive-weight rows, or a failed
#' calibration regression, leave both calibration rows unavailable with a
#' warning. The other results remain available; rows are not silently omitted.
#' Clustered analyses require at least two positive-weight clusters after
#' dropping patients with missing exposure or outcome; this is checked before
#' growing the forest.
#'
#' @return An object of class `hte_res`: a list of
#'   \describe{
#'     \item{`stats`}{Tibble with one row per estimand and measure: `method`,
#'       `estimand`, `measure`, `estimate`, `std.error`, `conf.low`,
#'       `conf.high`, `p.value`, `n`, `n_treat`.}
#'     \item{`subgroup`}{Tibble with one row per `sub_var` level, estimand and
#'       measure: `sub_var`, `level`, `estimand`, `measure`, `n`, `n_treat`,
#'       `estimate`, `std.error`, `conf.low`, `conf.high`, `p.value`,
#'       `cate_mean`, `p_inter`. `NULL` without `sub_var`.}
#'     \item{`importance`}{Tibble with one row per covariate, sorted by
#'       `importance`: `variable`, `importance` ([grf::variable_importance()]
#'       summed over the covariate's design columns, so the column sums to 1)
#'       `n_col` (how many design columns the covariate occupies), `df` and
#'       `p_het`. The first two columns are what `MLR::plt_bar_per()` reads,
#'       so `plt_bar_per(res$importance)` plots it directly. `importance` is a
#'       depth-weighted split frequency, not a test: covariates with more
#'       columns or more distinct values score higher even without any effect
#'       modification. `p_het` is a Wald test on a univariate AIPW projection:
#'       equal available-level means for a categorical covariate (`df` =
#'       levels - 1, matching `p_inter` for ATE differences), and zero
#'       natural-spline terms (`df` = 2, HC3 errors) for
#'       a numeric one with more than 5 distinct values. Levels with fewer
#'       than two patients in either arm are left out, and so, for a survival
#'       outcome, are levels in which an arm has no patient followed beyond
#'       `time`, as in `$subgroup`; the spline of a numeric covariate keeps
#'       only the values that patients followed beyond `time` reach in both
#'       arms. [plt_hte_dep()] draws the same estimates.}
#'     \item{`calibration`}{Tibble with one row per coefficient of the
#'       calibration test, `mean.forest.prediction` and
#'       `differential.forest.prediction`: `term`, `estimate`, `std.error`,
#'       `statistic`, `p.value` (one-sided); see the Calibration section.}
#'     \item{`data`}{The rows analysed plus `.cate`, the out-of-bag
#'       CATE, and `.dr_score`, the AIPW score (equal to
#'       [grf::get_scores()] at interior propensities). Both are on the `"diff"` scale whatever
#'       `measure` is.}
#'     \item{`fit`}{The grf forest, without its trees unless
#'       `keep_trees = TRUE`; its out-of-bag predictions are cached either way.}
#'   }
#'   Analysis metadata is attached as `attr(x, "analysis")`, including the
#'   covariates actually used, the treated level, the propensity range
#'   (`ps_range`), the seed of the forest and the `grf_args` it was fitted
#'   with, which [plt_hte_rate()] refits with.
#'   Rows missing `cat_var` or the outcome are dropped. Missing covariates are
#'   left to grf, and each subgroup row, `p_het` and [plt_hte_dep()] panel
#'   uses the patients whose value of that covariate is observed.
#'
#' @references
#' Wager S, Athey S (2018). Estimation and inference of heterogeneous
#' treatment effects using random forests. \emph{Journal of the American
#' Statistical Association} 113(523):1228-1242.
#'
#' Athey S, Tibshirani J, Wager S (2019). Generalized random forests.
#' \emph{The Annals of Statistics} 47(2):1148-1178.
#'
#' Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023). Estimating
#' heterogeneous treatment effects with right-censored data via causal
#' survival forests. \emph{Journal of the Royal Statistical Society Series B}
#' 85(2):179-211.
#'
#' @seealso [RegR::get_eff()] for regression-based effects and hazard ratios;
#'   [get_PSW()] for the propensity score and weighting diagnostics.
#'
#' @examplesIf requireNamespace("grf", quietly = TRUE)
#' \donttest{
#' set.seed(20260923)
#' n <- 800
#' d <- data.frame(age = rnorm(n, 60, 10), x2 = rnorm(n),
#'                 sex = factor(sample(c("F", "M"), n, replace = TRUE)))
#' d$z <- rbinom(n, 1, plogis(0.3 * d$x2))
#' d$y <- rbinom(n, 1, plogis(-1 + 0.5 * d$x2 + d$z * (0.3 + 0.8 * (d$sex == "M"))))
#'
#' # Binary outcome: risk difference, risk ratio and odds ratio, by sex
#' res <- get_hte(d, cat_var = "z", sub_var = "sex", adj_var = c("age", "x2"),
#'                surv = "y", measure = c("diff", "ratio", "OR"),
#'                grf_args = list(num.trees = 500, seed = 1))
#' res
#'
#' # CATE curve over age: AIPW scores smoothed (valid intervals) and the
#' # out-of-bag CATE (descriptive)
#' curve_fit <- lm(.dr_score ~ poly(age, 3), data = res$data)
#' plot(res$data$age, res$data$.cate, xlab = "age", ylab = "CATE")
#'
#' # Survival: S(t) difference and event-risk ratio at t = 60
#' ev   <- rexp(n, 0.02 * exp(0.3 * d$x2 - 0.5 * d$z))
#' cens <- pmin(rexp(n, 0.01), 120)
#' d$time <- pmin(ev, cens)
#' d$DSS  <- as.integer(ev <= cens)
#' get_hte(d, cat_var = "z", adj_var = c("age", "x2", "sex"), surv = TRUE,
#'         time = 60, measure = c("diff", "ratio"),
#'         grf_args = list(num.trees = 500, seed = 1))
#' }
#'
#' @export
get_hte <- function(data,
                    cat_var,
                    sub_var    = NULL,
                    adj_var    = NULL,
                    surv       = TRUE,
                    method     = "grf",
                    factor_encoding = c("integer", "onehot"),
                    estimand   = "ATE",
                    measure    = "diff",
                    conf_level = 0.95,
                    time       = 120,
                    ps         = NULL,
                    trim       = NULL,
                    grf_args   = list(),
                    keep_trees = FALSE,
                    verbose    = FALSE) {

  method <- match.arg(method, "grf")
  factor_encoding <- match.arg(factor_encoding)
  if (!requireNamespace("grf", quietly = TRUE))
    stop("Package 'grf' is required for method = \"grf\".", call. = FALSE)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("`conf_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  if (!isTRUE(keep_trees) && !isFALSE(keep_trees))
    stop("`keep_trees` must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(ps) && !(is.numeric(ps) && length(ps) > 1L) &&
      !(is.character(ps) && length(ps) == 1L && !is.na(ps)))
    stop(sprintf("`ps` must be one propensity per row of `data`, or a single string: a column of `data` or one of %s.",
                 paste0("\"", .PSW_PS_METHODS, "\"", collapse = " / ")),
         call. = FALSE)
  if (!is.null(trim)) {
    if (!identical(trim, "cr"))
      trim <- .psw_bounds(trim[1L], if (length(trim) > 1L) trim[2L] else NA_real_,
                          "trim")
    if (is.null(ps) && is.null(grf_args$W.hat))
      stop("`trim` keeps the rows whose propensity lies inside its bounds, so it needs `ps` or `grf_args$W.hat`.",
           call. = FALSE)
  }
  if (!is.character(estimand) || !length(estimand))
    stop("`estimand` must be a character vector.", call. = FALSE)
  est_all  <- names(.HTE_ESTIMANDS)
  estimand <- est_all[est_all %in%
                        match.arg(toupper(estimand), est_all, several.ok = TRUE)]
  measure  <- .HTE_MEASURES[.HTE_MEASURES %in%
                              match.arg(measure, .HTE_MEASURES, several.ok = TRUE)]

  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)))
    stop("`data` must be a non-empty data frame with unique column names.",
         call. = FALSE)
  clash <- intersect(c(".cate", ".dr_score"), names(data))
  if (length(clash))
    stop(sprintf("`data` already has column(s) %s, which get_hte() writes. Rename them first.",
                 paste0("`", clash, "`", collapse = ", ")), call. = FALSE)
  cat_var <- .sens_check_col(cat_var, data, "cat_var", n = 1L)
  if (is.null(cat_var)) stop("`cat_var` is required.", call. = FALSE)
  sub_var <- setdiff(.sens_check_col(sub_var, data, "sub_var"), cat_var)
  adj_var <- setdiff(.sens_check_col(adj_var, data, "adj_var"), cat_var)
  if (!length(sub_var)) sub_var <- NULL
  if (!length(adj_var)) adj_var <- NULL

  # ---- Outcome: surv = TRUE reads the fixed get_eff() columns -------------
  if (isFALSE(surv))
    stop("`surv = FALSE` (competing risks) is not supported: grf has no competing-risk forest.",
         call. = FALSE)
  is_surv <- isTRUE(surv)
  if (is_surv) {
    outcome <- c("time", "DSS")
    if (!all(outcome %in% names(data)))
      stop("`surv = TRUE` requires the columns `time` and `DSS`.", call. = FALSE)
    if (!is.numeric(time) || length(time) != 1L || is.na(time) || time <= 0)
      stop("`time` must be a single positive number.", call. = FALSE)
  } else {
    if (!is.character(surv) || length(surv) != 1L || is.na(surv))
      stop("`surv` must be TRUE (columns `time` / `DSS`) or a single outcome column name.",
           call. = FALSE)
    outcome <- .sens_check_col(surv, data, "surv", n = 1L)
    if (!missing(time))
      stop("`time` only applies to survival outcomes (`surv = TRUE`).",
           call. = FALSE)
  }

  if (cat_var %in% outcome)
    stop("`cat_var` must not be an outcome column.", call. = FALSE)

  # ---- Covariates: subgroup variables must enter the forest ---------------
  covars <- unique(c(adj_var, sub_var))
  if (!length(covars))
    stop("Supply at least one covariate through `adj_var` or `sub_var`.",
         call. = FALSE)
  if (any(covars %in% outcome))
    stop(sprintf("`adj_var` / `sub_var` must not include the outcome column(s) %s.",
                 paste0("`", intersect(covars, outcome), "`", collapse = ", ")),
         call. = FALSE)
  # model.matrix() would otherwise reinterpret integer64 storage as doubles,
  # and complete.cases() does not recognise SPSS user-defined missing values.
  for (v in unique(c(cat_var, outcome, covars))) {
    x <- data[[v]]
    if (!is.null(dim(x)) || is.list(x))
      stop(sprintf("Column `%s` must be a vector, not a matrix, array or list column.",
                   v), call. = FALSE)
    if (is.complex(x))
      stop(sprintf("Column `%s` must not contain complex values.", v), call. = FALSE)
    if (inherits(x, "integer64")) {
      if (!requireNamespace("bit64", quietly = TRUE))
        stop("Package 'bit64' is required for integer64 columns.", call. = FALSE)
      if (any(x < -(2^53) | x > 2^53, na.rm = TRUE))
        stop(sprintf("Column `%s` has integer64 values outside the exact double range [-2^53, 2^53].",
                     v), call. = FALSE)
      data[[v]] <- as.double(x)
    } else if (inherits(x, "haven_labelled")) {
      na_values <- attr(x, "na_values", exact = TRUE)
      na_range <- attr(x, "na_range", exact = TRUE)
      attributes(x) <- NULL
      if (inherits(data[[v]], "haven_labelled_spss")) {
        miss <- is.na(x) | x %in% na_values
        if (length(na_range) == 2L)
          miss <- miss | (x >= na_range[1L] & x <= na_range[2L])
        x[miss] <- NA
      }
      data[[v]] <- x
    }
    if (is.numeric(data[[v]]) && any(is.infinite(data[[v]])))
      stop(sprintf("Column `%s` must not contain infinite values; use NA for missingness.",
                   v), call. = FALSE)
  }
  # Anything else -- a Date is not is.numeric() -- would be one-hot encoded
  # into one column per distinct value.
  odd <- covars[!vapply(data[covars], function(x) is.numeric(x) ||
                          is.factor(x) || is.character(x) || is.logical(x),
                        logical(1L))]
  if (length(odd))
    stop(sprintf("Covariate column(s) %s must be numeric, factor, character or logical; convert a date, for example, to years since a reference date.",
                 paste0("`", odd, "`", collapse = ", ")), call. = FALSE)
  for (v in sub_var) {
    x <- data[[v]]
    if (is.numeric(x) && length(unique(x[!is.na(x)])) > 5L)
      stop(sprintf("`sub_var` column `%s` is numeric with more than 5 distinct values; cut it into groups first.",
                   v), call. = FALSE)
  }
  added <- setdiff(sub_var, adj_var)
  if (length(added))
    cli::cli_inform(c("i" = paste(
      "Added {.field {added}} to the forest covariates: subgroup estimates",
      "are only guaranteed for variables the forest conditions on.")))

  # Only the exposure and the outcome must be complete. grf splits on missing
  # covariates itself, so dropping those rows -- or letting a sub_var shrink
  # the overall sample -- would only throw patients away.
  keep <- stats::complete.cases(data[c(cat_var, outcome)])
  data <- .sens_complete(data, c(cat_var, outcome), verbose)
  empty <- covars[vapply(data[covars], function(x) all(is.na(x)), logical(1L))]
  if (length(empty))
    stop(sprintf("Covariate column(s) %s have no observed value.",
                 paste0("`", empty, "`", collapse = ", ")), call. = FALSE)
  tz <- .psw_treat(data[[cat_var]], cat_var, arg = "cat_var")
  W  <- tz$z
  if (sum(W == 1L) < 2L || sum(W == 0L) < 2L)
    stop("Both arms of `cat_var` need at least two complete rows.",
         call. = FALSE)

  # ---- Propensity score and overlap trimming -------------------------------
  # grf grows its own regression forest for e(x). It reaches exactly 0 or 1
  # wherever a covariate region holds one arm only -- most easily when one arm
  # holds most of the cohort -- and the doubly robust scores are undefined
  # there. A logistic score cannot reach the boundary, so `ps` removes that
  # failure, and the same score is what `trim` defines the overlap region on.
  # Trimming here, before `Y`, `D` and `X` are taken from `data`, keeps every
  # per-row object aligned: `keep` tracks the analysed rows for the per-row
  # fields of `grf_args` below.
  ps_lab   <- NULL
  n_trim   <- 0L
  score    <- NULL
  trim_out <- NULL
  # The cohort as it reached the forest, kept whole: `trim` subsets `data` and
  # `W` below, and the N column of plt_hte_sub() counts these instead, so the
  # figure agrees with the Table 1 and the flow diagram of the same paper.
  data_pre <- data
  W_pre    <- W
  if (!is.null(ps)) {
    if (!is.null(grf_args$W.hat))
      stop("Give the propensity either as `ps` or as `grf_args$W.hat`, not both.",
           call. = FALSE)
    if (is.numeric(ps)) {
      if (length(ps) == length(keep) && !all(keep)) ps <- ps[keep]
      if (length(ps) != nrow(data))
        stop(sprintf("`ps` holds %d value(s) for %d analysed row(s).",
                     length(ps), nrow(data)), call. = FALSE)
      score  <- as.numeric(ps)
      ps_lab <- "supplied"
    } else if (ps %in% names(data)) {
      score  <- as.numeric(data[[ps]])
      ps_lab <- sprintf("column `%s`", ps)
    } else {
      ps_lab <- match.arg(ps, .PSW_PS_METHODS)
      if (!length(covars))
        stop("A fitted propensity needs covariates: give `adj_var` or `sub_var`.",
             call. = FALSE)
      na_cov <- covars[vapply(data[covars], anyNA, logical(1L))]
      if (length(na_cov))
        stop(sprintf("A fitted propensity needs complete covariates, but %s hold missing values -- grf itself splits on them. Supply the score through `ps` or drop those columns.",
                     paste0("`", na_cov, "`", collapse = ", ")), call. = FALSE)
      score <- .psw_fit(data, cat_var, covars, ps_lab, list())$ps
    }
    if (anyNA(score) || any(!is.finite(score)))
      stop("The propensity score must be non-missing and finite.", call. = FALSE)
  } else if (!is.null(trim)) {
    score  <- as.numeric(grf_args$W.hat)
    if (length(score) == length(keep) && !all(keep)) score <- score[keep]
    ps_lab <- "supplied"
  }
  if (!is.null(trim)) {
    b <- if (identical(trim, "cr")) {
      a <- .psw_crump(score)
      c(a, 1 - a)
    } else trim
    out      <- !is.finite(score) | score < b[1L] | score > b[2L]
    n_trim   <- sum(out)
    trim_out <- out
    if (n_trim) {
      if (all(out))
        stop(sprintf("`trim` keeps no row: every propensity lies outside %s to %s.",
                     format(b[1L]), format(b[2L])), call. = FALSE)
      data       <- data[!out, , drop = FALSE]
      W          <- W[!out]
      score      <- score[!out]
      keep[keep] <- !out
      if (sum(W == 1L) < 2L || sum(W == 0L) < 2L)
        stop(sprintf("`trim` leaves fewer than two rows in an arm of `%s`.",
                     cat_var), call. = FALSE)
    }
    if (isTRUE(verbose))
      cli::cli_inform(c("i" = "Trimmed {n_trim} row{?s} outside the propensity range {format(b[1L])} to {format(b[2L])}."))
    ps_lab <- sprintf("%s, trimmed %s to %s", ps_lab, format(b[1L]), format(b[2L]))
  }
  # The score reaches the backend the same way a known propensity does.
  if (!is.null(score)) grf_args$W.hat <- score

  if (is_surv) {
    Y <- data[["time"]]
    D <- data[["DSS"]]
    if (is.logical(D)) D <- as.integer(D)
    if (!is.numeric(Y) || !is.numeric(D) || !all(D %in% c(0, 1)))
      stop("`surv = TRUE` needs a numeric `time` column and a `DSS` column coded 0/1.",
           call. = FALSE)
    type <- "survival"
  } else {
    Y <- data[[outcome]]
    if (is.logical(Y)) Y <- as.integer(Y)
    if (!is.numeric(Y))
      stop(sprintf("Outcome column `%s` must be numeric or logical; code a binary outcome as 0/1.",
                   outcome), call. = FALSE)
    u <- unique(Y)
    if (length(u) == 2L && !all(u %in% c(0, 1)))
      stop(sprintf("Outcome column `%s` has two values; code a binary outcome as 0/1.",
                   outcome), call. = FALSE)
    type <- if (all(u %in% c(0, 1))) "binary" else "continuous"
  }

  # ---- Backend arguments ---------------------------------------------------
  fun <- if (is_surv) grf::causal_survival_forest else grf::causal_forest
  # Name the argument that sets a reserved field, rather than calling it
  # "unknown" and listing every other grf argument.
  fixed <- c(X = "`adj_var` / `sub_var`", Y = "`surv`", W = "`cat_var`",
             D = "`surv = TRUE` (column `DSS`)", horizon = "`time`")
  hit <- intersect(names(grf_args), names(fixed))
  if (length(hit))
    stop(sprintf("`grf_args` cannot set %s: get_hte() sets %s.",
                 paste0("`", hit, "`", collapse = ", "),
                 paste(sprintf("`%s` from %s", hit, fixed[hit]),
                       collapse = " and ")), call. = FALSE)
  grf_args <- .merge_named_arg(
    grf_args, list(), "grf_args",
    allowed = setdiff(names(formals(fun)), c("X", "Y", "W", "D", "horizon")))
  # A per-row field given for every row of `data` follows the rows kept above;
  # one already matching the rows analysed passes unchanged.
  for (f in intersect(c("W.hat", "Y.hat", "sample.weights", "clusters"),
                      names(grf_args)))
    if (!all(keep) && length(grf_args[[f]]) == length(keep))
      grf_args[[f]] <- grf_args[[f]][keep]
  # Support checks below need the same valid observation weights as grf.
  positive <- rep(TRUE, length(W))
  if (!is.null(grf_args$sample.weights)) {
    wt <- grf_args$sample.weights
    if (length(wt) != length(W))
      stop("`grf_args$sample.weights` has incorrect length.", call. = FALSE)
    if (anyNA(wt) || any(wt < 0) || any(is.infinite(wt)))
      stop("`grf_args$sample.weights` must be nonnegative and without missing or infinite values.",
           call. = FALSE)
    positive <- wt > 0
  }
  cl <- grf_args$clusters
  if (length(cl)) {
    if (mode(cl) != "numeric" || length(cl) != length(W) ||
        any(!is.finite(cl)) || any(cl != floor(cl)))
      stop("`grf_args$clusters` must contain one finite integer per analysed row.",
           call. = FALSE)
    if (length(unique(cl[positive])) < 2L)
      stop("`grf_args$clusters` requires at least two positive-weight clusters among the analysed rows.",
           call. = FALSE)
  }
  if (sum(W[positive] == 1L) < 2L || sum(W[positive] == 0L) < 2L)
    stop("Both arms of `cat_var` need at least two positive-weight complete rows.",
         call. = FALSE)
  # grf grows 2000 trees by default. Above 10,000 rows a call that sets no
  # num.trees grows 200: at 100,000 survival rows 13 s instead of 83 s, the
  # same ATE, and a per-patient CATE correlated 0.95 with 2000 trees'.
  if (is.null(grf_args[["num.trees"]]) && length(W) > 10000L) {
    grf_args$num.trees <- 200L
    cli::cli_inform(c("i" = paste(
      "Growing 200 trees for {length(W)} rows, more than 10,000, instead of",
      "grf's 2000; set {.code grf_args = list(num.trees = )} to change it.")))
  }
  target <- NULL
  if (is_surv) {
    target <- match.arg(
      if (is.null(grf_args$target)) "survival.probability" else grf_args$target,
      c("survival.probability", "RMST"))
    grf_args$target <- target
  }

  # ---- Follow-up past the time point ----------------------------------------
  # grf identifies S(t) or RMST(t) only from patients still followed at `time`
  # (its source uses Y > horizon for a survival probability, Y >= horizon for
  # RMST). With none left in an arm it returns a near-null effect without a
  # warning -- measured 0.018 against a true 0.154 -- so stop here instead.
  beyond <- NULL
  if (is_surv) {
    beyond  <- if (target == "RMST") Y >= time else Y > time
    past    <- if (target == "RMST") "up to" else "beyond"
    arms    <- c(1L, 0L)
    arm_lab <- c(tz$treated,
                 setdiff(levels(factor(data[[cat_var]])), tz$treated)[1L])
    n_after <- vapply(arms, function(a) sum(beyond & W == a & positive), integer(1L))
    if (any(n_after == 0L)) {
      k <- which(n_after == 0L)[1L]
      followup <- Y[W == arms[k] & positive]
      stop(sprintf("No %spatient with `%s` = %s is followed %s `time` = %s (longest follow-up %s), so the effect at that time is not identified; choose a smaller `time`.",
                   if (is.null(grf_args$sample.weights)) "" else "positive-weight ",
                   cat_var, arm_lab[k], past, format(time),
                   format(if (length(followup)) max(followup) else NA_real_)),
           call. = FALSE)
    }
    if (any(n_after < 10L))
      warning(sprintf("Few patients are followed %s `time` = %s: %s. The estimate at that time rests on them.",
                      past, format(time),
                      paste(sprintf("%d with `%s` = %s", n_after, cat_var,
                                    arm_lab), collapse = ", ")),
              call. = FALSE)
  }

  # ---- Requested estimand x measure grid -----------------------------------
  grid <- expand.grid(estimand = estimand, measure = measure,
                      stringsAsFactors = FALSE)
  why <- vapply(seq_len(nrow(grid)), function(i) {
    e <- grid$estimand[i]
    m <- grid$measure[i]
    if (is_surv && e != "ATE") "grf's survival forest estimates the ATE only"
    else if (m == "OR" && (type == "continuous" || identical(target, "RMST")))
      "OR needs an outcome probability"
    else NA_character_
  }, character(1L))
  skipped <- sprintf("%s x %s: %s", grid$estimand, grid$measure, why)[!is.na(why)]
  if (all(!is.na(why)))
    stop(paste0("No requested estimand / measure combination is available:\n",
                paste0("* ", skipped, collapse = "\n")), call. = FALSE)
  if (length(skipped))
    cli::cli_inform(c("i" = "Skipped {length(skipped)} combination{?s}:",
                      stats::setNames(skipped, rep("*", length(skipped)))))
  grid <- grid[is.na(why), , drop = FALSE]
  if (any(grid$measure != "diff") &&
      any(c("clusters", "sample.weights") %in% names(grf_args)))
    stop("`ratio` and `OR` do not support `grf_args$clusters` or `grf_args$sample.weights`; use measure = \"diff\".",
         call. = FALSE)

  # ---- Fit and estimate ----------------------------------------------------
  # "integer" turns each factor, character and logical covariate into one
  # column of level codes 1..K first, so the forest splits on thresholds of
  # the level order; "onehot" gives one indicator column per level.
  xdat <- data[covars]
  fac <- covars[!vapply(xdat, is.numeric, logical(1L))]
  if (factor_encoding == "integer") {
    xdat[fac] <- lapply(xdat[fac],
                        function(x) as.integer(droplevels(as.factor(x))))
  } else {
    single <- fac[vapply(xdat[fac], function(x)
      length(unique(x[!is.na(x)])) == 1L, logical(1L))]
    # model.matrix() cannot contrast a single level. A numeric indicator
    # retains any missingness information that grf can still split on.
    xdat[single] <- lapply(xdat[single], function(x)
      ifelse(is.na(x), NA_real_, 1))
  }
  X   <- .sens_model_matrix(xdat, covars, one_hot = TRUE)
  if (is_surv) {
    yd <- .hte_surv_yd(Y, D, time, target, grf_args$failure.times)
    Y  <- yd$Y
    D  <- yd$D
    grf_args$failure.times <- yd$grid
  }
  fit <- do.call(fun, c(list(X = X, Y = Y, W = W),
                        if (is_surv) list(D = D, horizon = time),
                        grf_args))
  # A propensity of exactly 0 or 1 -- a regression forest reaches it when a
  # covariate region holds one arm only -- divides the AIPW score by zero:
  # ordinary AIPW and ratio scores fail, while overlap regression is still
  # available. This also checks a W.hat passed through grf_args.
  obs_wt <- .hte_weights(fit)
  bad <- (!is.finite(fit$W.hat) | fit$W.hat <= 0 | fit$W.hat >= 1) & obs_wt > 0
  if (any(!is.finite(fit$W.hat) | fit$W.hat < 0 | fit$W.hat > 1))
    stop("Estimated propensities must be finite and between 0 and 1.", call. = FALSE)
  if (any(bad) && !all(grid$estimand == "ATO" & grid$measure == "diff"))
    stop(sprintf("The estimated propensity of `%s` is exactly 0 or 1 for %d patient%s, so the doubly robust estimates are undefined. Restrict the data to the region of overlap (for example the patients get_PSW(trim_args = list(method = \"cr\")) keeps), drop covariates that fully determine `%s`, or pass a bounded `W.hat` in `grf_args`.",
                 cat_var, sum(bad), if (sum(bad) == 1L) "" else "s",
                 cat_var), call. = FALSE)
  if (any(bad))
    warning("ATO is estimated, but ordinary AIPW scores are unavailable at boundary propensities; p_het is set to NA.",
            call. = FALSE)
  # Keep the requested backend result while sharing one OOB prediction pass
  # among scores, average effects and calibration when the cache was disabled.
  raw_fit <- fit
  if (is.null(fit$predictions)) {
    oob <- stats::predict(fit)
    for (f in intersect(c("predictions", "debiased.error", "excess.error"), names(oob)))
      fit[[f]] <- oob[[f]]
  }
  s  <- .hte_arm_scores(fit)
  z  <- stats::qnorm(1 - (1 - conf_level) / 2)
  event_risk <- identical(target, "survival.probability")

  # grf repeats its overlap warning in every average_treatment_effect() call,
  # once per estimand and subgroup (18 times in one call, measured), so the
  # estimates below keep it quiet and one warning covers the whole sample.
  ps_rng    <- range(fit$W.hat)
  ps_warned <- FALSE
  quiet_ps  <- function(expr) withCallingHandlers(expr, warning = function(w) {
    if (startsWith(conditionMessage(w), "Estimated treatment propensities")) {
      ps_warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  })

  overall <- quiet_ps(.hte_estimate(fit, s, rep(TRUE, length(W)), grid,
                                    event_risk, z, "Overall", beyond))
  stats_tbl <- tibble::as_tibble(data.frame(
    method = method, overall, n = length(W), n_treat = sum(W),
    stringsAsFactors = FALSE))

  sub_tbl <- if (length(sub_var))
    quiet_ps(.hte_subgroup(fit, s, data, sub_var, grid, event_risk, z, beyond))
  if (ps_warned)
    warning(sprintf("Estimated propensities of `%s` range from %.3f to %.3f; grf flags values at or beyond 0.05 and 0.95, where effects are poorly identified. %s",
                    cat_var, ps_rng[1L], ps_rng[2L],
                    if (is_surv) "Trimming to the region of overlap, as get_PSW(trim_args = list(method = \"cr\")) does, is more stable."
                    else "estimand = \"ATO\", or trimming to the region of overlap as get_PSW(trim_args = list(method = \"cr\")) does, is more stable."),
            call. = FALSE)

  data$.cate     <- s$tau
  data$.dr_score <- s$g1 - s$g0

  # grf scores one importance per design column; summing a covariate's columns
  # gives one row per covariate, laid out for MLR::plt_bar_per() (a categorical
  # first column, then a numeric one). p_het is the doubly robust test that
  # plt_hte_dep() prints in its strips.
  src <- covars[attr(X, "assign")]
  vi  <- as.numeric(grf::variable_importance(fit))
  dr  <- if (any(bad)) lapply(covars, function(v)
    list(df = NA_integer_, p_het = NA_real_)) else
    lapply(covars, function(v) .hte_dr_var(data, v, W, z, .HTE_SPLINE_DF,
                                                beyond, obs_wt,
                                                fit$clusters, curve = FALSE))
  imp_tbl <- tibble::tibble(
    variable   = covars,
    importance = vapply(covars, function(v) sum(vi[src == v]), numeric(1L),
                        USE.NAMES = FALSE),
    n_col      = tabulate(attr(X, "assign"), nbins = length(covars)),
    df         = vapply(dr, function(r) r$df, integer(1L)),
    p_het      = vapply(dr, function(r) r$p_het, numeric(1L)))
  imp_tbl <- imp_tbl[order(imp_tbl$importance, decreasing = TRUE), ]
  if (!keep_trees) raw_fit <- .hte_drop_trees(raw_fit, fit)

  structure(
    list(stats = stats_tbl, subgroup = sub_tbl, importance = imp_tbl,
         calibration = .test_calibration(fit), data = data, fit = raw_fit),
    class = c("hte_res", "list"),
    analysis = list(
      method = method, backend = "grf",
      backend_version = as.character(utils::packageVersion("grf")),
      forest = class(fit)[1L], outcome_type = type,
      cat_var = cat_var, treated = tz$treated, surv = surv, outcome = outcome,
      sub_var = sub_var, adj_var = adj_var, covariates = covars,
      factor_encoding = factor_encoding,
      estimand = estimand, measure = measure, target = target,
      time = if (is_surv) time else NULL, conf_level = conf_level,
      n = length(W), n_treat = sum(W), ps_range = ps_rng,
      # The cohort as it arrived: its size, its treated count, and the rows
      # `trim` removed, kept whole so plt_hte_sub() can count any subgroup on
      # it (`$data` holds the analysed rows only).
      n_all = nrow(data_pre), n_treat_all = sum(W_pre),
      trimmed = if (n_trim) list(data = data_pre[trim_out, , drop = FALSE],
                                 treated = W_pre[trim_out] == 1L),
      ps = ps_lab, n_trimmed = n_trim,
      seed = fit[["seed"]], grf_args = grf_args, keep_trees = keep_trees,
      call = match.call()))
}


# ---- L3 print --------------------------------------------------------------

#' @export
#' @noRd
print.hte_res <- function(x, ...) {
  a <- attr(x, "analysis")
  UtilsR::pr_head("hte_res", a$forest, paste("grf", a$backend_version),
                  sprintf("n = %d (treated = %d)", a$n, a$n_treat))
  # target and time only for survival outcomes
  UtilsR::pr_kv(list(
    cat_var    = sprintf("%s (treated: %s)", a$cat_var, a$treated),
    outcome    = paste(a$outcome, collapse = " / "),
    target     = if (!is.null(a$time))
      sprintf("%s at time = %s", a$target, format(a$time)),
    conf_level = format(a$conf_level),
    propensity = sprintf("%srange %.3f to %.3f%s",
                         if (is.null(a$ps)) "" else paste0(a$ps, "; "),
                         a$ps_range[1L], a$ps_range[2L],
                         if (isTRUE(a$n_trimmed > 0L))
                           sprintf(" (%d row%s trimmed)", a$n_trimmed,
                                   if (a$n_trimmed == 1L) "" else "s")
                         else ""),
    trees      = if (is.null(x$fit[["_root_nodes"]]))
      "dropped (get_hte(keep_trees = TRUE) keeps them)"
  ))
  UtilsR::pr_section("Overall effect")
  print(x$stats)
  if (!is.null(x$subgroup)) {
    UtilsR::pr_section("Subgroups")
    print(x$subgroup)
  }
  if (!is.null(x$calibration)) {
    UtilsR::pr_section("Calibration (one-sided p)")
    print(x$calibration)
  }
  cat("\n")
  if (identical(a$target, "survival.probability") &&
      any(x$stats$measure != "diff"))
    UtilsR::pr_note("ratio / OR compare the event risk 1 - S(t); diff is S1(t) - S0(t).")
  UtilsR::pr_note("$data: .cate = out-of-bag CATE, .dr_score = AIPW score (diff scale).")
  UtilsR::pr_note("$importance: grf split frequency by covariate (not a test) + p_het; ",
                  "plt_bar_per()-ready.")
  if (!is.null(x$calibration))
    UtilsR::pr_note("Calibration: 1 = well calibrated; ",
                    "differential.forest.prediction > 0 = heterogeneity.")
  UtilsR::pr_note("plt_hte_dep(x) draws the CATE against each covariate.")
  UtilsR::pr_note("Components: {names(x)}; see {.code UtilsR::pr_tree()}.")
  invisible(x)
}
