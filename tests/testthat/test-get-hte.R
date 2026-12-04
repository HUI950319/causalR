# grf is a Suggests backend; every test that fits a forest skips without it.
# Fits are cached per scenario so each forest is grown once per test run.

hte_args  <- list(num.trees = 300, seed = 1)
hte_cache <- new.env()

hte_bin_data <- function(n = 800L, seed = 20260923) {
  set.seed(seed)
  d <- data.frame(age   = stats::rnorm(n, 60, 10),
                  x2    = stats::rnorm(n),
                  sex   = factor(sample(c("F", "M"), n, replace = TRUE)),
                  stage = factor(sample(c("I", "II", "III"), n, replace = TRUE)))
  d$z  <- stats::rbinom(n, 1, stats::plogis(0.02 * (d$age - 60) - 0.3 * d$x2))
  d$p0 <- stats::plogis(-1 + 0.5 * d$x2)
  d$p1 <- stats::plogis(-1 + 0.5 * d$x2 + 0.3 + 0.8 * (d$sex == "M"))
  d$y  <- stats::rbinom(n, 1, ifelse(d$z == 1, d$p1, d$p0))
  d
}

hte_surv_data <- function(n = 800L, seed = 20260923) {
  set.seed(seed)
  d <- data.frame(age = stats::rnorm(n, 60, 10),
                  x2  = stats::rnorm(n),
                  sex = factor(sample(c("F", "M"), n, replace = TRUE)))
  d$z  <- stats::rbinom(n, 1, stats::plogis(0.3 * d$x2))
  ev   <- stats::rexp(n, 0.02 * exp(0.3 * d$x2 - 0.5 * d$z))
  cens <- pmin(stats::rexp(n, 0.01), 120)
  d$time <- pmin(ev, cens)
  d$DSS  <- as.integer(ev <= cens)
  d
}

hte_bin <- function() {
  skip_if_not_installed("grf")
  # every estimand on every measure
  if (is.null(hte_cache$bin))
    hte_cache$bin <- suppressMessages(get_hte(keep_trees = TRUE, 
      hte_bin_data(), cat_var = "z", adj_var = c("age", "x2", "sex", "stage"),
      surv = "y", estimand = c("ATE", "ATT", "ATC", "ATO"),
      measure = c("diff", "ratio", "OR"), factor_encoding = "onehot",
      grf_args = hte_args))
  hte_cache$bin
}

hte_surv <- function() {
  skip_if_not_installed("grf")
  if (is.null(hte_cache$surv))
    hte_cache$surv <- get_hte(keep_trees = TRUE, hte_surv_data(), cat_var = "z",
                              adj_var = c("age", "x2", "sex"), surv = TRUE,
                              time = 60, measure = c("diff", "ratio", "OR"),
                              grf_args = hte_args)
  hte_cache$surv
}

# Arm-specific AIPW means rebuilt from the public fields of a grf forest.
arm_means <- function(fit, idx = TRUE) {
  tau <- as.numeric(predict(fit)$predictions)
  e   <- fit$W.hat
  wc  <- fit$W.orig - e
  r   <- if (inherits(fit, "causal_survival_forest"))
    fit[["_psi"]]$numerator / wc - wc * tau else fit$Y.orig - fit$Y.hat - wc * tau
  g1 <- fit$Y.hat + (1 - e) * tau + fit$W.orig / e * r
  g0 <- fit$Y.hat - e * tau + (1 - fit$W.orig) / (1 - e) * r
  c(mean(g1[idx]), mean(g0[idx]))
}

row_of <- function(tbl, estimand, measure)
  tbl[tbl$estimand == estimand & tbl$measure == measure, , drop = FALSE]


test_that("get_hte returns the documented structure", {
  res <- hte_bin()

  expect_s3_class(res, "hte_res")
  expect_named(res, c("stats", "subgroup", "importance", "calibration",
                      "data", "fit"))
  expect_s3_class(res$fit, "causal_forest")
  expect_null(res$subgroup)
  expect_named(res$stats, c("method", "estimand", "measure", "estimate",
                            "std.error", "conf.low", "conf.high", "p.value",
                            "n", "n_treat"))
  # ratio and OR exist only for the ATE: 4 diff rows + 2 relative rows
  expect_identical(nrow(res$stats), 6L)
  expect_true(all(c(".cate", ".dr_score") %in% names(res$data)))
  expect_identical(attr(res, "analysis")$outcome_type, "binary")
})

test_that("keep_trees = FALSE (default) drops the trees and keeps every estimate", {
  skip_if_not_installed("grf")
  set.seed(20261110)
  n <- 400L
  d <- data.frame(age = stats::rnorm(n, 60, 10), x2 = stats::rnorm(n),
                  sex = factor(sample(c("F", "M"), n, replace = TRUE)))
  d$z  <- stats::rbinom(n, 1, stats::plogis(0.3 * d$x2))
  ev   <- stats::rexp(n, 0.02 * exp(0.3 * d$x2 - 0.5 * d$z))
  cens <- pmin(stats::rexp(n, 0.01), 120)
  d$time <- pmin(ev, cens)
  d$DSS  <- as.integer(ev <= cens)
  fit_one <- function(...) suppressWarnings(get_hte(
    d, cat_var = "z", adj_var = c("age", "x2", "sex"), sub_var = "sex",
    time = 60, ...))
  ga   <- list(num.trees = 100, seed = 1)
  slim <- fit_one(grf_args = ga)
  full <- fit_one(grf_args = ga, keep_trees = TRUE)

  expect_null(slim$fit[["_root_nodes"]])
  expect_false(is.null(full$fit[["_root_nodes"]]))
  expect_lt(as.numeric(object.size(slim$fit)), as.numeric(object.size(full$fit)) / 3)
  expect_s3_class(slim$fit, "causal_survival_forest")
  for (k in c("stats", "subgroup", "importance", "calibration", "data"))
    expect_equal(slim[[k]], full[[k]])
  expect_equal(slim$fit$predictions, full$fit$predictions)
  expect_equal(suppressWarnings(grf::average_treatment_effect(slim$fit)),
               suppressWarnings(grf::average_treatment_effect(full$fit)))
  expect_false(attr(slim, "analysis")$keep_trees)
  expect_true(attr(full, "analysis")$keep_trees)
  expect_match(paste(capture.output(print(slim)), collapse = "\n"), "keep_trees = TRUE")

  # plots read only the per-patient fields (grob names are counters, so the
  # built layer data are compared)
  built <- function(p) ggplot2::ggplot_build(p)$data
  expect_equal(built(plt_hte_sub(slim, sub_var = "sex")),
               built(plt_hte_sub(full, sub_var = "sex")))
  expect_equal(built(plt_hte_cate(slim)), built(plt_hte_cate(full)))

  # predictions at new covariate values stop with a pointer to keep_trees
  expect_error(get_hte_pdp(slim, x_var = "age"), "keep_trees = TRUE")
  expect_error(plt_hte_dep(slim, x_var = "age", display = "pdp"), "keep_trees = TRUE")
  expect_error(plt_hte_dep(slim, x_var = c("age", "x2"), type = "heat"), "keep_trees = TRUE")
  expect_error(plt_hte_cate(slim, show_ci = TRUE), "keep_trees = TRUE")
  expect_no_error(get_hte_pdp(full, x_var = "age"))

  # grf without its prediction cache: the slim forest still carries them
  nc <- fit_one(grf_args = c(ga, compute.oob.predictions = FALSE))
  expect_equal(as.numeric(nc$fit$predictions), nc$data$.cate)

  expect_error(fit_one(grf_args = ga, keep_trees = NA), "`keep_trees` must be TRUE or FALSE")
})

test_that("every factor enters the forest with one column per level", {
  res <- hte_bin()
  expect_identical(colnames(res$fit$X.orig),
                   c("age", "x2", "sexF", "sexM", "stageI", "stageII", "stageIII"))
  expect_identical(attr(res$fit$X.orig, "assign"), c(1L, 2L, 3L, 3L, 4L, 4L, 4L))
})

test_that("factor_encoding = 'integer' codes each factor as one column of level codes", {
  skip_if_not_installed("grf")
  expect_identical(names(formals(get_hte))[6:7], c("method", "factor_encoding"))
  expect_identical(eval(formals(get_hte)$factor_encoding), c("integer", "onehot"))
  d <- hte_bin_data()
  d$stage <- factor(d$stage, levels = c("III", "II", "I"))  # codes follow the levels
  d$grp   <- sample(c("b", "a"), nrow(d), replace = TRUE)    # character: alphabetical
  res <- get_hte(d, "z", adj_var = c("age", "sex", "stage", "grp"), surv = "y",
                 factor_encoding = "integer", grf_args = hte_args)
  X <- res$fit$X.orig
  expect_identical(colnames(X), c("age", "sex", "stage", "grp"))
  expect_equal(unname(X[, "stage"]),
               as.numeric(match(as.character(d$stage), c("III", "II", "I"))))
  expect_equal(unname(X[, "grp"]), as.numeric(match(d$grp, c("a", "b"))))
  expect_identical(res$importance$n_col, rep(1L, 4L))
  expect_identical(attr(res, "analysis")$factor_encoding, "integer")

  # subgroups and p_het still work on the original levels
  res <- suppressMessages(get_hte(d, "z", sub_var = "stage", adj_var = "age",
                                  surv = "y", factor_encoding = "integer",
                                  grf_args = hte_args))
  expect_identical(unique(res$subgroup$level), c("III", "II", "I"))
  imp <- res$importance
  expect_equal(imp$p_het[imp$variable == "stage"], res$subgroup$p_inter[1])

  expect_error(get_hte(d, "z", adj_var = "age", surv = "y",
                       factor_encoding = "target"), "should be one of")
})

test_that("$importance sums grf variable importance back to each covariate", {
  res <- hte_bin()
  imp <- res$importance
  vi  <- as.numeric(grf::variable_importance(res$fit))
  src <- c("age", "x2", "sex", "stage")[attr(res$fit$X.orig, "assign")]

  expect_named(imp, c("variable", "importance", "n_col", "df", "p_het"))
  # MLR::plt_bar_per() reads the first two columns: one categorical, one numeric
  expect_type(imp$variable, "character")
  expect_type(imp$importance, "double")
  expect_setequal(imp$variable, c("age", "x2", "sex", "stage"))
  expect_equal(imp$importance, as.numeric(tapply(vi, src, sum)[imp$variable]))
  expect_equal(imp$n_col, unname(c(age = 1L, x2 = 1L, sex = 2L, stage = 3L)[imp$variable]))
  expect_equal(sum(imp$importance), 1)
  expect_false(is.unsorted(rev(imp$importance)))
})

test_that("diff reproduces grf for every estimand and $data matches grf", {
  res <- hte_bin()
  map <- c(ATE = "all", ATT = "treated", ATC = "control", ATO = "overlap")

  for (e in names(map)) {
    ref <- grf::average_treatment_effect(res$fit, target.sample = map[[e]])
    row <- row_of(res$stats, e, "diff")
    expect_equal(row$estimate, unname(ref[["estimate"]]))
    expect_equal(row$std.error, unname(ref[["std.err"]]))
  }
  expect_equal(res$data$.cate, as.numeric(predict(res$fit)$predictions))
  expect_equal(res$data$.dr_score, as.numeric(grf::get_scores(res$fit)))
})

test_that("$calibration reproduces grf::test_calibration() on a causal forest", {
  res <- hte_bin()
  cal <- res$calibration
  ref <- grf::test_calibration(res$fit)
  expect_named(cal, c("term", "estimate", "std.error", "statistic", "p.value"))
  expect_identical(cal$term, rownames(ref))
  expect_equal(unname(as.matrix(cal[-1])), unname(unclass(ref)[, 1:4]))

  # grf's observation weights: sample weights, or equal weight per cluster
  d <- hte_bin_data(n = 400L)
  for (ga in list(list(clusters = rep(1:40, length.out = 400),
                       sample.weights = rep(c(0.5, 1, 1.5), length.out = 400)),
                  list(clusters = rep(1:40, length.out = 400),
                       equalize.cluster.weights = TRUE))) {
    res <- get_hte(d, "z", adj_var = c("age", "x2"), surv = "y",
                   grf_args = c(hte_args, ga))
    expect_equal(unname(as.matrix(res$calibration[-1])),
                 unname(unclass(grf::test_calibration(res$fit))[, 1:4]))
  }
})

test_that("ratio and OR come from arm-specific AIPW scores", {
  res <- hte_bin()
  m   <- arm_means(res$fit)

  rr <- row_of(res$stats, "ATE", "ratio")
  or <- row_of(res$stats, "ATE", "OR")
  expect_equal(rr$estimate, m[1] / m[2])
  expect_equal(or$estimate, (m[1] / (1 - m[1])) / (m[2] / (1 - m[2])))
  # log-scale interval: symmetric around log(estimate)
  expect_equal(log(rr$conf.high) - log(rr$estimate),
               log(rr$estimate) - log(rr$conf.low))
})

test_that("the risk-ratio interval covers the true marginal risk ratio", {
  skip_if_not_installed("grf")
  d   <- hte_bin_data(n = 3000L, seed = 1)
  res <- get_hte(d, cat_var = "z", adj_var = c("age", "x2", "sex"),
                 surv = "y", measure = "ratio",
                 grf_args = list(num.trees = 500, seed = 1))
  truth <- mean(d$p1) / mean(d$p0)
  expect_lt(res$stats$conf.low, truth)
  expect_gt(res$stats$conf.high, truth)
})

test_that("survival diff, ratio and OR intervals cover the true marginal effects", {
  skip_if_not_installed("grf")
  # 100 replicates of this design covered at 0.97-0.99 for every measure
  d   <- hte_surv_data(n = 2000L, seed = 1)
  res <- get_hte(d, cat_var = "z", adj_var = c("age", "x2"), surv = TRUE,
                 time = 60, measure = c("diff", "ratio", "OR"),
                 grf_args = list(num.trees = 500, seed = 1))
  # S_z(60) under hazard 0.02 exp(0.3 x2 - 0.5 z) with x2 ~ N(0, 1)
  S <- function(z) stats::integrate(function(x)
    exp(-0.02 * exp(0.3 * x - 0.5 * z) * 60) * stats::dnorm(x), -Inf, Inf)$value
  f1 <- 1 - S(1)
  f0 <- 1 - S(0)
  truth <- c(diff = S(1) - S(0), ratio = f1 / f0,
             OR = (f1 / (1 - f1)) / (f0 / (1 - f0)))
  st <- res$stats
  expect_identical(st$measure, c("diff", "ratio", "OR"))
  expect_true(all(st$conf.low < truth[st$measure]))
  expect_true(all(st$conf.high > truth[st$measure]))
})

test_that("subgroups use the grf subset estimate and a descriptive CATE mean", {
  skip_if_not_installed("grf")
  d <- hte_bin_data()
  expect_message(
    res <- get_hte(d, cat_var = "z", sub_var = c("sex", "stage"),
                   adj_var = c("age", "x2"), surv = "y",
                   measure = c("diff", "ratio"), grf_args = hte_args),
    "sex")
  sub <- res$subgroup

  expect_named(sub, c("sub_var", "level", "estimand", "measure", "n",
                      "n_treat", "estimate", "std.error", "conf.low",
                      "conf.high", "p.value", "cate_mean", "p_inter"))
  expect_identical(nrow(sub), 10L)   # (2 + 3 levels) x (diff, ratio)
  expect_true(all(c("sex", "stage") %in% attr(res, "analysis")$covariates))

  for (lv in c("F", "M")) {
    idx <- d$sex == lv
    ref <- grf::average_treatment_effect(res$fit, subset = idx)
    row <- sub[sub$sub_var == "sex" & sub$level == lv & sub$measure == "diff", ]
    expect_equal(row$estimate, unname(ref[["estimate"]]))
    expect_equal(row$cate_mean, mean(res$data$.cate[idx]))
    m <- arm_means(res$fit, idx)
    rr <- sub[sub$sub_var == "sex" & sub$level == lv & sub$measure == "ratio", ]
    expect_equal(rr$estimate, m[1] / m[2])
    expect_true(is.na(rr$cate_mean))
  }
  expect_true(all(sub$p_inter >= 0 & sub$p_inter <= 1))
  expect_identical(length(unique(sub$p_inter[sub$sub_var == "sex" &
                                               sub$measure == "diff"])), 1L)
})

test_that("survival: S(t) difference matches grf and ratio / OR use the event risk", {
  res <- hte_surv()
  expect_s3_class(res$fit, "causal_survival_forest")
  expect_identical(res$fit$target, "survival.probability")
  expect_identical(res$fit$horizon, 60)

  ref <- grf::average_treatment_effect(res$fit)
  expect_equal(row_of(res$stats, "ATE", "diff")$estimate,
               unname(ref[["estimate"]]))
  expect_equal(res$data$.dr_score, as.numeric(grf::get_scores(res$fit)))

  s <- arm_means(res$fit)
  f <- 1 - s                          # event risk 1 - S(t)
  expect_equal(row_of(res$stats, "ATE", "ratio")$estimate, f[1] / f[2])
  expect_equal(row_of(res$stats, "ATE", "OR")$estimate,
               (f[1] / (1 - f[1])) / (f[2] / (1 - f[2])))
})

test_that("survival: patients past `time` reach grf as events just after it", {
  res <- hte_surv()
  d <- hte_surv_data()
  past <- d$time > 60
  y <- d$time
  y[past] <- min(y[past])
  e <- d$DSS
  e[past] <- 1L
  direct <- grf::causal_survival_forest(
    res$fit$X.orig, y, res$fit$W.orig, e, horizon = 60,
    target = "survival.probability", num.trees = 300, seed = 1)
  expect_equal(res$data$.cate, as.numeric(direct$predictions))
  # $data keeps the observed follow-up
  expect_identical(res$data$time, d$time)
  # grf cuts the follow-up at `time` itself for RMST
  rm <- get_hte(d, cat_var = "z", adj_var = c("age", "x2", "sex"), surv = TRUE,
                time = 60, grf_args = c(hte_args, target = "RMST"))
  direct <- grf::causal_survival_forest(
    rm$fit$X.orig, d$time, rm$fit$W.orig, d$DSS, horizon = 60,
    target = "RMST", num.trees = 300, seed = 1)
  expect_equal(rm$data$.cate, as.numeric(direct$predictions))
})

test_that("survival: a failure.times grid keeps patients past `time` beyond it", {
  d <- hte_surv_data()
  after <- min(d$time[d$time > 60])
  fit <- function(grid) get_hte(d, cat_var = "z", adj_var = c("age", "x2", "sex"),
                                surv = TRUE, time = 60,
                                grf_args = c(hte_args, list(failure.times = grid)))
  # grf puts every time past the last grid point on it, so a grid ending at
  # `time` gets the point the patients followed longer are moved to
  expect_equal(fit(0:60)$data$.cate, fit(c(0:60, after))$data$.cate)
  # the rule: a point is added only when none lies in (time, first past]
  yd <- function(grid, target = "survival.probability")
    .hte_surv_yd(c(1, 50, 61.5, 70), c(1, 0, 0, 1), 60, target, grid)$grid
  expect_equal(yd(0:60), c(0:60, 61.5))
  expect_equal(yd(c(0, 30, 60, 90)), c(0, 30, 60, 61.5, 90))
  expect_identical(yd(0:120), 0:120)
  expect_null(yd(NULL))
  # grf cuts RMST follow-up at `time` itself
  expect_identical(yd(0:60, "RMST"), 0:60)
})

test_that("survival RMST is reached through grf_args$target; OR is skipped", {
  skip_if_not_installed("grf")
  expect_message(
    res <- get_hte(hte_surv_data(), cat_var = "z", adj_var = c("age", "x2"),
                   surv = TRUE, time = 60, measure = c("diff", "ratio", "OR"),
                   grf_args = c(hte_args, target = "RMST")),
    "OR")
  expect_identical(res$fit$target, "RMST")
  expect_identical(res$stats$measure, c("diff", "ratio"))
  s <- arm_means(res$fit)
  expect_equal(row_of(res$stats, "ATE", "ratio")$estimate, s[1] / s[2])
})

test_that("survival: $calibration detects an effect that differs by sex", {
  skip_if_not_installed("grf")
  # 200 replicates (n = 1000, S(60) difference) with a constant effect
  # rejected at 0.050; grf's own test, on the uncensored 0/1 outcome, at 0.030
  set.seed(1)
  n <- 800L
  d <- data.frame(age = stats::rnorm(n, 60, 10), x2 = stats::rnorm(n),
                  sex = factor(sample(c("F", "M"), n, replace = TRUE)))
  d$z  <- stats::rbinom(n, 1, stats::plogis(0.3 * d$x2))
  ev   <- stats::rexp(n, 0.02 * exp(0.3 * d$x2 -
                                      d$z * (0.1 + 1.2 * (d$sex == "M"))))
  cens <- pmin(stats::rexp(n, 0.01), 120)
  d$time <- pmin(ev, cens)
  d$DSS  <- as.integer(ev <= cens)
  res <- get_hte(d, cat_var = "z", adj_var = c("age", "x2", "sex"),
                 surv = TRUE, time = 60, grf_args = hte_args)
  cal <- res$calibration
  expect_identical(cal$term, c("mean.forest.prediction",
                               "differential.forest.prediction"))
  expect_lt(cal$p.value[2], 0.01)
  expect_true(all(abs(cal$estimate - 1) < stats::qnorm(0.975) * cal$std.error))

  expect_error(.test_calibration(structure(list(), class = "regression_forest")),
               "causal_forest or causal_survival_forest")
})

test_that("survival: a time point past either arm's follow-up stops", {
  skip_if_not_installed("grf")
  d <- hte_surv_data()                          # censoring ends at 120
  expect_error(get_hte(d, "z", adj_var = c("age", "x2"), surv = TRUE,
                       grf_args = hte_args),    # default time = 120
               "followed beyond `time` = 120")

  late <- d$z == 1 & d$time > 50                # treated follow-up ends at 50
  d$time[late] <- 50
  d$DSS[late]  <- 0L
  expect_error(get_hte(d, "z", adj_var = c("age", "x2"), surv = TRUE,
                       time = 60, grf_args = hte_args),
               "No patient with `z` = 1 is followed beyond `time` = 60")
})

test_that("survival: few patients past `time` warn; a subgroup with none is NA", {
  skip_if_not_installed("grf")
  d   <- hte_surv_data()
  cut <- which(d$z == 1 & d$time > 60)[-(1:3)]  # three treated stay past 60
  d$time[cut] <- 59
  d$DSS[cut]  <- 0L
  expect_warning(get_hte(d, "z", adj_var = c("age", "x2"), surv = TRUE,
                         time = 60, grf_args = hte_args),
                 "Few patients are followed beyond `time` = 60: 3 with `z` = 1")

  d   <- hte_surv_data()
  cut <- d$z == 1 & d$sex == "M" & d$time > 50
  d$time[cut] <- 50
  d$DSS[cut]  <- 0L
  expect_warning(
    res <- get_hte(d, "z", sub_var = "sex", adj_var = c("age", "x2"),
                   surv = TRUE, time = 60, grf_args = hte_args),
    "sex = M: no patient in one arm")
  sub <- res$subgroup
  expect_true(is.na(sub$estimate[sub$level == "M"]))
  expect_false(is.na(sub$estimate[sub$level == "F"]))
})

test_that("a propensity of exactly 0 or 1 stops with a positivity message", {
  skip_if_not_installed("grf")
  set.seed(3)
  n <- 1000L
  d <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  d$z <- ifelse(d$x2 > 1, 1L, stats::rbinom(n, 1, 0.5))  # x2 > 1 always treated
  d$y <- stats::rnorm(n) + 0.3 * d$z
  expect_error(get_hte(d, "z", adj_var = c("x1", "x2"), surv = "y",
                       measure = c("diff", "ratio"), grf_args = hte_args),
               "propensity of `z` is exactly 0 or 1")
  # a bounded, known propensity passes
  expect_s3_class(get_hte(d, "z", adj_var = c("x1", "x2"), surv = "y",
                          grf_args = c(hte_args, W.hat = 0.5)), "hte_res")
})

test_that("missing covariates go to grf; only cat_var and the outcome drop rows", {
  skip_if_not_installed("grf")
  d <- hte_bin_data()
  set.seed(7)
  d$grade <- factor(sample(c("G1", "G2", "G3"), nrow(d), replace = TRUE))
  d$grade[sample(nrow(d), 200)] <- NA
  d$age[sample(nrow(d), 80)]    <- NA
  d$y[1:5]  <- NA
  d$z[6:10] <- NA

  res <- suppressMessages(get_hte(d, "z", sub_var = "grade",
                                  adj_var = c("age", "x2", "sex"), surv = "y",
                                  factor_encoding = "onehot",
                                  grf_args = hte_args))
  expect_identical(res$stats$n, nrow(d) - 10L)
  expect_identical(nrow(res$data), nrow(d) - 10L)
  expect_true(anyNA(res$fit$X.orig[, "age"]))
  # a missing level leaves every indicator column of that factor missing
  na_grade <- is.na(res$data$grade)
  expect_true(all(is.na(res$fit$X.orig[na_grade,
                                       c("gradeG1", "gradeG2", "gradeG3")])))

  # subgroups and p_het use the patients whose value is observed
  sub <- res$subgroup
  expect_identical(sub$level, c("G1", "G2", "G3"))
  expect_identical(sum(sub$n), sum(!na_grade))
  imp <- res$importance
  expect_equal(imp$p_het[imp$variable == "grade"], sub$p_inter[1])
  expect_false(is.na(imp$p_het[imp$variable == "age"]))
})

test_that("per-row grf_args given for every row of `data` follow the rows kept", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 400L)
  d$y[1:5] <- NA
  res <- get_hte(d, "z", adj_var = c("age", "x2"), surv = "y",
                 grf_args = c(hte_args,
                              list(W.hat    = rep(0.5, nrow(d)),
                                   clusters = rep(1:40, length.out = nrow(d)))))
  expect_identical(nrow(res$data), nrow(d) - 5L)
  expect_equal(res$fit$W.hat, rep(0.5, nrow(d) - 5L))
  expect_length(res$fit$clusters, nrow(d) - 5L)

  # fields already matching the rows analysed pass unchanged
  res <- get_hte(d, "z", adj_var = c("age", "x2"), surv = "y",
                 grf_args = c(hte_args, list(W.hat = rep(0.4, nrow(d) - 5L))))
  expect_equal(res$fit$W.hat, rep(0.4, nrow(d) - 5L))
})

test_that("grf's overlap warnings collapse into one per call", {
  skip_if_not_installed("grf")
  d <- hte_bin_data()
  e <- pmin(pmax(stats::plogis(3 * d$x2), 0.02), 0.98)  # bounded, poor overlap
  set.seed(5)
  d$z <- stats::rbinom(nrow(d), 1, e)
  w <- character()
  res <- withCallingHandlers(
    suppressMessages(get_hte(d, "z", sub_var = c("sex", "stage"),
                             adj_var = c("age", "x2"), surv = "y",
                             estimand = c("ATE", "ATT", "ATC"),
                             grf_args = c(hte_args, list(W.hat = e)))),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  expect_length(w, 1L)
  expect_match(w, "Estimated propensities of `z` range from 0.020 to 0.980")
  expect_equal(attr(res, "analysis")$ps_range, c(0.02, 0.98))
  expect_true(any(grepl("^  propensity +range 0.020 to 0.980$",
                        cli::ansi_strip(capture.output(print(res))))))
})

test_that("grf_args naming a field get_hte() sets points to the argument", {
  skip_if_not_installed("grf")
  expect_error(get_hte(hte_surv_data(n = 200L), "z", adj_var = "x2",
                       surv = TRUE, time = 60, grf_args = list(horizon = 60)),
               "`grf_args` cannot set `horizon`: get_hte() sets `horizon` from `time`.",
               fixed = TRUE)
  expect_error(get_hte(hte_bin_data(n = 200L), "z", adj_var = "x2", surv = "y",
                       grf_args = list(X = matrix(0), W = 1)),
               "cannot set `X`, `W`: get_hte() sets `X` from `adj_var` / `sub_var` and `W` from `cat_var`.",
               fixed = TRUE)
})

test_that("above 10,000 rows grf grows 200 trees unless grf_args sets num.trees", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 10001L)
  expect_message(res <- get_hte(d, "z", adj_var = c("age", "x2"), surv = "y",
                                grf_args = list(seed = 1)),
                 "Growing 200 trees for 10001 rows")
  expect_equal(res$fit[["_num_trees"]], 200)
  expect_equal(attr(res, "analysis")$grf_args$num.trees, 200)
  # a num.trees the caller sets wins; 10,000 rows keep grf's 2000
  expect_message(res <- get_hte(d, "z", adj_var = c("age", "x2"), surv = "y",
                                grf_args = list(num.trees = 100, seed = 1)), NA)
  expect_equal(res$fit[["_num_trees"]], 100)
  expect_message(res <- get_hte(d[-1L, ], "z", adj_var = c("age", "x2"),
                                surv = "y", grf_args = list(seed = 1)), NA)
  expect_equal(res$fit[["_num_trees"]], 2000)
})

test_that("a date covariate stops instead of becoming one column per date", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 200L)
  d$dx_date <- as.Date("2010-01-01") + seq_len(nrow(d))
  expect_error(get_hte(d, "z", adj_var = c("age", "dx_date"), surv = "y",
                       grf_args = hte_args),
               "`dx_date` must be numeric, factor, character or logical")
})

test_that("continuous outcomes give a ratio of means but no OR", {
  skip_if_not_installed("grf")
  d <- hte_bin_data()
  d$cost <- exp(1 + 0.3 * d$x2 + 0.2 * d$z + stats::rnorm(nrow(d), sd = 0.5))
  res <- get_hte(d, cat_var = "z", adj_var = c("age", "x2"), surv = "cost",
                 measure = c("diff", "ratio"), grf_args = hte_args)
  expect_identical(attr(res, "analysis")$outcome_type, "continuous")
  s <- arm_means(res$fit)
  expect_equal(row_of(res$stats, "ATE", "ratio")$estimate, s[1] / s[2])

  expect_error(get_hte(d, cat_var = "z", adj_var = "age", surv = "cost",
                       measure = "OR", grf_args = hte_args),
               "No requested")
})

test_that("ratio and OR are given for every estimand without a skip", {
  skip_if_not_installed("grf")
  expect_no_message(
    res <- get_hte(hte_bin_data(), cat_var = "z", adj_var = c("age", "x2"),
                   surv = "y", estimand = c("ATE", "ATT"),
                   measure = c("diff", "ratio"), grf_args = hte_args))
  expect_identical(paste(res$stats$estimand, res$stats$measure),
                   c("ATE diff", "ATT diff", "ATE ratio", "ATT ratio"))
})

test_that("ratio and OR for ATT, ATC and ATO average estimand-tilted arm scores", {
  res <- hte_bin()
  s   <- .hte_arm_scores(res$fit)
  e   <- res$fit$W.hat
  h   <- list(ATE = rep(1, length(e)), ATT = e, ATC = 1 - e, ATO = e * (1 - e))
  for (est in names(h)) {
    a  <- sum(h[[est]] * s$g1) / sum(h[[est]])
    b  <- sum(h[[est]] * s$g0) / sum(h[[est]])
    rr <- row_of(res$stats, est, "ratio")
    or <- row_of(res$stats, est, "OR")
    expect_equal(rr$estimate, a / b)
    expect_equal(or$estimate, (a / (1 - a)) / (b / (1 - b)))
    hn  <- h[[est]] / mean(h[[est]])
    inf <- hn * (s$g1 - a) / a - hn * (s$g0 - b) / b
    expect_equal(rr$std.error, stats::sd(inf) / sqrt(length(inf)))
  }
  # the ATE keeps its plain arm means
  m <- arm_means(res$fit)
  expect_equal(row_of(res$stats, "ATE", "ratio")$estimate, m[1] / m[2])

  # subgroups: one row per level, p_inter the Wald test on the log scale
  sg <- suppressMessages(get_hte(
    hte_bin_data(), cat_var = "z", sub_var = "sex", adj_var = c("age", "x2"),
    surv = "y", estimand = "ATO", measure = "OR", grf_args = hte_args))$subgroup
  expect_identical(paste(sg$estimand, sg$measure), c("ATO OR", "ATO OR"))
  expect_equal(sg$p_inter[1],
               stats::pchisq(diff(log(sg$estimate))^2 / sum(sg$std.error^2), 1,
                             lower.tail = FALSE))
})

test_that("the overlap-weighted risk ratio interval covers its true value", {
  skip_if_not_installed("grf")
  d   <- hte_bin_data(n = 3000L, seed = 1)
  e   <- stats::plogis(0.02 * (d$age - 60) - 0.3 * d$x2)
  h   <- e * (1 - e)
  res <- get_hte(d, cat_var = "z", adj_var = c("age", "x2", "sex"), surv = "y",
                 estimand = "ATO", measure = "ratio",
                 grf_args = list(num.trees = 500, seed = 1))
  truth <- sum(h * d$p1) / sum(h * d$p0)
  row   <- row_of(res$stats, "ATO", "ratio")
  expect_lt(row$conf.low, truth)
  expect_gt(row$conf.high, truth)
})

test_that("invalid requests stop before any forest is grown", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 200L)

  expect_error(get_hte(d, "z", adj_var = "age", surv = FALSE), "competing")
  expect_error(get_hte(d, "z", adj_var = "age", surv = TRUE), "`time` and `DSS`")
  expect_error(get_hte(d, "z", adj_var = "age", surv = "y", time = 60),
               "only applies")
  expect_error(get_hte(d, "z", sub_var = "age", surv = "y"),
               "more than 5 distinct")
  expect_error(get_hte(d, "stage", adj_var = "age", surv = "y"),
               "`cat_var` column `stage`")
  expect_error(get_hte(d, "z", adj_var = "age", surv = "y",
                       grf_args = list(num_trees = 10)),
               "unknown field")
  expect_error(get_hte(d, "z", adj_var = "age", surv = "y", measure = "ratio",
                       grf_args = list(clusters = rep(1:4, 50))),
               "clusters")
  expect_error(get_hte(d, "z", adj_var = "y", surv = "y"), "outcome")
  d$y12 <- d$y + 1
  expect_error(get_hte(d, "z", adj_var = "age", surv = "y12"), "0/1")
})

test_that("print shows the analysis header and the event-risk note", {
  res <- hte_surv()
  out <- cli::ansi_strip(capture.output(print(res)))
  expect_match(out[1], "^<hte_res> causal_survival_forest")
  expect_true(any(grepl("^# Components: stats, subgroup, importance", out)))
  expect_true(any(grepl("UtilsR::pr_tree()", out, fixed = TRUE)))
  expect_true(any(grepl("Overall effect", out, fixed = TRUE)))
  expect_true(any(grepl("Calibration (one-sided p)", out, fixed = TRUE)))
  expect_true(any(grepl("^  target +survival.probability at time = ", out)))
  expect_true(any(grepl("differential.forest.prediction", out, fixed = TRUE)))
  expect_true(any(grepl("1 - S(t)", out, fixed = TRUE)))
  expect_true(any(grepl(".dr_score", out, fixed = TRUE)))
})

test_that("test-only summaries preserve spline inference without constructing curves", {
  r <- hte_bin()
  args <- list(data = r$data, v = "age", w = r$fit$W.orig,
                z = stats::qnorm(0.975), spline_df = 2L)
  full <- do.call(.hte_dr_var, args)
  test <- do.call(.hte_dr_var, c(args, list(curve = FALSE)))
  expect_identical(test[c("type", "df", "p_het")],
                   full[c("type", "df", "p_het")])
  expect_null(test$curve)
  expect_equal(r$importance$p_het[r$importance$variable == "age"], full$p_het)
  expect_equal(nrow(full$curve), 100L)
})

test_that("single-level categorical covariates retain missingness without contrasts", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 400L)
  d$flat <- factor(c("removed", rep("one", 399)))
  d$y[1] <- NA
  d$flat[2:4] <- NA
  d$text <- "one"
  d$flag <- TRUE
  r <- get_hte(d, "z", sub_var = "flat", adj_var = c("age", "flat", "text", "flag"),
               surv = "y", grf_args = hte_args)
  expect_equal(r$stats$n, 399L)
  expect_equal(unname(r$fit$X.orig[, "flat"]), c(rep(NA_real_, 3), rep(1, 396)))
  expect_equal(unname(r$fit$X.orig[, "text"]), rep(1, 399))
  expect_equal(unname(r$fit$X.orig[, "flag"]), rep(1, 399))
  expect_equal(r$importance$n_col, rep(1L, 4))
  expect_identical(r$subgroup$level, "one")
  expect_equal(r$subgroup$n, 396L)
  expect_true(is.na(r$subgroup$p_inter))
  expect_true(all(is.na(r$importance$p_het[r$importance$variable != "age"])))
})

test_that("subgroup CATE means combine estimand and observation weights", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 480L)
  cl <- rep(1:40, times = rep(c(8, 16), 20))
  for (ga in list(list(sample.weights = seq(0.1, 2, length.out = nrow(d))),
                  list(clusters = cl, equalize.cluster.weights = TRUE))) {
    r <- get_hte(d, "z", sub_var = "sex", adj_var = c("age", "sex"), surv = "y",
                 estimand = c("ATE", "ATT", "ATC", "ATO"),
                 grf_args = c(hte_args, ga))
    wt <- if (!is.null(ga$sample.weights)) ga$sample.weights else
      1 / as.numeric(table(cl)[as.character(cl)])
    h <- list(ATE = rep(1, nrow(d)), ATT = d$z, ATC = 1 - d$z,
              ATO = r$fit$W.hat * (1 - r$fit$W.hat))
    want <- vapply(seq_len(nrow(r$subgroup)), function(j) {
      i <- d$sex == r$subgroup$level[j]
      stats::weighted.mean(r$data$.cate[i], (wt * h[[r$subgroup$estimand[j]]])[i])
    }, numeric(1L))
    expect_equal(r$subgroup$cate_mean, want)
    expect_equal(attr(plt_hte_sub(r), "subgroup")$cate_mean,
                 want[r$subgroup$estimand == "ATE"])
  }
})

test_that("overlap effects remain available at boundary propensities", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 400L)
  e <- rep(0.5, nrow(d))
  e[1:2] <- c(0, 1)
  d$z[1:2] <- c(0, 1)
  expect_warning(r <- get_hte(d, "z", sub_var = "sex", adj_var = c("age", "sex"),
                              surv = "y", estimand = "ATO",
                              grf_args = c(hte_args, list(W.hat = e))),
                 "AIPW.*unavailable")
  want <- grf::average_treatment_effect(r$fit, target.sample = "overlap")
  expect_equal(r$stats$estimate, unname(want[["estimate"]]))
  expect_equal(r$stats$std.error, unname(want[["std.err"]]))
  expect_true(all(is.na(r$data$.dr_score[1:2])))
  expect_true(all(is.finite(r$data$.dr_score[-(1:2)])))
  expect_true(all(is.na(r$importance$p_het)))
  for (lv in levels(d$sex)) {
    want <- grf::average_treatment_effect(r$fit, target.sample = "overlap",
                                          subset = which(d$sex == lv))
    expect_equal(r$subgroup$estimate[r$subgroup$level == lv],
                 unname(want[["estimate"]]))
  }
  expect_warning(p <- plt_hte_dep(r, x_var = "age", display = "dr"),
                 "AIPW.*unavailable")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  expect_warning(.hte_estimate(r$fit, .hte_arm_scores(r$fit), rep(TRUE, nrow(d)),
                               data.frame(estimand = "ATE", measure = "diff"),
                               FALSE, stats::qnorm(0.975), "Overall"),
                 "AIPW.*unavailable")
  expect_error(get_hte(d, "z", adj_var = "age", surv = "y", estimand = "ATE",
                       grf_args = c(hte_args, list(W.hat = e))), "propensity")
})

test_that("unavailable diagnostics preserve valid average effects", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 400L)
  d$tied <- c(rep(0, 394), 1:6)
  expect_warning(r <- get_hte(d, "z", adj_var = c("age", "tied"), surv = "y",
                              grf_args = hte_args), "tied.*unavailable")
  expect_equal(r$stats$estimate,
               unname(grf::average_treatment_effect(r$fit)[["estimate"]]))
  expect_true(is.na(r$importance$p_het[r$importance$variable == "tied"]))
  expect_warning(p <- plt_hte_dep(r, x_var = "tied", display = "dr"),
                 "tied.*unavailable")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")

  d$y <- 0
  for (v in c("age", "sex")) {
    warnings <- character()
    r <- withCallingHandlers(
      get_hte(d, "z", adj_var = v, surv = "y", grf_args = hte_args),
      warning = function(e) {
        warnings <<- c(warnings, conditionMessage(e))
        invokeRestart("muffleWarning")
      })
    expect_match(warnings, "unavailable", all = TRUE)
    expect_equal(r$stats$estimate, 0)
    expect_equal(r$stats$std.error, 0)
    expect_true(all(is.na(r$importance$p_het)))
    expect_identical(r$calibration$term,
                     c("mean.forest.prediction", "differential.forest.prediction"))
    expect_true(all(is.na(r$calibration$p.value)))
  }
})

test_that("clustered subgroup comparisons include cross-group covariance", {
  skip_if_not_installed("grf")
  set.seed(122)
  cl <- rep(1:40, each = 40)
  d <- data.frame(x = stats::rnorm(1600),
                  g = factor(rep(rep(c("A", "B"), each = 20), 40)),
                  z = stats::rbinom(1600, 1, 0.5))
  d$y <- d$z * (0.3 * (d$g == "B") + stats::rnorm(40, sd = 3)[cl]) +
    stats::rnorm(1600)
  r <- get_hte(d, "z", sub_var = "g", adj_var = c("x", "g"), surv = "y",
               estimand = c("ATE", "ATT", "ATC", "ATO"),
               grf_args = c(hte_args, list(W.hat = 0.5, clusters = cl)))
  a <- r$subgroup[r$subgroup$estimand == "ATE", ]
  u <- sapply(levels(d$g), function(lv) {
    i <- which(d$g == lv)
    v <- numeric(nrow(d))
    v[i] <- (r$data$.dr_score[i] - mean(r$data$.dr_score[i])) / length(i)
    as.numeric(rowsum(v, cl)) * sqrt(40 / 39)
  })
  S <- crossprod(u)
  expect_equal(diag(S), a$std.error^2, ignore_attr = TRUE)
  p <- stats::pchisq(diff(a$estimate)^2 / sum(S * matrix(c(1, -1, -1, 1), 2)),
                     1, lower.tail = FALSE)
  expect_equal(a$p_inter, rep(p, 2))
  expect_lt(p, 0.05)
  expect_equal(r$importance$p_het[r$importance$variable == "g"], p)

  # Independent cluster-level perturbations of each group's residual regression
  # give the cross-covariance for overlap effects.
  u <- sapply(levels(d$g), function(lv) {
    i <- which(d$g == lv)
    m <- stats::lm(I(d$y[i] - r$fit$Y.hat[i]) ~ I(d$z[i] - 0.5))
    scores <- sandwich::estfun(m) %*% sandwich::bread(m) / length(i)
    as.numeric(rowsum(scores[, 2], cl[i])) *
      sqrt(40 / 39 * (length(i) - 1) / (length(i) - 2))
  })
  S <- crossprod(u)
  a <- r$subgroup[r$subgroup$estimand == "ATO", ]
  expect_equal(diag(S), a$std.error^2, ignore_attr = TRUE)
  expect_equal(a$p_inter, rep(stats::pchisq(diff(a$estimate)^2 /
    sum(S * matrix(c(1, -1, -1, 1), 2)), 1, lower.tail = FALSE), 2))
  expect_equal(attr(plt_hte_sub(r, sub_var = "g"), "subgroup")$p_inter,
               r$subgroup$p_inter[r$subgroup$estimand == "ATE"])
})

test_that("heterogeneity inherits weights and clusters from the forest", {
  skip_if_not_installed("grf")
  d <- hte_bin_data(n = 480L)
  d$age[1:8] <- NA
  cl <- rep(seq_len(40), times = rep(c(8, 16), 20))
  for (ga in list(list(sample.weights = seq(0.1, 2, length.out = 480),
                       clusters = cl),
                  list(clusters = cl, equalize.cluster.weights = TRUE))) {
    res <- get_hte(d, "z", adj_var = c("age", "x2", "sex"), surv = "y",
                   grf_args = c(hte_args, ga))
    wt <- if (!is.null(ga$sample.weights)) ga$sample.weights else
      1 / as.numeric(table(cl)[as.character(cl)])
    i <- which(!is.na(d$age))
    m <- stats::lm(.dr_score ~ splines::ns(age, 2), data = res$data[i, ],
                   weights = wt[i])
    V <- sandwich::vcovCL(m, cluster = cl[i], type = "HC3")
    b <- stats::coef(m)[-1L]
    expect_equal(res$importance$p_het[res$importance$variable == "age"],
                 stats::pchisq(drop(b %*% solve(V[-1L, -1L], b)), 2,
                               lower.tail = FALSE))

    mu <- tapply(seq_len(nrow(d)), d$sex,
                 function(i) stats::weighted.mean(res$data$.dr_score[i], wt[i]))
    influence <- sapply(levels(d$sex), function(lv) {
      i <- which(d$sex == lv)
      u <- numeric(nrow(d))
      u[i] <- wt[i] * (res$data$.dr_score[i] - mu[lv]) / sum(wt[i])
      k <- length(unique(cl[i][wt[i] > 0]))
      as.numeric(rowsum(u, cl)) * sqrt(k / (k - 1))
    })
    S <- crossprod(influence)
    expect_equal(res$importance$p_het[res$importance$variable == "sex"],
                 unname(stats::pchisq(diff(mu)^2 / (S[1, 1] + S[2, 2] - 2 * S[1, 2]),
                                      1, lower.tail = FALSE)))
    if (requireNamespace("patchwork", quietly = TRUE)) {
      p <- plt_hte_dep(res, x_var = "sex", display = "dr")
      layer <- Filter(function(l) inherits(l$geom, "GeomPointrange"), p$layers)[[1]]
      expect_equal(layer$data$estimate, as.numeric(mu))
      expect_equal((layer$data$conf.high - layer$data$conf.low) /
                     (2 * stats::qnorm(0.975)), unname(sqrt(diag(S))))
    }
  }
})

hte_repair_data <- function(n = 240L) {
  withr::local_seed(1027)
  d <- data.frame(z = rep(0:1, length.out = n), x = stats::rnorm(n),
                  g = factor(rep(c("A", "B", "C"), length.out = n)))
  d$y <- d$x + d$z * (0.5 + (d$g == "B")) + stats::rnorm(n)
  d
}

hte_repair_args <- list(num.trees = 100L, num.threads = 1L, seed = 41L,
                        W.hat = 0.5, Y.hat = 0)

test_that("HTE follow-up: uncached OOB predictions are reused within one analysis", {
  skip_if_not_installed("grf")
  d <- hte_repair_data(480L)
  counter <- new.env(parent = emptyenv())
  counter$n <- 0L
  spy <- grf:::causal_predict_oob
  env <- new.env(parent = environment(spy))
  env$counter <- counter
  environment(spy) <- env
  body(spy) <- substitute({counter$n <- counter$n + 1L; BODY},
                           list(BODY = body(spy)))
  testthat::local_mocked_bindings(causal_predict_oob = spy, .package = "grf")
  ga <- hte_repair_args
  ga$compute.oob.predictions <- TRUE
  ref <- get_hte(keep_trees = TRUE, d, "z", sub_var = "g", adj_var = c("x", "g"), surv = "y",
                   estimand = c("ATE", "ATT", "ATC", "ATO"), grf_args = ga)
  expect_identical(counter$n, 0L)
  ga$compute.oob.predictions <- FALSE
  r <- get_hte(keep_trees = TRUE, d, "z", sub_var = "g", adj_var = c("x", "g"), surv = "y",
                 estimand = c("ATE", "ATT", "ATC", "ATO"), grf_args = ga)
  expect_identical(counter$n, 1L)
  for (slot in c("stats", "subgroup", "importance", "calibration", "data"))
    expect_identical(r[[slot]], ref[[slot]])
  expect_null(r$fit$predictions)
  expect_false(attr(r, "analysis")$grf_args$compute.oob.predictions)
})

test_that("HTE follow-up: mixed sparse levels use only eligible covariance groups", {
  skip_if_not_installed("grf")
  d <- hte_repair_data(480L)
  d$g <- factor(c(rep("A", 120L), rep("B", 120L),
                    rep(paste0("rare", seq_len(80L)), each = 3L)))
  seen <- integer(0)
  original <- causalR:::.hte_score_summary
  testthat::local_mocked_bindings(.hte_score_summary = function(s, groups, weights, clusters) {
    seen <<- c(seen, length(groups))
    original(s, groups, weights, clusters)
  }, .package = "causalR")
  r <- get_hte(d, "z", adj_var = c("x", "g"), surv = "y", grf_args = hte_repair_args)
  expect_identical(seen, 2L)
  dr <- causalR:::.hte_dr_var(r$data, "g", d$z, stats::qnorm(0.975), 2L)
  expect_identical(seen, c(2L, 2L))
  good <- dr$levels$level %in% c("A", "B")
  expect_true(all(is.na(dr$levels$estimate[!good])))
  expect_identical(dr$levels$n[!good], rep(3L, 80L))
  for (lv in c("A", "B")) {
    i <- which(d$g == lv)
    row <- dr$levels[dr$levels$level == lv, ]
    expect_equal(row$estimate, mean(r$data$.dr_score[i]))
    expect_equal(row$std.error, stats::sd(r$data$.dr_score[i]) / sqrt(length(i)))
  }
  expect_identical(dr$df, 1L)
  expect_equal(r$importance$p_het[r$importance$variable == "g"], dr$p_het)
})

test_that("HTE follow-up: fewer than two effective clusters stop before fitting", {
  skip_if_not_installed("grf")
  d <- hte_repair_data(480L)
  ga <- c(hte_repair_args, list(clusters = rep(1:24, each = 20L),
                                 sample.weights = c(rep(1, 20L), rep(0, 460L))))
  expect_error(suppressWarnings(get_hte(d, "z", adj_var = c("x", "g"),
                                         surv = "y", grf_args = ga)),
                 "at least two positive-weight clusters")
  testthat::local_mocked_bindings(
    .sens_model_matrix = function(...) stop("Forest design was reached."),
    .package = "causalR")
  for (wt in list(rep(0, 480L), c(rep(1, 20L), rep(0, 460L)))) {
    ga$sample.weights <- wt
    expect_error(get_hte(d, "z", adj_var = "x", surv = "y", grf_args = ga),
                   "at least two positive-weight clusters")
  }
  ga$sample.weights <- NULL
  ga$clusters <- rep(1L, 480L)
  expect_error(get_hte(d, "z", adj_var = "x", surv = "y", grf_args = ga),
                 "at least two positive-weight clusters")
  ga$clusters <- rep(1:24, each = 20L)
  ga$sample.weights <- c(rep(1, 40L), rep(0, 440L))
  expect_error(get_hte(d, "z", adj_var = "x", surv = "y", grf_args = ga),
                 "Forest design was reached")
  d$y[21:40] <- NA_real_
  expect_error(get_hte(d, "z", adj_var = "x", surv = "y", grf_args = ga),
                 "at least two positive-weight clusters")
})

test_that("HTE follow-up: zero weights do not extend survival support", {
  skip_if_not_installed("grf")
  withr::local_seed(1030)
  n <- 480L
  d <- data.frame(z = rep(0:1, n / 2L))
  d$x <- ifelse(d$z == 1, stats::runif(n, 0, 2), stats::runif(n, 1, 3))
  d$time <- stats::runif(n, 5, 20)
  d$DSS <- stats::rbinom(n, 1, 0.6)
  zero <- (n - 1L):n
  d$x[zero] <- 1.5
  d$time[zero] <- 20
  wt <- rep(1, n)
  wt[zero] <- 0
  ga <- hte_repair_args
  ga$Y.hat <- NULL
  ga$sample.weights <- wt
  ga$failure.times <- 0:21
  r <- get_hte(d, "z", adj_var = "x", time = 10, grf_args = ga)
  changed <- r$data
  changed$x[zero] <- c(-10, 10)
  for (target in c("survival.probability", "RMST")) {
    beyond <- if (target == "RMST") d$time >= 10 else d$time > 10
    ref <- causalR:::.hte_dr_var(r$data[wt > 0, ], "x", d$z[wt > 0],
                                  stats::qnorm(0.975), 2L, beyond[wt > 0])
    a <- causalR:::.hte_dr_var(r$data, "x", d$z, stats::qnorm(0.975), 2L,
                                beyond, wt)
    b <- causalR:::.hte_dr_var(changed, "x", d$z, stats::qnorm(0.975), 2L,
                                beyond, wt)
    expect_equal(a, ref)
    expect_equal(b, ref)
  }
  # Only zero-weight treated patients reach the horizon: stop before fitting.
  d$time[d$z == 1 & wt > 0] <- 5
  for (target in c("survival.probability", "RMST")) {
    ga$target <- target
    expect_error(get_hte(d, "z", adj_var = "x", time = 10, grf_args = ga),
                   "No positive-weight patient.*not identified")
  }
  ga$sample.weights <- rep(1, n - 1L)
  expect_error(get_hte(d, "z", adj_var = "x", time = 10, grf_args = ga),
                 "sample.weights.*incorrect length")
  ga$sample.weights <- rep(-1, n)
  expect_error(get_hte(d, "z", adj_var = "x", time = 10, grf_args = ga),
                 "sample.weights.*nonnegative")
})

test_that("HTE follow-up: zero-weight boundary propensities retain inference", {
  skip_if_not_installed("grf")
  d <- hte_repair_data(480L)
  wt <- c(0, 0, rep(1, 478L))
  for (clustered in c(FALSE, TRUE)) for (e in c("ATE", "ATT", "ATC", "ATO")) {
    ga <- hte_repair_args
    ga$W.hat <- c(0, 1, rep(0.5, 478L))
    ga$sample.weights <- wt
    if (clustered) ga$clusters <- rep(1:24, each = 20L)
    expect_no_warning(r <- get_hte(d, "z", sub_var = "g", adj_var = c("x", "g"),
                                    surv = "y", estimand = e, grf_args = ga))
    ref <- grf::average_treatment_effect(r$fit, target.sample =
               c(ATE = "all", ATT = "treated", ATC = "control", ATO = "overlap")[[e]],
               subset = which(wt > 0))
    expect_equal(r$stats$estimate, unname(ref[["estimate"]]))
    expect_equal(r$stats$std.error, unname(ref[["std.err"]]))
    expect_true(all(is.finite(r$importance$p_het)))
    expect_true(all(is.finite(r$subgroup$p_inter)))
    dr <- causalR:::.hte_dr_var(r$data, "g", d$z, stats::qnorm(0.975), 2L,
                                 weights = wt, clusters = r$fit$clusters)
    expect_equal(r$importance$p_het[r$importance$variable == "g"], dr$p_het)
    expect_true(all(is.na(r$data$.dr_score[wt == 0])))
    expect_identical(r$stats$n, 480L)
  }
})

test_that("HTE follow-up: explicit NA levels enter all categorical tests", {
  skip_if_not_installed("grf")
  d <- hte_repair_data(480L)
  d$g <- factor(rep(c("A", "B", NA_character_), 160L), exclude = NULL)
  d$y <- d$x + d$z * (0.5 + 2 * (as.integer(d$g) == 3L)) +
    withr::with_seed(1028, stats::rnorm(nrow(d)))
  # An actual missing code is distinct from an observed NA factor level.
  is.na(d$g)[1L] <- TRUE
  groups <- lapply(seq_len(nlevels(d$g)), function(j) which(as.integer(d$g) == j))
  for (clustered in c(FALSE, TRUE)) {
    ga <- c(hte_repair_args,
            if (clustered) list(clusters = rep(1:24, each = 20L)))
    r <- get_hte(d, "z", sub_var = "g", adj_var = c("x", "g"), surv = "y",
                   estimand = c("ATE", "ATT", "ATC", "ATO"), grf_args = ga)
    dr <- causalR:::.hte_dr_var(r$data, "g", d$z, stats::qnorm(0.975), 2L,
                                 clusters = r$fit$clusters)
    expect_identical(dr$levels$level, levels(d$g))
    expect_identical(dr$levels$n, c(159L, 160L, 160L))
    expect_identical(r$subgroup$n, rep(c(159L, 160L, 160L), each = 4L))
    expect_identical(dr$df, 2L)
    s <- r$data$.dr_score
    cl <- if (clustered) r$fit$clusters else seq_along(s)
    mu <- vapply(groups, function(i) mean(s[i]), numeric(1L))
    influence <- vapply(seq_along(groups), function(j) {
      i <- groups[[j]]
      u <- numeric(length(s))
      u[i] <- (s[i] - mu[j]) / length(i)
      k <- length(unique(cl[i]))
      as.numeric(rowsum(u, cl)) * sqrt(k / (k - 1))
    }, numeric(length(unique(cl))))
    C <- cbind(-1, diag(2L))
    b <- C %*% mu
    V <- C %*% crossprod(influence) %*% t(C)
    p <- stats::pchisq(drop(t(b) %*% solve(V, b)), 2L, lower.tail = FALSE)
    expect_equal(dr$p_het, p)
    expect_equal(r$importance$p_het[r$importance$variable == "g"], p)
    expect_equal(r$subgroup$p_inter[r$subgroup$estimand == "ATE"], rep(p, 3L))
    expect_true(all(is.finite(r$subgroup$p_inter)))
    expect_equal(dr$levels$estimate, mu)
  }
})

test_that("HTE follow-up: zero weights leave ATO inference on positive rows", {
  skip_if_not_installed("grf")
  d <- hte_repair_data(480L)
  wt <- c(rep(0, 240L), rep(1, 240L))
  for (clustered in c(FALSE, TRUE)) {
    ga <- c(hte_repair_args, list(sample.weights = wt),
            if (clustered) list(clusters = rep(1:24, each = 20L)))
    r <- get_hte(d, "z", sub_var = "g", adj_var = c("x", "g"), surv = "y",
                   estimand = c("ATE", "ATT", "ATC", "ATO"), grf_args = ga)
    for (e in r$stats$estimand) {
      ref <- grf::average_treatment_effect(r$fit, target.sample =
                 c(ATE = "all", ATT = "treated", ATC = "control", ATO = "overlap")[[e]],
                 subset = which(wt > 0))
      row <- r$stats[r$stats$estimand == e, ]
      expect_equal(row$estimate, unname(ref[["estimate"]]))
      expect_equal(row$std.error, unname(ref[["std.err"]]))
    }
    for (lv in levels(d$g)) {
      ref <- grf::average_treatment_effect(r$fit, target.sample = "overlap",
                                            subset = which(d$g == lv & wt > 0))
      row <- r$subgroup[r$subgroup$estimand == "ATO" & r$subgroup$level == lv, ]
      expect_equal(row$std.error, unname(ref[["std.err"]]))
      expect_equal(row$conf.low, row$estimate - stats::qnorm(0.975) * ref[["std.err"]])
    }
    expect_identical(r$stats$n, rep(480L, 4L))
    expect_identical(r$subgroup$n, rep(160L, 12L))
  }
})

test_that("HTE repair: sparse factor levels skip an unavailable covariance", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  d$g <- factor(rep(seq_len(80L), each = 3L))
  testthat::local_mocked_bindings(
    .hte_score_summary = function(...) stop("Unnecessary dense covariance."),
    .package = "causalR")
  r <- get_hte(d, "z", adj_var = c("x", "g"), surv = "y",
                 grf_args = hte_repair_args)
  expect_true(is.finite(r$stats$estimate))
  expect_true(is.na(r$importance$p_het[r$importance$variable == "g"]))
  expect_true(is.na(r$importance$df[r$importance$variable == "g"]))
})

test_that("HTE repair: invalid column shape and values stop before fitting", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  expect_error(get_hte(d, NULL, adj_var = "x", surv = "y"), "cat_var.*required")
  dup <- d
  names(dup)[3L] <- "x"
  expect_error(get_hte(dup, "z", adj_var = "x", surv = "y"), "unique column names")
  for (v in c("z", "x", "y")) {
    dd <- d
    dd[[v]] <- cbind(d[[v]], d[[v]])
    expect_error(get_hte(dd, "z", adj_var = c("x", "g"), surv = "y"),
                   "Column.*vector")
  }
  for (v in c("x", "y")) {
    dd <- d
    dd[[v]][1L] <- Inf
    expect_error(get_hte(dd, "z", adj_var = c("x", "g"), surv = "y"),
                   "Column.*infinite")
  }
  dd <- d
  dd$x <- d$x + 1i
  expect_error(get_hte(dd, "z", adj_var = "x", surv = "y"), "Column.*complex")
})

test_that("HTE repair: unsupported subgroups preserve the overall estimate", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  cl <- rep(1:24, each = 10)
  d$g <- factor(ifelse(cl == 1L, "A", "B"))
  ga <- c(hte_repair_args, list(clusters = cl))
  ref <- get_hte(d, "z", adj_var = c("x", "g"), surv = "y", grf_args = ga)
  expect_warning(r <- get_hte(d, "z", sub_var = "g", adj_var = c("x", "g"),
                               surv = "y", grf_args = ga), "g = A:.*cluster")
  expect_equal(r$stats, ref$stats)
  expect_true(all(is.na(r$subgroup$estimate[r$subgroup$level == "A"])))
  expect_true(all(is.finite(r$subgroup$estimate[r$subgroup$level == "B"])))
  expect_true(all(is.na(r$subgroup$p_inter)))
  want <- grf::average_treatment_effect(r$fit, subset = which(d$g == "B"))
  expect_equal(r$subgroup$estimate[r$subgroup$level == "B"],
                 unname(want[["estimate"]]))
})

test_that("HTE repair: zero-weight-only subgroups are unavailable", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  d$g <- factor(ifelse(seq_len(nrow(d)) <= 20L, "A", "B"))
  wt <- c(rep(0, 20L), rep(1, nrow(d) - 20L))
  ga <- c(hte_repair_args, list(sample.weights = wt))
  expect_warning(r <- get_hte(d, "z", sub_var = "g", adj_var = c("x", "g"),
                               surv = "y", grf_args = ga), "g = A:.*fewer than two")
  expect_true(is.finite(r$stats$estimate))
  expect_identical(r$subgroup$n, c(20L, 220L))
  expect_true(is.na(r$subgroup$estimate[r$subgroup$level == "A"]))
  expect_false(is.nan(r$subgroup$estimate[r$subgroup$level == "A"]))
})

test_that("HTE repair: integer64 values retain their numeric meaning", {
  skip_if_not_installed("grf")
  skip_if_not_installed("bit64")
  d <- hte_repair_data()
  d$x <- rep(c(-3:3, NA_real_), length.out = nrow(d))
  d$y <- round(d$y)
  typed <- d
  for (v in c("z", "x", "y")) typed[[v]] <- bit64::as.integer64(d[[v]])
  for (encoding in c("integer", "onehot")) {
    ref <- get_hte(d, "z", adj_var = c("x", "g"), surv = "y",
                    factor_encoding = encoding, grf_args = hte_repair_args)
    r <- get_hte(typed, "z", adj_var = c("x", "g"), surv = "y",
                  factor_encoding = encoding, grf_args = hte_repair_args)
    expect_equal(r$fit$X.orig, ref$fit$X.orig)
    expect_equal(r$data, ref$data)
    expect_equal(r$stats, ref$stats)
    expect_equal(r$importance, ref$importance)
  }
  typed$x[1L] <- bit64::as.integer64("9007199254740993")
  expect_error(get_hte(typed, "z", adj_var = "x", surv = "y",
                        grf_args = hte_repair_args), "integer64.*exact|exact.*integer64")
})

test_that("HTE repair: labelled SPSS missing values follow the NA policy", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  d$x[1:4] <- c(999, 97, 99, NA)
  d$y[5:6] <- 999
  typed <- d
  typed$x <- structure(d$x, class = c("haven_labelled_spss", "haven_labelled"),
                        na_values = 999, na_range = c(97, 99))
  typed$y <- structure(d$y, class = c("haven_labelled_spss", "haven_labelled"),
                        na_values = 999)
  typed$z <- structure(d$z, class = "haven_labelled")
  d$x[1:4] <- NA_real_
  d$y[5:6] <- NA_real_
  ref <- get_hte(d, "z", adj_var = c("x", "g"), surv = "y",
                  grf_args = hte_repair_args)
  r <- get_hte(typed, "z", adj_var = c("x", "g"), surv = "y",
                grf_args = hte_repair_args)
  expect_equal(r$fit$X.orig, ref$fit$X.orig)
  expect_equal(r$data, ref$data)
  expect_equal(r$stats, ref$stats)
  expect_equal(r$importance, ref$importance)
  expect_identical(r$stats$n, 238L)
  expect_true(all(is.na(r$data$x[1:4])))
})

test_that("HTE repair: reserved output names stop before fitting", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  for (nm in c(".cate", ".dr_score")) {
    dd <- d
    dd[[nm]] <- dd$x
    expect_error(get_hte(dd, "z", adj_var = c("x", "g"), surv = "y",
                          grf_args = hte_repair_args),
                   "reserved.*get_hte|already.*writes")
    names(dd)[names(dd) == nm] <- "x_copy"
    expect_no_error(get_hte(dd, "z", adj_var = c("x_copy", "g"), surv = "y",
                             grf_args = hte_repair_args))
  }
})

test_that("HTE repair: zero weights leave calibration on positive rows", {
  skip_if_not_installed("grf")
  d <- hte_repair_data()
  for (nzero in c(20L, 120L)) for (clustered in c(FALSE, TRUE)) {
    wt <- c(rep(0, nzero), rep(1, nrow(d) - nzero))
    cl <- if (clustered) rep(1:24, each = 10)
    ga <- c(hte_repair_args, list(sample.weights = wt),
            if (clustered) list(clusters = cl))
    expect_no_warning(r <- get_hte(d, "z", adj_var = c("x", "g"),
                                   surv = "y", grf_args = ga))
    f <- r$fit
    i <- wt > 0
    tau <- as.numeric(predict(f)$predictions)
    wc <- f$W.orig - f$W.hat
    mu <- stats::weighted.mean(tau, wt)
    dd <- data.frame(y = f$Y.orig - f$Y.hat,
                      mean.forest.prediction = wc * mu,
                      differential.forest.prediction = wc * (tau - mu), wt = wt)
    m <- stats::lm(y ~ 0 + mean.forest.prediction + differential.forest.prediction,
                    data = dd[i, ], weights = wt)
    V <- sandwich::vcovCL(m, cluster = if (clustered) f$clusters[i] else which(i),
                           type = "HC3")
    expect_equal(r$calibration$estimate, unname(stats::coef(m)))
    expect_equal(r$calibration$std.error, unname(sqrt(diag(V))))
    expect_equal(r$calibration$p.value,
                   unname(stats::pt(stats::coef(m) / sqrt(diag(V)),
                                     m$df.residual, lower.tail = FALSE)))
    expect_identical(r$stats$n, nrow(d))
  }
})
