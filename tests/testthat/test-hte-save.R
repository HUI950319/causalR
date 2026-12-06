# save_hte() stacks a top panel over plt_hte_sub(). grf, sandwich, forestplot,
# ggplotify and patchwork are Suggests; every test that needs a forest skips
# without them, and the importance panel without MLR.

save_cache <- new.env()

save_res <- function() {
  for (p in c("grf", "sandwich", "forestplot", "ggplotify", "patchwork"))
    skip_if_not_installed(p)
  if (is.null(save_cache$res)) {
    set.seed(20261115)
    n <- 400L
    d <- data.frame(age = round(stats::runif(n, 20, 85)),
                    sex = factor(sample(c("F", "M"), n, replace = TRUE)),
                    grp = factor(sample(c("a", "b"), n, replace = TRUE)),
                    x1  = stats::rnorm(n), x2 = stats::rnorm(n))
    d$PORT <- factor(sample(c("No", "Yes"), n, replace = TRUE),
                     levels = c("No", "Yes"))
    ev   <- stats::rexp(n, 0.02 * exp(-0.8 * (d$PORT == "Yes") * (d$sex == "M")))
    cens <- pmin(stats::rexp(n, 0.01), 120)
    d$time <- pmin(ev, cens)
    d$DSS  <- as.integer(ev <= cens)
    save_cache$res <- suppressMessages(get_hte(
      d, cat_var = "PORT", sub_var = "sex",
      adj_var = c("age", "grp", "x1", "x2"), surv = TRUE, time = 60,
      grf_args = list(num.trees = 200, seed = 1)))
  }
  save_cache$res
}

# The arguments save_hte() hands to one of its plot functions, and its plot.
# The mock keeps the formals of the function, which save_hte() checks its
# `*_args` by.
capture_call <- function(fun, pkg, ...) {
  got  <- NULL
  orig <- get(fun, envir = asNamespace(pkg))
  mock <- orig
  body(mock) <- quote({
    cl  <- match.call()
    got <<- lapply(as.list(cl)[-1L], eval, parent.frame())
    cl[[1L]] <- orig
    eval(cl, parent.frame())
  })
  environment(mock) <- environment()
  do.call(local_mocked_bindings,
          c(stats::setNames(list(mock), fun), list(.package = pkg, .env = environment())))
  p <- save_hte(...)
  list(args = got, plot = p)
}
capture_sub <- function(...) capture_call("plt_hte_sub", "causalR", ...)

# The top panel: the first plot of the patchworks fmt_tag() nests
top_of <- function(p) {
  while (inherits(p, "patchwork")) p <- p[[1L]]
  p
}
# The width in inches the stacked panels take, on the PDF metrics of
# RegR::save_plt()
page_need <- function(p) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  sum(grid::convertWidth(patchwork::patchworkGrob(p)$widths, "in", valueOnly = TRUE))
}

test_that("save_hte() has the usage of its contract", {
  expect_identical(names(formals(save_hte)),
                   c("x", "sub_var", "panel", "name_map", "sub_args",
                     "imp_args", "cate_args", "top_height", "color", "save"))
})

test_that("color colours the three plots from one palette, and a colour in *_args wins", {
  res <- save_res()
  pal <- UtilsR::pal_get("PiYG")
  expect_length(pal, 11L)
  args_of <- function(fun, pkg, panel, ...)
    suppressWarnings(capture_call(fun, pkg, res, sub_var = "sex", panel = panel, ...))$args

  # the forest plot: the subgroup rows, then the "All patients" row
  expect_identical(args_of("plt_hte_sub", "causalR", "cate", color = pal)$box_col,
                   pal[c(3, 9)])
  # a palette name of UtilsR::pal_get() is that palette
  expect_identical(args_of("plt_hte_sub", "causalR", "cate", color = "PiYG")$box_col,
                   pal[c(3, 9)])
  # without it the plot keeps its own colours, and its own colour wins
  expect_false("box_col" %in% names(args_of("plt_hte_sub", "causalR", "cate")))
  expect_identical(args_of("plt_hte_sub", "causalR", "cate", color = pal,
                           sub_args = list(box_col = "red"))$box_col, "red")

  # the CATE waterfall: from the most negative to the most positive
  expect_identical(args_of("plt_hte_cate", "causalR", "cate", color = pal)$color,
                   pal[c(9, 3)])
  expect_false("color" %in% names(args_of("plt_hte_cate", "causalR", "cate")))
  expect_identical(args_of("plt_hte_cate", "causalR", "cate", color = pal,
                           cate_args = list(color = c("blue", "red")))$color,
                   c("blue", "red"))

  expect_error(save_hte(res, sub_var = "sex", color = pal[1:8]), "at least 9")
  expect_error(save_hte(res, sub_var = "sex", color = "no such palette"),
               "`color`", fixed = TRUE)
  expect_error(save_hte(res, sub_var = "sex", color = 1:11), "`color`", fixed = TRUE)

  # the importance bars and their rings
  skip_if_not_installed("MLR")
  expect_identical(args_of("plt_bar_per", "MLR", "importance", color = pal)$bar_per_palette,
                   list(pal[5:3], pal[7:9]))
  expect_false("bar_per_palette" %in% names(args_of("plt_bar_per", "MLR", "importance")))
  own <- list(pal[1:3], pal[9:11])
  expect_identical(args_of("plt_bar_per", "MLR", "importance", color = pal,
                           imp_args = list(bar_per_palette = own))$bar_per_palette, own)
})

test_that("the rings leave sectors under 4% of the importance unlabelled", {
  skip_if_not_installed("MLR")
  res <- save_res()
  expect_identical(eval(formals(save_hte)$imp_args)$label_args, list(min_per = 0.04))
  ring <- function(...) suppressWarnings(capture_call(
    "plt_bar_per", "MLR", res, sub_var = "sex", panel = "importance", ...))$args$label_args
  expect_identical(ring(), list(min_per = 0.04))
  # a partial label_args keeps the threshold; 0 labels every sector
  expect_identical(ring(imp_args = list(label_args = list(size = 4))),
                   list(min_per = 0.04, size = 4))
  expect_identical(ring(imp_args = list(label_args = list(min_per = 0))),
                   list(min_per = 0))
})

test_that("the forest plot gets two-line headers named after the arms", {
  res <- save_res()
  out <- suppressWarnings(capture_sub(res, sub_var = "sex", panel = "cate",
                                      sub_args = list(conf_level = 0.60)))
  a   <- out$args
  expect_identical(a$conf_level, 0.60)
  expect_identical(a$header_list$count, "N\n(PORT / no PORT)")
  expect_identical(a$header_list$effect, "5-year DSS\ndifference, % (95% CI)")
  expect_identical(a$xlab, "Difference in 5-year DSS (%),\nPORT \u2212 no PORT")
  expect_identical(a[c("show_n", "fixed_size", "row_height", "ci_shape")],
                   list(show_n = TRUE, fixed_size = TRUE, row_height = 0.5,
                        ci_shape = c("normal", "summary")))
  expect_s3_class(out$plot, "patchwork")
})

test_that("a partial sub_args keeps the other defaults and its own headers win", {
  res <- save_res()
  out <- suppressWarnings(capture_sub(
    res, sub_var = "sex", panel = "cate",
    sub_args = list(box_col = "red", header_list = list(count = "N"),
                    axis_args = list(xlim = c(-0.3, 0.3)))))
  a <- out$args
  expect_identical(a$box_col, "red")
  expect_identical(a$row_height, 0.5)
  expect_identical(a$header_list$count, "N")
  expect_identical(a$header_list$effect, "5-year DSS\ndifference, % (95% CI)")
  expect_identical(a$axis_args, list(xlim = c(-0.3, 0.3)))
})

test_that("the one-line effect header is fixed while the intervals follow conf_level", {
  res <- save_res()
  out <- suppressWarnings(capture_sub(res, sub_var = "sex", panel = "none",
                                      sub_args = list(measure = "ratio", conf_level = 0.60)))
  expect_identical(out$args$header_list$effect, "Event risk ratio (95% CI)")
  expect_null(out$args$xlab)
  direct <- suppressWarnings(plt_hte_sub(res, sub_var = "sex", measure = "ratio",
                                         conf_level = 0.60))
  expect_identical(attr(out$plot, "subgroup"), attr(direct, "subgroup"))
  custom <- suppressWarnings(capture_sub(res, sub_var = "sex", panel = "none",
    sub_args = list(conf_level = 0.60, header_list = list(effect = "My estimate (60% CI)"))))
  expect_identical(custom$args$header_list$effect, "My estimate (60% CI)")
})

test_that("the page is the forest plot's width plus the margin of the top panel", {
  res <- save_res()
  sub <- suppressWarnings(capture_sub(res, sub_var = "sex", panel = "cate"))
  sz  <- attr(suppressWarnings(do.call(plt_hte_sub, sub$args)), "plot_size")
  # the CATE waterfall takes 0.43 of the page width, at least 3.6 in (FTC M1
  # papers 3 and 4 were set by hand to 4.5 and 4.6 in on 10.2 and 10.8 in pages)
  wc <- attr(sub$plot, "plot_size")[["width"]]
  expect_gte(wc, sz[[1]] + 1.2)
  expect_lt(wc, max(sz[[1]] + 1.2, page_need(sub$plot)) + 0.1)
  expect_gt(wc, 3.6 / 0.43)
  expect_equal(unname(attr(sub$plot, "plot_size")),
               unname(c(wc, round(0.43 * wc, 1) + sz[[2]] + 0.6)))
  expect_named(attr(sub$plot, "plot_size"), c("width", "height"))

  tall <- suppressWarnings(save_hte(res, sub_var = "sex", panel = "cate",
                                    top_height = 5))
  expect_equal(unname(attr(tall, "plot_size")[2]), 5 + sz[[2]] + 0.6)

  skip_if_not_installed("MLR")
  imp <- suppressWarnings(save_hte(res, sub_var = "sex", panel = "importance"))
  # the importance bars take 0.52 of the page width, at least 4.1 in, so a
  # wide page is not a flat one (FTC M1 paper 6: 5 in on a 9.6 in page)
  w <- attr(imp, "plot_size")[["width"]]
  expect_gte(w, sz[[1]] + 0.5)
  expect_lt(w, max(sz[[1]] + 0.5, page_need(imp)) + 0.1)
  expect_gt(w, 4.1 / 0.52)
  expect_equal(unname(attr(imp, "plot_size")),
               unname(c(w, round(0.52 * w, 1) + sz[[2]] + 0.6)))
  imp5 <- suppressWarnings(save_hte(res, sub_var = "sex", panel = "importance",
                                    top_height = 5))
  expect_equal(unname(attr(imp5, "plot_size")[2]), 5 + sz[[2]] + 0.6)
})

test_that("panel = 'none' gives the forest plot alone at its own size", {
  res <- save_res()
  out <- suppressWarnings(capture_sub(res, sub_var = "sex", panel = "none",
                                      color = "PiYG"))
  sz  <- attr(suppressWarnings(do.call(plt_hte_sub, out$args)), "plot_size")
  expect_false(inherits(out$plot, "patchwork"))
  expect_s3_class(out$plot, "ggplot")
  expect_equal(unname(attr(out$plot, "plot_size")), unname(sz))
  expect_named(attr(out$plot, "plot_size"), c("width", "height"))
  expect_identical(out$args$box_col, UtilsR::pal_get("PiYG")[c(3L, 9L)])
  expect_identical(out$args$xlab, "Difference in 5-year DSS (%),\nPORT \u2212 no PORT")
  # a survival forest has the ATE only
  expect_error(suppressWarnings(save_hte(res, sub_var = "sex", panel = "none",
                                         sub_args = list(estimand = "ATO"))),
               "ATE only")
})

test_that("panel = 'auto' draws the importance bars only for a top-three variable", {
  skip_if_not_installed("MLR")
  res  <- save_res()
  imp  <- res$importance
  top3 <- utils::head(imp$variable[order(-imp$importance)], 3L)
  for (v in c("sex", "grp")) {
    p   <- suppressWarnings(save_hte(res, sub_var = v))
    top <- if (v %in% top3) "importance" else "cate"
    one <- suppressWarnings(save_hte(res, sub_var = v, panel = top))
    expect_equal(attr(p, "plot_size"), attr(one, "plot_size"))
    expect_identical(identical(ggplot2::get_labs(top_of(p))$x, "Patients ranked by CATE"),
                     top == "cate")
  }
})

test_that("the axis range of the CATE waterfall stays with the page", {
  res <- save_res()
  p   <- suppressWarnings(save_hte(res, sub_var = "sex", panel = "cate",
                                   cate_args = list(range_q = c(0.05, 0.95))))
  rng <- attr(p, "cate_range")
  expect_equal(rng$probs, c(0.05, 0.95))
  expect_gt(rng$n_below + rng$n_above, 0)
  expect_null(attr(suppressWarnings(save_hte(res, sub_var = "sex", panel = "cate")),
                   "cate_range"))
})

test_that("the page holds the stacked panels, the axis of the top panel included", {
  res <- save_res()
  # Arm names on two lines and wide ticks push the forest plot right; a page
  # of the forest plot's width plus 1.2 in cut off the right border of the
  # waterfall and the last tick of the forest axis (paper-pac PTC distant
  # metastasis papers 11, 12 and 20, 2026-12-06)
  long <- res
  levels(long$data$PORT) <- c("Follicular variant", "Classical")
  attr(long, "analysis")$treated <- "Classical"
  for (r in list(res, long)) {
    p <- suppressWarnings(save_hte(r, sub_var = "sex", panel = "cate"))
    expect_lte(page_need(p), attr(p, "plot_size")[["width"]] + 1e-8)
  }
  expect_match(ggplot2::get_labs(top_of(p))$y, "\nClassical \u2212 Follicular variant$")
  skip_if_not_installed("MLR")
  p <- suppressWarnings(save_hte(res, sub_var = "sex", panel = "importance"))
  expect_lte(page_need(p), attr(p, "plot_size")[["width"]] + 1e-8)
})

test_that("the CATE waterfall reads in percentage points when the forest plot does", {
  res <- save_res()
  y_of <- function(...) {
    q <- top_of(suppressWarnings(save_hte(res, sub_var = "sex", panel = "cate", ...)))
    y <- ggplot2::ggplot_build(q)$layout$panel_params[[1L]]$y
    k <- !is.na(y$breaks)
    list(title = ggplot2::get_labs(q)$y, at = y$breaks[k],
         value = as.numeric(sub("\u2212", "-", y$get_labels()[k])))
  }
  # the forest plot draws the difference of S(60) in percentage points
  pc <- y_of()
  expect_identical(pc$title, "CATE: S(60) difference (%),\nPORT \u2212 no PORT")
  expect_equal(pc$value, 100 * pc$at)
  # ... and on its own scale when it does not: a ratio, `percent = FALSE`, or
  # a choice in `cate_args`
  for (args in list(list(sub_args = list(measure = "ratio")),
                    list(sub_args = list(axis_args = list(percent = FALSE))),
                    list(cate_args = list(percent = FALSE)))) {
    pr <- do.call(y_of, args)
    expect_identical(pr$title, "CATE: S(60) PORT \u2212 no PORT")
    expect_equal(pr$value, pr$at)
  }
  # the axis title of the forest plot names the arms with the minus sign; a
  # title given keeps its hyphen
  own <- suppressWarnings(capture_sub(res, sub_var = "sex", panel = "none",
                                      sub_args = list(xlab = "PORT - no PORT")))
  expect_identical(own$args$xlab, "PORT - no PORT")
})

test_that("bad arguments are rejected before any plot is drawn", {
  res <- save_res()
  expect_error(save_hte(res, sub_var = c("sex", "grp")), "single column name")
  expect_error(save_hte(res, sub_var = "sex", top_height = 0), "top_height")
  expect_error(save_hte(res, sub_var = "sex", sub_args = list(foo = 1)),
               "unknown field")
  expect_error(save_hte(res, sub_var = "sex", sub_args = list(name_map = list())),
               "unknown field")
  expect_error(save_hte(res, sub_var = "sex", panel = "cate",
                        cate_args = list(save = list())), "unknown field")
  expect_error(save_hte(list(), sub_var = "sex"), "hte_res")
})

test_that("save completes a bare label from RegR::set_paper()", {
  skip_if_not_installed("RegR")
  res <- save_res()
  old <- options(RegR.paper = NULL)
  on.exit(options(old), add = TRUE)
  suppressMessages(RegR::set_paper(treat = "postoperative radiotherapy",
                                   modifier = "sex"))
  seen <- NULL
  local_mocked_bindings(save_plt = function(plot, filename, ...) {
    seen <<- filename
    invisible(plot)
  }, .package = "RegR")
  draw <- function(x) suppressWarnings(suppressMessages(save_hte(
    x, sub_var = "sex", panel = "cate",
    save = list(filename = "Supplementary Figure 13"))))
  draw(res)
  expect_identical(seen, paste(
    "Supplementary Figure 13. Heterogeneity analysis of the effect of",
    "postoperative radiotherapy on disease-specific survival based on causal",
    "survival forest"))
  # a result that does not say which forest it is gets no name guessed
  bare <- res
  attr(bare, "analysis")$forest <- NULL
  expect_error(draw(bare), "does not record its forest")
})


test_that("save writes a PDF at the page size", {
  skip_if_not_installed("RegR")
  res <- save_res()
  withr::local_dir(withr::local_tempdir())
  p <- suppressWarnings(save_hte(res, sub_var = "sex", panel = "cate",
                                 save = list(filename = "sf5")))
  expect_true(file.exists("sf5.pdf"))
  expect_s3_class(p, "patchwork")
})
