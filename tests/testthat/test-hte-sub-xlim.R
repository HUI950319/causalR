# A user-set `axis_args$xlim` narrower than the data clipped those intervals
# without saying so, while `xlim = NULL` takes the range from the data
# (paper-pac pac/TRT: a 183-patient subgroup reached +24.2% on a +-20% axis and
# only a read of the PDF text layer caught it). The plot still clips; it now
# names the rows and the limit that would hold them.

xlim_cache <- new.env()

xlim_res <- function() {
  skip_if_not_installed("grf")
  skip_if_not_installed("sandwich")
  if (is.null(xlim_cache$res)) {
    set.seed(20261117)
    n <- 400L
    d <- data.frame(age = round(stats::runif(n, 20, 85)),
                    sex = factor(sample(c("F", "M"), n, replace = TRUE)))
    d$z <- stats::rbinom(n, 1, 0.5)
    d$y <- stats::rbinom(n, 1, stats::plogis(-1 + 0.02 * (d$age - 50) +
                                               d$z * (0.2 + 0.8 * (d$sex == "M"))))
    xlim_cache$res <- suppressMessages(get_hte(
      d, cat_var = "z", sub_var = "sex", adj_var = "age", surv = "y",
      grf_args = list(num.trees = 200, seed = 1)))
  }
  xlim_cache$res
}

test_that("plt_hte_sub() warns when a given xlim clips a confidence interval", {
  res <- xlim_res()
  expect_warning(
    suppressMessages(plt_hte_sub(res, sub_var = "sex",
                                 axis_args = list(xlim = c(-0.001, 0.001)))),
    "clipped")
})

test_that("a wide enough xlim and the default auto range stay quiet", {
  res <- xlim_res()
  expect_no_warning(
    suppressMessages(plt_hte_sub(res, sub_var = "sex",
                                 axis_args = list(xlim = c(-1, 1)))))
  expect_no_warning(suppressMessages(plt_hte_sub(res, sub_var = "sex")))
})

# pretty() puts 3 * 0.1 = 0.30000000000000004 on the axis, just past a given
# limit of 0.3, and an exact comparison dropped it: the axis of FTC M1 paper 8
# (xlim = c(-0.1, 0.3)) stopped at 20% (2026-12-04).
test_that("a given xlim keeps the automatic ticks at its ends", {
  skip_if_not_installed("forestplot")
  skip_if_not_installed("ggplotify")
  res <- xlim_res()
  ticks <- function(xlim) {
    p <- suppressWarnings(suppressMessages(
      plt_hte_sub(res, sub_var = "sex", axis_args = list(xlim = xlim))))
    kids <- p$layers[[2]]$geom_params$grob$children
    Filter(function(k) inherits(k, "xaxis"), kids)[[1L]]$label
  }
  m <- "\u2212"
  expect_identical(ticks(c(-0.1, 0.3)), c(paste0(m, "10"), "0", "10", "20", "30"))
  expect_identical(ticks(c(-0.3, 0.1)), c(paste0(m, c("30", "20", "10")), "0", "10"))
  expect_identical(ticks(c(-1, 1)), c(paste0(m, c("100", "50")), "0", "50", "100"))
})

# A negative estimate that rounds to zero printed as "-0.0" (paper-pac PTC
# distant metastasis paper 15: White -0.2 (-0.3, -0.0), 2026-12-06): a
# number that rounds to zero takes no sign.
test_that("numbers that round to zero print without a minus sign", {
  m <- "−"
  expect_identical(.hte_minus("-0.2 (-0.3, -0.0)"), paste0(m, "0.2 (", m, "0.3, 0.0)"))
  expect_identical(.hte_minus("-0.00 (-0.05, 0.10)"), paste0("0.00 (", m, "0.05, 0.10)"))
  expect_identical(.hte_minus(c("-0", "-0.001", "A - B")), c("0", paste0(m, "0.001"), "A - B"))
  expect_identical(.hte_minus(paste0(m, "0.0")), "0.0")
})

# forestplot ends the axis at its outer ticks, so a given limit between two
# ticks was cut off: xlim = c(-0.04, 0.10) drew 0 to 10% (paper-pac PTC
# distant metastasis paper 65, 2026-12-10). A blank tick carries it there.
test_that("a given xlim between ticks still ends the axis there", {
  skip_if_not_installed("forestplot")
  skip_if_not_installed("ggplotify")
  res <- xlim_res()
  p <- suppressWarnings(suppressMessages(
    plt_hte_sub(res, sub_var = "sex", axis_args = list(xlim = c(-0.15, 0.45)))))
  kids <- p$layers[[2]]$geom_params$grob$children
  ax <- Filter(function(k) inherits(k, "xaxis"), kids)[[1L]]
  expect_equal(range(ax$at), c(-0.15, 0.45))
  expect_identical(ax$label[ax$at %in% c(-0.15, 0.45)], c(" ", " "))
  expect_identical(ax$label[ax$label != " "], c("0", "20", "40"))
})

# With the reference line near one end of the automatic axis, the direction
# label on that side widened the whole forest column: risk differences of
# -0.5 to 8.9% made a 16.5 in page (paper-pac PTC distant metastasis paper
# 65, 2026-12-10). The short side takes whole tick steps instead.
test_that("the automatic axis widens its short side rather than the page", {
  skip_if_not_installed("forestplot")
  skip_if_not_installed("ggplotify")
  res <- xlim_res()
  # risk differences of -0.5 to 8.9%, as in paper 65
  eff <- list(sex = c(F = "0.002 (-0.005, 0.009)", M = "0.051 (0.013, 0.089)"),
              "All patients" = "0.007 (0.000, 0.015)")
  draw <- function(...) suppressWarnings(suppressMessages(
    plt_hte_sub(res, sub_var = "sex", effect = eff, ...)))
  axis_of <- function(p) Filter(function(k) inherits(k, "xaxis"),
                                p$layers[[2]]$geom_params$grob$children)[[1L]]
  p <- draw()
  bare <- draw(axis_args = list(direction_labels = FALSE))
  # the page was 10.3 in against 7.0 in without the labels
  expect_lte(attr(p, "plot_size")[["width"]],
             attr(bare, "plot_size")[["width"]] + 0.3)
  # every 2.5 from -7.5 to 7.5, a blank tick on to each end of the range
  ax <- axis_of(p)
  expect_identical(ax$label[ax$label != " "],
                   c(paste0("\u2212", c("7.5", "5", "2.5")), "0", "2.5", "5", "7.5"))
  expect_equal(range(ax$at), c(-0.09, 0.09))
  # a given axis is left as given
  ax <- axis_of(draw(axis_args = list(xlim = c(-0.02, 0.1))))
  expect_equal(range(ax$at), c(-0.02, 0.1))
})

# A cell whose printed numbers repeat takes two decimals: 0.25 (0.16, 0.35)
# printed "0.3 (0.2, 0.3)" (author, 2026-12-11, paper-pac PTC distant
# metastasis paper 63, Supplementary Figure 6; paper 18 "0.0 (0.0, 0.1)").
test_that("an estimate whose printed numbers repeat takes two decimals", {
  m <- "−"
  expect_identical(.hte_ci_text(0.25, 0.16, 0.35, 1L), "0.25 (0.16, 0.35)")
  expect_identical(.hte_ci_text(0.04, 0.01, 0.07, 1L), "0.04 (0.01, 0.07)")
  expect_identical(.hte_ci_text(-0.25, -0.34, -0.16, 1L),
                   paste0(m, "0.25 (", m, "0.34, ", m, "0.16)"))
  # distinct numbers keep their decimals, as do two-decimal cells
  expect_identical(.hte_ci_text(c(0.7, NA), c(0, 0), c(1.5, 0), 1L),
                   c("0.7 (0.0, 1.5)", "—"))
  expect_identical(.hte_ci_text(1.004, 1.001, 1.2, 2L), "1.00 (1.00, 1.20)")
})
