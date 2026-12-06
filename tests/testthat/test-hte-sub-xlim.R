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
