# One line width for frames, strips and ticks (author, 2026-12-08): the strips
# of these plots were drawn unclipped, twice as wide as the clipped panel frame,
# and the ticks wider than the frame looks (300 dpi audit of the strip plots).
# The strip plots now finish with UtilsR::fmt_frame(): strips lose the side
# against the panel, ticks take the width the frame shows.

skip_if_frame_unsupported <- function() {
  skip_if(utils::packageVersion("ggplot2") < "4.0.0", "fmt_frame() needs ggplot2 4.0")
  skip_if_not_installed("S7")
  skip_if(utils::packageVersion("UtilsR") < "0.6.24", "needs UtilsR::fmt_frame()")
  skip_if_not_installed("grf")
}

frame_find_all <- function(x, keep, acc = list()) {
  if (keep(x)) acc[[length(acc) + 1L]] <- x
  for (k in c(if (inherits(x, "gtable")) x$grobs, x$children)) acc <- frame_find_all(k, keep, acc)
  acc
}

frame_visible <- function(col) {
  !is.null(col) && !all(is.na(col)) && !all(col %in% c("transparent", "#FFFFFF00"))
}

# Per gtable: strips framed as their panel is, and ticks at the frame's width.
frame_gtable <- function(g) {
  real <- function(i) !inherits(g$grobs[[i]], "zeroGrob")
  panel <- Filter(real, which(startsWith(g$layout$name, "panel")))
  if (!length(panel)) return(NULL)
  border <- frame_find_all(g$grobs[[panel[[1]]]], function(x) {
    inherits(x, "rect") && grepl("panel.border", x$name %||% "")
  })
  if (!length(border) || !frame_visible(border[[1]]$gp$col)) return(NULL)
  border <- border[[1]]
  clipped <- identical(g$layout$clip[panel[[1]]], "on") ||
    isTRUE(g$grobs[[panel[[1]]]]$vp$clip)
  strips <- Filter(real, which(startsWith(g$layout$name, "strip-")))
  ok <- vapply(strips, function(i) {
    boxes <- frame_find_all(g$grobs[[i]], function(x) {
      inherits(x, "rect") && frame_visible(x$gp$col) && (x$gp$lwd %||% 1) > 0
    })
    if (clipped) {
      segs <- frame_find_all(g$grobs[[i]], function(x) {
        inherits(x, "segments") && startsWith(x$name %||% "", "sides_")
      })
      (!length(boxes) && !length(segs)) ||
        (!length(boxes) && isTRUE(all.equal(segs[[1]]$gp$lwd, border$gp$lwd)))
    } else {
      !length(boxes) || isTRUE(all.equal(boxes[[1]]$gp$lwd, border$gp$lwd))
    }
  }, logical(1))
  axes <- Filter(real, which(startsWith(g$layout$name, "axis-b") |
                               startsWith(g$layout$name, "axis-l")))
  ticks <- unlist(lapply(axes, function(i) {
    frame_find_all(g$grobs[[i]], function(x) inherits(x, "polyline"))
  }), recursive = FALSE)
  shown <- if (clipped) border$gp$lwd / 2 else border$gp$lwd
  ticks_ok <- vapply(ticks, function(t) {
    isTRUE(all.equal(t$gp$lwd, shown)) && identical(t$gp$lineend, "butt")
  }, logical(1))
  data.frame(strips = length(strips), strips_ok = sum(ok),
             ticks = length(ticks), ticks_ok = sum(ticks_ok))
}

frame_report <- function(p) {
  leaves <- function(x) {
    if (inherits(x, "patchwork")) {
      return(unlist(lapply(seq_along(x), function(i) leaves(x[[i]])), recursive = FALSE))
    }
    if (inherits(x, "ggplot")) list(x) else list()
  }
  do.call(rbind, lapply(leaves(p), function(q) frame_gtable(ggplot2::ggplotGrob(q))))
}

expect_one_frame <- function(p) {
  r <- frame_report(p)
  expect_true(!is.null(r) && sum(r$strips) > 0L)
  expect_identical(r$strips_ok, r$strips)
  expect_identical(r$ticks_ok, r$ticks)
}

test_that("CATE plots keep one line where strips meet their panels", {
  skip_if_frame_unsupported()
  withr::local_pdf(NULL)
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(20260923)
  n <- 500L
  d <- data.frame(age   = round(stats::runif(n, 20, 85)),
                  sex   = factor(sample(c("F", "M"), n, replace = TRUE)),
                  stage = factor(sample(c("I", "II", "III"), n, replace = TRUE)))
  d$z <- stats::rbinom(n, 1, 0.5)
  d$y <- stats::rbinom(n, 1, stats::plogis(-1 + 0.02 * (d$age - 50) +
                                             d$z * (0.2 + 0.6 * (d$sex == "M"))))
  dep <- quiet(get_hte(keep_trees = TRUE, d, cat_var = "z", sub_var = "sex",
                       adj_var = c("age", "stage"), surv = "y",
                       factor_encoding = "onehot",
                       grf_args = list(num.trees = 200, seed = 1)))
  expect_one_frame(quiet(plt_hte_dep(dep)))
  expect_one_frame(quiet(plt_hte_cate(dep, sub_var = "sex")))
})

test_that("RATE and univariate HTE plots keep one line where strips meet their panels", {
  skip_if_frame_unsupported()
  withr::local_pdf(NULL)
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(3)
  n <- 600L
  d <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  d$z <- stats::rbinom(n, 1, 0.5)
  d$y <- d$x2 + d$z * (1 + d$x1) + stats::rnorm(n)
  rc <- quiet(get_hte(d, "z", adj_var = c("x1", "x2"), surv = "y",
                      grf_args = list(num.trees = 200, seed = 1)))
  expect_one_frame(quiet(plt_hte_rate(rc, seed = 7)))

  set.seed(510)
  n <- 800L
  u <- data.frame(w1 = stats::rnorm(n), w2 = stats::rnorm(n),
                  w3 = stats::rnorm(n, 0, 2), w4 = stats::rnorm(n),
                  sex = factor(sample(c("F", "M"), n, replace = TRUE)))
  u$a <- stats::rbinom(n, 1, stats::plogis(0.5 * u$w1))
  u$y <- u$w1 + u$w2 + u$a * (u$w3 + (u$sex == "M")) + stats::rnorm(n)
  uni <- quiet(get_hte_unihtee(u, cat_var = "a", adj_var = c("w1", "w2", "w3", "w4", "sex"),
                               surv = "y", method = "glm"))
  expect_one_frame(quiet(plt_hte_unihtee(uni, type = "dep", x_var = c("w3", "sex"))))
})
