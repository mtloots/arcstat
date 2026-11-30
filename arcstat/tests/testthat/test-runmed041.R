## 0.4.1: one running median with stats::runmed's end rule, the quantile-domain band integral, the
## multi-start arc pipeline of k4_mv_boot, and the explicit pipeline rule of k4_mv_share.

## the running median of 0.4.0, written out independently of the C: the window cut to the points
## available, median of what remains
runmed040 <- function(y, w) {
  n <- length(y); h <- w %/% 2
  vapply(seq_len(n), function(i) { v <- sort(y[max(1, i - h):min(n, i + h)]); m <- length(v)
    if (m %% 2) v[(m + 1) / 2] else 0.5 * (v[m / 2] + v[m / 2 + 1]) }, 0)
}

test_that("k4_runmed equals stats::runmed exactly, end rules median and keep", {
  set.seed(41)
  for (r in 1:400) {
    n <- sample(c(1:12, 25L, 60L, 601L), 1); w <- sample(c(1:23, 41L), 1)
    y <- round(cumsum(stats::rnorm(n)) + stats::rexp(n), sample(c(0, 1, 8), 1))     # ties when rounded
    tk <- suppressWarnings(as.numeric(stats::runmed(y, w, endrule = "median")))
    kp <- suppressWarnings(as.numeric(stats::runmed(y, w, endrule = "keep")))
    expect_identical(k4_runmed(y, w), tk)
    expect_identical(k4_runmed(y, w, "median"), tk)
    expect_identical(k4_runmed(y, w, "keep"), kp)
  }
  ## edge cases: n below the window, n = 1 and 2, even windows, constant and tied series
  expect_identical(k4_runmed(c(3, 1), 9L), c(3, 1))
  expect_identical(k4_runmed(5, 3L), 5)
  expect_identical(k4_runmed(double(0), 3L), double(0))
  for (y in list(c(2, 9, 4, 4, 4, 1, 7), rep(1, 9), c(1, 1, 2, 2, 1, 1)))
    for (w in 2:8) expect_identical(k4_runmed(y, w), suppressWarnings(as.numeric(stats::runmed(y, w))))
})

test_that("Tukey's rule returns a monotone series unchanged, the 0.4.0 rule does not", {
  y <- as.double(1:50)
  for (w in c(3L, 5L, 9L, 21L)) {
    expect_identical(k4_runmed(y, w), y)
    expect_identical(k4_runmed(rev(y), w), rev(y))
    expect_identical(k4_runmed(y, w, "keep"), y)
  }
  expect_identical(k4_runmed(as.double(1:10), 5L, "truncated"), c(2, 2.5, 3:8, 8.5, 9))
})

test_that("endrule = 'truncated' reproduces k4_runmed of 0.4.0 bit for bit", {
  f <- readRDS(test_path("fixtures", "arcstat040.rds"))          # computed with arcstat 0.4.0
  for (r in f$runmed) for (i in seq_along(r$w)) {
    expect_identical(k4_runmed(r$y, r$w[i], "truncated"), r$out[[i]])
    expect_identical(runmed040(r$y, 2L * (r$w[i] %/% 2L) + 1L), r$out[[i]])
  }
  set.seed(7)
  for (r in 1:100) {
    n <- sample(c(3:15, 80L), 1); w <- sample(1:25, 1); y <- round(stats::rnorm(n), 1)
    expect_identical(k4_runmed(y, w, "truncated"), runmed040(y, 2L * (w %/% 2L) + 1L))
  }
})

test_that("the running median refuses what it cannot smooth", {
  expect_error(k4_runmed(c(1, NA, 3), 3L), "finite")
  expect_error(k4_runmed(c(1, Inf, 3), 3L), "finite")
  expect_error(k4_runmed(1:5, 0L))
  expect_error(k4_runmed(1:5, 3L, "constant"))
  expect_error(k4_fit_nalr(c(1, 2, NA, 4), 1:4, rep(0, 6)))
})

test_that("k4_lmom_window takes the running median of k4_runmed under each end rule", {
  x <- seq(0, 20, length.out = 300)
  y <- 1 + 300 * k4_cdf(x, 9, 2, -0.2, 0.3) + 3 * sin(4321 * seq_along(x))
  a <- k4_lmom_window(x, y, c(1, 0, 300), ngrid = 400L, nmodel = 400L)
  expect_identical(a, k4_lmom_window(x, y, c(1, 0, 300), ngrid = 400L, nmodel = 400L, endrule = "median"))
  b <- k4_lmom_window(x, y, c(1, 0, 300), ngrid = 400L, nmodel = 400L, endrule = "truncated")
  expect_true(all(is.finite(a[1, 1:5])) && all(is.finite(b[1, 1:5])))
  expect_false(identical(a, b))                         # the end rule reaches the smoothed curve
})

test_that("the quantile-domain band integral is exact where the Gauss-Legendre rule is not", {
  ## with p = 1 and no drift the band length is the width plus g1 times the rise of F: closed form,
  ## including bands that hold an end of the support (h > 0: lower end; k > 0: upper end)
  br <- seq(0, 24, length.out = 13)
  for (sh in list(c(0.2, 0.4), c(0.3, 0.95), c(-0.5, 0.999), c(0, 1.3), c(0.6, 3.5), c(0.9, -0.5),
                  c(-0.95, -2), c(0, 0), c(0.3, 0), c(-0.9, 1e-9))) {
    th <- c(1, 300, 8, 1.7, sh)
    ex <- diff(br) + 300 * diff(k4_cdf(br, 8, 1.7, sh[1], sh[2]))
    expect_lt(max(abs(k4_band_model(th, br, p = 1) / ex - 1)), 1e-10)
  }
  th <- c(1, 300, 8, 1.7, 0.3, 0.95)
  ex <- diff(br) + 300 * diff(k4_cdf(br, 8, 1.7, 0.3, 0.95))
  expect_gt(max(abs(k4_band_model(th, br, p = 1, quad = "gl") / ex - 1)), 1e-4)     # the 0.4.0 rule
  ## p = 2 against a fine composite Simpson rule
  th <- c(1, 250, 7, 0.9, 0.1, 0.92)
  sim <- function(a, b) { x <- seq(a, b, length.out = 200001); g <- sqrt(1 + (250 * k4_pdf(x, 7, 0.9, 0.1, 0.92))^2)
    (b - a) / 200000 / 3 * (g[1] + g[200001] + 4 * sum(g[seq(2, 200000, 2)]) + 2 * sum(g[seq(3, 199999, 2)])) }
  xL <- 7 + 0.9 * (1 - 0.92^-0.1) / 0.1                                  # the lower end, inside band 1
  br2 <- c(5.5, xL + 1e-3, 9, 14)
  ref <- c(sim(5.5, xL) + sim(xL, xL + 1e-3), sim(xL + 1e-3, 9), sim(9, 14))
  expect_lt(max(abs(k4_band_model(th, br2) / ref - 1)), 2e-7)            # Simpson's own error near the end
})

test_that("the band lengths are smooth in the shape where the old rule jumped", {
  ## h near one puts a near-jump of the density at the lower end of the support, inside a band
  hs <- seq(0.899, 0.901, length.out = 41); br <- seq(0, 20, length.out = 13)
  S <- t(vapply(hs, function(h) k4_band_model(c(2, 280, 6, 4, 0.15, h), br), double(12)))
  d1 <- apply(S, 2, function(s) max(abs(diff(s)))); d2 <- apply(S, 2, function(s) max(abs(diff(s, differences = 2))))
  expect_lt(max(d2 / pmax(d1, 1e-300)), 0.01)                       # first differences vary smoothly
})

test_that("k4_fit_nalr: 0.4.0 settings reproduce 0.4.0, and several starts keep the lowest", {
  f <- readRDS(test_path("fixtures", "arcstat040.rds"))
  st <- c(1, log(290), 7.8, log(2.1), 0.1, log(0.45))
  expect_identical(k4_fit_nalr(f$mv$x, f$mv$y, st, endrule = "truncated", quad = "gl"), f$nalr)
  S <- rbind(st, c(1, log(250), 6, log(3), -0.3, log(0.9)), c(0, log(320), 9, log(1.5), 0.4, log(0.2)))
  one <- lapply(1:3, function(i) k4_fit_nalr(f$mv$x, f$mv$y, S[i, ]))
  all3 <- k4_fit_nalr(f$mv$x, f$mv$y, S)
  b <- which.min(vapply(one, `[[`, 0, "obj"))
  expect_identical(all3, one[[b]])
  expect_lte(k4_fit_nalr(f$mv$x, f$mv$y, st, polish = TRUE)$obj, one[[1]]$obj)
})

test_that("k4_mv_boot with the 0.4.0 settings reproduces 0.4.0 to the last bit", {
  f <- readRDS(test_path("fixtures", "arcstat040.rds"))
  m <- k4_mv_boot(f$mv$x, f$mv$y, cut = 1, B = 3L, seed = 4207L, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L,
                  drift = TRUE, endrule = "truncated", arcstarts = "single", arcquad = "gl", lsgate = "point")
  ## the fixture was written on macOS arm64; bitwise identity holds only there, because other
  ## platforms' libm differs in the last bit and the bootstrap refits can stop at nearby points
  ## column 4 is the single-start arc pipeline of 0.4.0, which is start-sensitive by design (the
  ## reason 0.4.1 adds the double start), so off the build platform it is only required to be finite
  keep <- setdiff(seq_along(m$a_pt), 4L)
  expect_equal(m$a_pt[keep], f$mv$out$a_pt[keep], tolerance = 1e-6)
  expect_equal(m$A[, keep], f$mv$out$A[, keep], tolerance = 1e-6)
  expect_true(all(is.finite(m$A[, 4])) && is.finite(m$a_pt[4]))
  if (Sys.info()[["sysname"]] == "Darwin" && R.version$arch %in% c("aarch64", "arm64")) {
    expect_identical(m$a_pt, f$mv$out$a_pt)
    expect_identical(m$A, f$mv$out$A)
  }
})

test_that("the multi-start arc pipeline never ends above the single start", {
  skip_on_cran()                                 # about 10 s
  set.seed(9); x <- seq(0, 20, length.out = 200)
  for (sh in list(c(-0.3, 0.7), c(0.35, 0.9), c(-0.8, -1), c(0.1, 1.4))) {
    y <- 1 + 0.4 * x + 300 * k4_cdf(x, 8, 2.5, sh[1], sh[2]) + stats::rnorm(200, sd = 2)
    for (er in c("tukey", "truncated")) {
      s <- k4_mv_boot(x, y, B = 0L, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE, endrule = er,
                      arcstarts = "single")
      m <- k4_mv_boot(x, y, B = 0L, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE, endrule = er)
      expect_lte(m$arc_fit[["obj"]], s$arc_fit[["obj"]])
      ## the other seven pipelines do not depend on how the arc pipeline is started
      expect_identical(m$a_pt[-4], s$a_pt[-4])
      ## the reading is that of the fit returned
      r <- k4_readings(m$arc_fit[1:6])[["a"]]
      expect_identical(m$a_pt[["arc"]], if (is.finite(r)) r else NaN)
    }
  }
})

test_that("0.4.1 settings are bit-identical on 1, 2 and 4 threads", {
  skip_on_cran()                                 # about 20 s
  old <- options(arcstat.threads = NULL); on.exit(options(old))
  set.seed(5); x <- seq(0, 20, length.out = 160)
  y <- 1 + 0.3 * x + 290 * k4_cdf(x, 7, 2, 0.3, 0.85) + stats::rnorm(160, sd = 1.5)
  X <- list(x, x); Y <- list(y, rev(cummax(rev(y))) + stats::rnorm(160, sd = 0.5))
  run <- function(nt) {
    options(arcstat.threads = nt)
    list(k4_mv_boot(x, y, cut = 0.5, B = 4L, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE),
         k4_mv_boot(x, y, B = 3L, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, endrule = "keep"),
         k4_lmom_window(X, Y, rbind(c(1, 0.3, 290), c(1, 0.3, 290)), ngrid = 400L, nmodel = 400L),
         k4_lmom_window(X, Y, rbind(c(1, 0.3, 290), c(1, 0.3, 290)), ngrid = 400L, nmodel = 400L,
                        endrule = "truncated"))
  }
  one <- run(1L)
  expect_identical(run(2L), one)
  expect_identical(run(4L), one)
})

test_that("k4_mv_share says which pipelines it leaves out", {
  set.seed(3); A <- matrix(stats::rnorm(240), 40) + rep(1:6, each = 40) / 10 + stats::rnorm(40)
  colnames(A) <- letters[1:6]
  s <- k4_mv_share(A)
  expect_identical(s[["dropped"]], 0)
  expect_identical(attr(s, "kept"), stats::setNames(rep(TRUE, 6), letters[1:6]))
  B <- A; B[1:30, 2] <- NaN; B[1, 1] <- NaN
  expect_warning(sB <- k4_mv_share(B), "1 pipeline\\(s\\) left out.*: b")
  expect_identical(sB[["dropped"]], 1)
  expect_identical(unname(attr(sB, "kept")), c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE))
  ref <- k4_mv_share(A[-1, -2])
  expect_equal(sB[1:8], ref[1:8], tolerance = 1e-12)
  expect_silent(k4_mv_share(B, warn = FALSE))
  ## frac = 0 keeps the pipeline, and then only its finite replicates are used for all
  s0 <- k4_mv_share(B, frac = 0)
  expect_identical(s0[["dropped"]], 0)
  expect_identical(s0[["B"]], 10)
  expect_error(k4_mv_share(A, frac = 1.5))
})
