## The five open items of the 0.4.1 audit: every replicate under the settings of its point fit
## (k4_mv_boot lsgate, k4_boot with the floor rule), the piece labels of k4eq_fit on the whole locus,
## the calibration of arcc_gof, and the R/Python differences (checked by the parity harnesses; here the
## R side of each).

## a run whose free fit with drift is unphysical below the floor -1.2 (k4_fit(gate = TRUE) accepts it there)
floor_run <- function() {
  x <- seq(0, 20, length.out = 160)
  list(x = x, y = 2 + 1.5 * x + 100 * k4_cdf(x, 17, 1.5, -0.6, 0.3) + 3 * sin(4321 * seq_along(x) + 90))
}
## a curve whose least-squares replicates are often unphysical: steep drift, the rise late in the window
late_run <- function() {
  x <- seq(0, 12, length.out = 150)
  list(x = x, y = 0.62 + 3.1857 * x + 366.8431 * k4_cdf(x, 9.4158, 7.865, -0.98, 0.6312) +
         9 * sin(9871 * seq_len(150) + 1))
}
phys_a <- function(a, x) is.finite(a) & a >= 0 & a <= max(x)

test_that("k4_mv_boot: replicates of the least-squares pipelines follow the point fit's rule (lsgate)", {
  skip_on_cran()                                 # about 10 s
  R <- late_run(); box <- c(-0.98, 0.95, -60, 4)
  run <- function(g) k4_mv_boot(R$x, R$y, B = 30L, seed = 4207L, bounds = box, drift = TRUE,
                                arcstarts = "single", maxit = 300L, lsgate = g)
  p <- run("point"); b <- run("both")
  ## the point fits do not depend on whether the replicates are gated
  expect_identical(b$a_pt, p$a_pt)
  ls <- c("LS", "med9-LS", "med21-LS", "GEV-LS", "transient-excised", "grid-odd", "grid-even")
  expect_true(all(phys_a(b$a_pt[ls], R$x)))
  ## a physical refit is kept as it is: single-fit pipelines agree wherever the ungated replicate is physical
  for (m in c("med9-LS", "med21-LS", "GEV-LS")) {
    ok <- phys_a(p$A[, m], R$x)
    expect_identical(b$A[ok, m], p$A[ok, m])
  }
  ## and the rule removes unphysical replicates the ungated refit leaves (here in every pipeline)
  np <- colSums(!phys_a(p$A[, ls], R$x)); nb <- colSums(!phys_a(b$A[, ls], R$x))
  expect_true(all(nb <= np)); expect_gt(sum(np - nb), 10)
  expect_error(k4_mv_boot(R$x, R$y, B = 0L, lsgate = "sometimes"))
})

test_that("k4_mv_boot lsgate is bit-identical on 1, 2 and 4 threads", {
  skip_on_cran()                                 # about 15 s
  old <- options(arcstat.threads = NULL); on.exit(options(old))
  R <- late_run()
  run <- function(nt) { options(arcstat.threads = nt)
    k4_mv_boot(R$x, R$y, B = 6L, bounds = c(-0.98, 0.95, -60, 4), drift = TRUE, arcstarts = "single",
               maxit = 300L, lsgate = "both") }
  one <- run(1L)
  expect_identical(run(2L), one); expect_identical(run(4L), one)
})

test_that("k4eq_fit labels the pieces of the whole locus by the sign of the fitted h, with and without gate", {
  x <- seq(0, 20, length.out = 150)
  for (hh in c(-0.6, -0.05, 0.02, 0.15, 0.3)) {
    y <- 1 + 0.2 * x + 300 * k4_cdf(x, 9, 2, k4_locus_k(hh), hh) + 3 * sin(4321 * seq_along(x))
    for (g in list(FALSE, "best")) {
      f <- k4eq_fit(x, y, gate = g)
      fit <- f$fit[1, ]; P <- f$pieces[1, , ]
      expect_identical(unname(fit[["piece"]]), if (fit[["h"]] < 0) 1 else 2)
      for (p in 1:2) if (is.finite(P["rss", p])) {
        expect_identical(unname(P["piece", p]), as.double(p))
        expect_identical(unname(P["h", p] < 0), p == 1)
      }
      ## the fit is the best of the pieces, and sits in the piece it is labelled with
      expect_identical(unname(P[, fit[["piece"]]]), unname(fit))
      expect_identical(unname(fit[["rss"]]), min(P["rss", ], na.rm = TRUE))
    }
  }
})

test_that("k4_boot reproduces a point fit made with every gate, the floor rule included", {
  R <- floor_run(); box <- c(-0.98, 0.95, -60, 4); n <- length(R$x)
  same <- function(b, f, tol = 1e-6) {
    q <- b$boot[1, c("a", "b", "k", "h", "m"), 1]; p <- f[1, c("a", "b", "k", "h", "m")]
    expect_identical(is.nan(q), is.nan(p))
    expect_equal(unname(q[!is.nan(q)]), unname(p[!is.nan(p)]), tolerance = tol)
  }
  ## gate = TRUE: physical at the floor -1.2 and not below it
  fT <- k4_fit(R$x, R$y, gate = TRUE)
  expect_identical(unname(fT[1, c("h_floor", "physical")]), c(-1.2, 1))
  same(k4_boot(R$x, R$y, fT, box, B = 1L, block = n, gate = TRUE), fT)
  same(k4_boot(R$x, R$y, k4_fit(R$x, R$y), box, B = 1L, block = n), k4_fit(R$x, R$y))
  fB <- k4_fit(R$x, R$y, gate = "best"); same(k4_boot(R$x, R$y, fB, box, B = 1L, block = n, gate = "best"), fB)
  fG <- k4_fit(R$x, R$y, gate = TRUE, gev = TRUE)
  expect_identical(unname(fG[1, "gev"]), 1)
  bG <- k4_boot(R$x, R$y, fG, box, B = 1L, block = n, gate = TRUE); same(bG, fG)
  expect_true(is.nan(bG$boot[1, "sel", 1]))
  ## a binding floor: the point fit sits at h = 1 (unphysical, physical at no floor) and the refit stays
  ## there; without the floor the same refit slides down to h = 0.96
  fl <- c(-60, 1); f1 <- k4_fit(R$x, R$y, gate = TRUE, floors = fl)
  expect_identical(unname(f1[1, c("h_floor", "physical")]), c(1, 0))
  expect_equal(unname(f1[1, "h"]), 1, tolerance = 1e-12)
  same(k4_boot(R$x, R$y, f1, box, B = 1L, block = n, gate = TRUE, floors = fl), f1)
  expect_lt(k4_boot(R$x, R$y, f1, box, B = 1L, block = n)$boot[1, "h", 1], 0.97)
  b1 <- k4_boot(R$x, R$y, f1, box, B = 30L, gate = TRUE, floors = fl)$boot[, , 1]
  expect_true(all(b1[, "h"] >= 1, na.rm = TRUE)); expect_lt(sum(is.nan(b1[, "h"])), 3)
  ## the rule from the point fit's floor on: a replicate is physical, or fitted at the last floor
  bT <- k4_boot(R$x, R$y, fT, box, B = 40L, gate = TRUE)$boot[, , 1]
  ok <- is.finite(bT[, "h"]); expect_gt(sum(ok), 35)
  expect_true(all(bT[ok, "h"] >= -1.2))
  expect_true(all(phys_a(bT[ok, "a"], R$x) | bT[ok, "h"] >= 0))
  expect_error(k4_boot(R$x, R$y, fT[, 1:12, drop = FALSE], box, B = 1L, gate = TRUE), "h_floor")
  expect_error(k4_boot(R$x, R$y, f1, box, B = 1L, gate = TRUE), "one of `floors`")
  ## with a gate sel counts a physical h = 0 refit only, so it is never 1 where the ungated sel is 0
  s0 <- k4_boot(R$x, R$y, fB, box, B = 40L)$boot[, "sel", 1]
  s1 <- k4_boot(R$x, R$y, fB, box, B = 40L, gate = "best")$boot[, "sel", 1]
  ok <- is.finite(s1)
  expect_true(all(s1[ok] <= s0[ok]))
})

test_that("arcc_gof: the fixed calibration is unchanged, the parametric one refits inside", {
  set.seed(7); th <- rarccirc(150, arccirc(0.4, 0.3))
  f <- fit_arccirc(th, nodes = 512L)
  ## the fixed calibration with a member given in advance
  g <- arcc_gof(th, list(c3 = 0.4, mu = 0.3), B = 199L, seed = 11L)
  expect_identical(names(g), c("stat", "p"))
  expect_identical(g, arcc_gof(th, list(c3 = 0.4, mu = 0.3), B = 199L, seed = 11L, calibrate = "fixed"))
  ## the parametric calibration fits the data by fit_arccirc with the same nodes and returns that fit
  p <- arcc_gof(th, f, B = 99L, seed = 3L, calibrate = "parametric", nodes = 512L)
  expect_identical(c(p$c3, p$mu), c(f$c3, f$mu))
  expect_identical(p$stat, arcc_gof(th, f, B = 9L)$stat)
  expect_true(p$p > 0 && p$p <= 1 && abs(p$p * 100 - round(p$p * 100)) < 1e-9)
  expect_error(arcc_gof(th, list(c3 = f$c3 + 0.01, mu = f$mu), B = 9L, calibrate = "parametric", nodes = 512L),
               "fit_arccirc")
  expect_error(arcc_gof(th, f, B = 9L, calibrate = "exact"))
  ## a gross misfit is detected by both
  bi <- c(rnorm(150, 0, 0.2), rnorm(150, pi, 0.2)) %% (2 * pi)
  expect_lt(arcc_gof(bi, fit_arccirc(bi, 512L), B = 99L, calibrate = "parametric", nodes = 512L)$p, 0.05)
})

test_that("arcc_gof parametric calibration is bit-identical on 1, 2 and 4 threads", {
  skip_on_cran()
  old <- options(arcstat.threads = NULL); on.exit(options(old))
  set.seed(8); th <- rarccirc(80, arccirc(-0.3, 2))
  f <- fit_arccirc(th, nodes = 256L)
  run <- function(nt) { options(arcstat.threads = nt)
    arcc_gof(th, f, B = 59L, seed = 5L, calibrate = "parametric", nodes = 256L) }
  one <- run(1L)
  expect_identical(run(2L), one); expect_identical(run(4L), one)
})

test_that("arcc_gof with a fitted member: the fixed calibration is not exact, the parametric one holds", {
  skip_on_cran()                                 # about 30 s
  ## rejection rates at 0.10 on R samples, the member fitted by fit_arccirc; se is the binomial standard error
  R <- 300L; se <- sqrt(0.09 / R)
  rates <- function(c3, n) {
    set.seed(20261128)
    p <- vapply(seq_len(R), function(r) {
      th <- rarccirc(n, arccirc(c3, 1)); f <- fit_arccirc(th, nodes = 256L)
      c(arcc_gof(th, f, B = 99L, seed = r)$p,
        arcc_gof(th, f, B = 99L, seed = r, calibrate = "parametric", nodes = 256L)$p)
    }, c(0, 0))
    rowMeans(p <= 0.10)
  }
  ## at c3 = 0 the parametric calibration is at the nominal level
  r0 <- rates(0, 80); expect_lt(abs(r0[2] - 0.10), 4 * se)
  ## at c3 = 0.9 the sign of the fit is often wrong: the fixed calibration rejects far too often, the
  ## parametric one, which repeats the fit, does not exceed the nominal level
  r9 <- rates(0.9, 100); expect_gt(r9[1], 0.10 + 6 * se); expect_lt(r9[2], 0.10 + 2 * se)
})

test_that("k4_icc numbers groups by first appearance and drops non-finite y", {
  y <- c(1.1, 5.1, 9.0, 1.2, 5.3, 9.2, 1.0, 4.9, 8.8, NA, Inf)
  g <- c("c", "a", "b", "c", "a", "b", "c", "a", "b", "a", "z")
  v <- k4_icc(y, g)
  expect_identical(v, k4_icc(y[1:9], g[1:9]))
  ## the numbering is the first appearance, whatever the labels
  expect_identical(v, k4_icc(y[1:9], c(3, 1, 2)[match(g[1:9], c("c", "a", "b"))]))
  expect_error(k4_icc(c(1, 2, 3, 4), c(1, NA, 2, 2)), "missing")
})
