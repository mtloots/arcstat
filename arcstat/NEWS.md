# arcstat 0.4.1

## Bug fixes

* `k4eq_boot()` refitted every replicate WITH a linear drift term, whatever the point fit was: the
  setting of the point fit was not passed to the replicates (the back end held the flag at "drift" for
  every bootstrap). For a fit made with `k4eq_fit(drift = FALSE)` the replicates were therefore fitted
  by a different model from the one estimated, and the bootstrap spread of the reading was inflated
  (on two induction curves of 600 points, standard errors of 0.262 and 0.151 hours where the
  replicates refitted without drift give 0.138 and 0.103). Fits made with drift, the default, are not
  affected: their replicates are unchanged to the last bit.
* `k4_boot()` had the same fault: its replicates were always refitted with drift, so the bootstrap of a
  `k4_fit(drift = FALSE)` fit was wrong in the same way. Fits with drift are not affected.
* Both bootstraps now take a `drift` argument, by default read off the fit (a fit made without drift has
  a slope `m` of exactly zero), and refuse `drift = FALSE` for a fit that carries a slope. Their output
  gains a last column `m`, the fitted slope of each replicate, so that the setting can be checked.
* `k4_boot()` gains `gate`: `"best"` keeps a replicate only if its refit is physical, the rule of a point
  fit made with `gate = "best"`; and `gev` is now read from the `gev` column of a `k4_fit()` result when
  it is not given.
* `eqfit_bc_boot()` refuses a point fit that does not lie on the equivalence curve it is given: its
  replicates are always refitted on the curve, so a free fit would have been bootstrapped as a
  constrained one.
* `bb_evidence()` refuses a reference from `bb_ref_disc()` made for another sample size (the reference now
  carries its `n`). In Python its threshold is now R's type-7 quantile, so that the two fronts return the
  same evidence (they differed when the level fell between order statistics of the reference).
* The parallel loop of the exact interval of the circular family now honours `arc_threads()`.
* New tests check, for every bootstrap, that a replicate is fitted under the settings of its point fit
  (drift, submodel, box or bounds, locus piece and gate): a block as long as the series makes the
  replicate the data themselves, whose refit must return the point fit.

## Running median: one routine, the end rule of `stats::runmed()`

* `k4_runmed()` was documented as "shrinking symmetric windows at the edges" but cut the window to the
  points available and took the median of what remained, so at the first and last `(w - 1)/2` points the
  window was not symmetric and a monotone end was pulled towards the interior (`k4_runmed(1:10, 5)` gave
  2, 2.5, 3, ..., 8, 8.5, 9). `k4_lmom_window()` had a second running median with Tukey's end rule. There is
  now one C routine for every caller, with `endrule = "tukey"` (the default; `"median"` is a synonym), equal
  to `stats::runmed(endrule = "median")` to the last bit, `"keep"`, and `"truncated"`, the old rule, which
  reproduces 0.4.0 exactly. An even window is taken as `w + 1` and a window longer than the series is
  shortened, as `stats::runmed()` does. Non-finite values are refused.
* `endrule` is an argument of `k4_runmed()`, `k4_fit_nalr()`, `k4_mv_boot()` and `k4_lmom_window()`. The
  new default changes the results of `k4_fit_nalr()` and of the `med9-LS`, `med21-LS` and `arc` pipelines of
  `k4_mv_boot()` on series whose ends are not flat. In `k4_mv_boot()` the rule also places the start grid of
  the least-squares pipelines (in 0.4.0 the truncated rule did); the start grids of `k4_fit()`, `k4eq_fit()`
  and `wald_fit()` keep the truncated rule (they only place starts).
* The baseline anchor of the banded fit is the median of the first three per cent of the smoothed points, as
  documented; up to 0.4.0 at most 129 points were used (series longer than 4300 points).

## Banded arc-length fit

* The model band lengths were integrated by a fixed 60-point Gauss--Legendre rule per band. The kappa density
  has a power singularity at an end of its support (h > 0: a near-jump from zero at the lower end when h is
  near one, infinite for h > 1; k > 0: at the upper end), and in a band holding such an end the rule was in
  error by up to several per cent, with an error that jumped whenever the end crossed a node. The objective
  of the banded fit was therefore discontinuous (by 0.3 on a real run, at h = 0.92), and the optimiser
  stopped at the jumps. The band lengths are now integrated in the level `u = F(x)`, on a logarithmic scale,
  by the double-exponential rule, accurate to about 1e-13 for `p = 1` and `2` (`k4_band_model(quad =
  "quantile")`, the default; `quad = "gl"` is the old rule). `k4_fit_nalr()` has `quad`, `k4_mv_boot()` has
  `arcquad`.
* The arc pipeline of `k4_mv_boot()` was started once, from the `med9-LS` fit, although its objective has
  several local minima (on one run of the induction archive the reading moved by 0.4 h between starts). It is
  now fitted from four base curves (the `med9-LS`, `LS`, `med21-LS` and `GEV-LS` fits) and a grid of shapes
  and amplitudes laid on them, by restarted Nelder--Mead refined by Levenberg--Marquardt with the shape
  clamped to the box, and the lowest objective is kept; a replicate starts from the point fit and the four
  fits of the replicate (`arcstarts = "multi"`, the default; `"single"` is the old search). The result is
  the same at any thread count. `k4_mv_boot()` also returns `arc_fit`, the point fit of the arc pipeline with
  its objective and drift slope.
* `k4_mv_boot(endrule = "truncated", arcstarts = "single", arcquad = "gl", lsgate = "point")` reproduces
  0.4.0 to the last bit.
* `k4_fit_nalr()` accepts a matrix of starts (one per row; the lowest objective is kept) and `polish = TRUE`
  (Nelder--Mead restarted until it stops improving).

## Multiverse shares

* `k4_mv_share()` left out, silently, every pipeline with fewer than `frac` (60 per cent) finite readings,
  and then used only the replicates finite in all the others. Both rules are now documented; the result
  gains `dropped`, the number of pipelines left out, and an attribute `kept`, and a warning names the
  pipelines left out (`warn = FALSE` silences it). The default is unchanged.

## Found by an audit of the documentation against the code

* `k4_fit_varpro()` (and the replicates of `k4_boot()` and `k4_mv_boot()`, which use it) returned a start
  outside the box as a fit with a finite residual sum of squares when no start reached a point of the box;
  it now returns no fit.
* `k4_fit(gate = "best", gev = TRUE)` took the h = 0 submodel without checking that it was physical when the
  free fit had found no physical minimum; with a gate the submodel is now taken only if it is physical.
* `k4_band_trop_mean()` assigned a segment to the band of its right endpoint, and segments outside the
  breaks to the first or last band; it now uses the rule of `k4_band_sample()` (the midpoint, half-open),
  as its documentation said, so that the observed band lengths and their means are over the same segments.
* `arcc_exact_ci()` now reads the thread setting of `options(arcstat.threads)` itself.
* Python: `k4_mv_boot(cut = inf)` excised every point where R excises none; it now excises none.
  `k4_shared_perm()` refuses more than 32 groups in a problem, as R does.
* Help pages corrected: the fixed shape limits of `k4_fit_lmom()`, `k4_fit_aleq()`, `k4_fit_nls()` and
  `k4_fit_nalr()`; the quadrature of `al_band_model_star()`; the gate of `k4eq_boot()` with a tabulated
  locus (a profile over the nodes, not a local search); the seeds of `k4_boot()` and `k4eq_boot()` with a
  single seed; and in `k4_mv_boot()` the physical rule of the least-squares point fits, the default box
  (h >= 0 only), and the cases that return `NaN`.

## Replicates under the rule of their point fit; the five open items of the audit

* `k4_mv_boot()` took the point fits of its least-squares pipelines as the lowest PHYSICAL minimum of the
  start grid (`g1 > 0`, tangent reading inside the data), but refitted their replicates locally without that
  rule, so a replicate of a physical point fit could be unphysical. New argument `lsgate`: `"both"` (the
  default) applies the rule to the replicates as well (a replicate keeps its local refit if it is physical
  and is otherwise refitted by the point fit's rule from the whole start grid); `"point"` is the rule of
  0.4.0 (point fits only); `"none"` takes the lowest minimum everywhere. The default changes the replicates of
  the least-squares pipelines wherever an ungated refit was unphysical; the point fits do not change.
* `k4eq_fit()` on the whole locus labelled the pieces of an ungated fit by the half of the locus its search
  STARTED from, though the search may cross zero, while the gated fit was labelled by the sign of the fitted
  `h`. Both are now labelled by the sign: piece 1 is the best fit found with `h < 0`, piece 2 the best with
  `h >= 0`, in `fit` and in `pieces` (`NaN` where every fit found lies on one side). Fits on locus tables are
  unchanged.
* `k4_boot()` could not reproduce a `k4_fit(gate = TRUE)` point fit: it refitted replicates in the box
  without the floor the point fit was accepted at, and offered no floor rule. `k4_boot(gate = TRUE, floors =
  )` now applies the floor rule of `k4_fit()` from the point fit's own floor (column `h_floor`): the refit is
  made with `h` at least that floor and kept if physical, and otherwise remade at each later floor; the first
  physical refit is kept, and the refit at the last floor if none is. With any gate the `h = 0` refit behind
  `sel` now counts only if it is physical, as `k4_fit()` chooses the submodel with a gate. With a block as
  long as the run, the refit returns the point fit for every gate (tested); see the help page for the one
  exception (an unphysical point fit stopped on a falling ridge, where the Nelder--Mead refit continues).
* `arcc_gof()` claimed that its p-value is exact in level for the member fitted by `fit_arccirc()`. It is
  exact only for a member fixed in advance. With a fitted member its error has no fixed sign: estimation
  makes it conservative, but the sign of `c3` is fitted from the phase of the second trigonometric moment
  and is often wrong below a few thousand points, and the mirror-image fit is then rejected (at the 5 per
  cent level, 3.4 to 5.8 per cent rejections for `|c3| <= 0.6` and 39 per cent at `c3 = 0.9`, n = 100, in a
  simulation of 2000 samples per member). New `calibrate = "parametric"` (with `nodes`) repeats the fit,
  sign included, inside every reference sample (the parametric bootstrap); it is not exact either, but in
  the same study it rejected 5.0 per cent at `c3 = 0` and 2.2 to 3.5 per cent elsewhere, never above the
  nominal level. The default, `calibrate = "fixed"`, returns what 0.4.0 returned.
* R and Python now agree to the last bit where they did not: `k4_icc()` and Python `icc_oneway()` drop
  non-finite `y` and number the groups by first appearance in both fronts (R numbered them in sorted order,
  Python kept non-finite `y`), and both refuse a missing group label (R failed in the foreign call, Python
  made it a group); Python `k4_fit_nls()` has `drift`; Python `arcc_exact_ci()` has R's default
  grid of 81 points and returns `cgrid` and `excludes_uniform`, and Python `arcc_gof()` has `calibrate` and
  `nodes`.

# arcstat 0.4.0

## New features

* Kappa induction curves with drift, many runs in one call: `k4_fit()` (free fits, with options for
  holding h, the h = 0 submodel and acceptance of physical fits only), `k4eq_fit()` (fits on the
  equivalence locus, whole or tabulated), `k4_locus_k()` (the locus), `k4_boot()` and `k4eq_boot()`
  (residual bootstraps), `k4_shared_fit()` (runs sharing one shape) and `k4_shared_perm()` (the
  permutation test of a shared shape against a shape per group).
* `wald_fit()`, `wald_cdf()` and `wald_readings()` for inverse Gaussian curves.
* `bc_host_fit()` for beta-companion curves with drift, free and on the equivalence curve; the dense
  search is the default.
* `k4_lmom_window()` for L-moment matching over the observed window; `k4_mv_share()` for the
  variance components of a multiverse of fitting pipelines.
* `arc_threads()` sets the number of threads of every parallel loop (option `arcstat.threads` or
  environment variable `ARCSTAT_THREADS`; two by default). Results do not depend on it.

## Changes

* `k4_readings()`, `eq_readings()`, `eq_readings_vsl()` and `k4_tau34()` are computed in closed form
  or by quadrature to about 1e-15; readings on heavy tails and near the ends of the unit interval
  change.
* `bc_q()`, `bc_cdf()` and `bc_pdf()` keep their accuracy as beta approaches -1; `eq_bstar()` is
  defined up to the end of the curve.
* The companion curve of `eqfit_bc()`, `eqfit_bc_boot()`, `eqfit_score_at()`, `eqfit_msim()` and
  `eqfit_nullT()` is solved at every point instead of interpolated, and the minimiser of the last two
  is a global search; their values change and `maxit` has no effect there.
* `k4_mv_boot()` searches h on both sides of zero in the box it is given, refits every replicate from
  its pipeline's own point fit, and has `drift`.
* `k4_fit_aleq()` integrates bands at the ends of the unit interval exactly; `qmin_rho()` and
  `admiss_rho()` refine the grid minimum.
* The Python package is built with OpenMP where the compiler supports it.

# arcstat 0.3.1

* `al_pvalue()` could return a **negative** probability far in the right tail. The Lugannani-Rice
  tail is an asymptotic expansion and its correction term overshoots there: at n = 150 on badly
  non-uniform samples the returned value was -6.5e-29 and -2.1e-89. Numerically zero, and no
  decision at any conventional level was affected, but a probability must lie in [0, 1] and callers
  comparing against a level must never see a negative number. The value is now clamped to [0, 1] in
  the C back-end, so both the R and the Python bindings inherit the fix. Found 17 September 2026
  while using the test as a calibration instrument for a time-series language model. A regression
  test now checks the tail directly.

# arcstat 0.3.0

* **Breaking, and it corrects a wrong answer.** `al_scale()` now matches the sample band arc length
  to the spacing-corrected model band length `al_band_model_star()` rather than to the population
  band length `al_band_model()`. The old behaviour was inconsistent: order statistics inside the
  band are spaced like Q'(u)E/n with E standard exponential, so the polygonal sum converges to

      S*(sigma) = int E sqrt(f0(z)^2 + sigma^2 E^2) dz = E S(sigma E),

  and not to S(sigma). The two differ by a constant factor, because the square root is nonlinear
  and E[E^2] = 2 rather than 1, and the gap does NOT close as the sample grows. At the standard
  normal on the default band the old estimator returned about 1.05 when the scale was 1, at every
  sample size. `al_scale()` now returns 1.001 at n = 20000 and its bias shrinks with n.

  Estimates of SCALE change. Regression slopes computed from this estimator do not, because a
  multiplicative bias in the level cancels in a log-linear slope; interval coverage does change,
  and becomes correct.

* New `al_band_model_star()`, the spacing-corrected model band arc length, on both fronts. Its
  exponential expectation uses an 80-node Gauss-Legendre rule under the map t = s/(1 - s), which
  agrees with adaptive double integration to 3e-13 across sigma from 0.1 to 10 and across four
  bands. A Gauss-Laguerre rule was tried first and rejected: it reaches only 2e-5 at sigma = 10,
  because the integrand has a kink at t of order f/sigma that falls below its first node.

* New `al_scale_raw()`, the uncorrected estimator, retained only so that the size of the
  correction can be measured. It is inconsistent and is documented as such.

# arcstat 0.2.0

* **Breaking.** `k4_fit_varpro()` now searches the fourth shape parameter `h`
  DIRECTLY rather than on the log scale, and the sentinel asking for the free
  four-parameter fit changes from a negative `hfix` to `NA` (`NaN` in C and in
  Python). Column four of `starts` now carries `h` itself, not `log h`.

  This is not a refactor. On the log scale `h` was necessarily positive and the
  boundary at `h = 0` lay at minus infinity, so the free fit could not reach the
  negative half-line at all and crept toward the boundary reporting a spurious
  small `h` instead of naming the submodel it had effectively chosen. The
  negative half-line holds real members -- the log-logistic at `h = -1`, the
  Burr III and five-parameter logistic slice at `h = -1/m` -- and an audit of the
  edible-oil traces found curves that genuinely prefer it. `h = 0`, the
  generalised extreme value member, is now an interior point of the free search.

  **It fails silently if you do not act.** Code that passed `hfix = -1` to mean
  "fit h freely" now gets `h` HELD at -1, which fits the log-logistic and returns
  a plausible number. Replace any negative `hfix` meant as a free-fit request
  with `NA_real_` in R, or `hfix=None` in Python. Passing `hfix = 0` for the
  generalised extreme value submodel is unaffected, as is `NA`.

  Both fronts move together: the shared C back end, the R wrapper and the Python
  wrapper all take the new sentinel, and the Python front had been sending -1.0
  internally for a free fit.

* The quantile-family routines `arck4_q()`, `arck4_tau34()`, `arck4_fit_lmom()`,
  `arceq2_bc_q()` and `arceq2_bc_pdf()` are now registered as C callables and
  declared in `inst/include/arcstatAPI.h`, so a dependent package can call them
  from its own C rather than through R. The registration is additive: nothing
  already exported changes, no numerics are affected, and dynamic symbol lookup
  stays disabled, which is why each entry point is registered explicitly.

* `arck4_readings()` now requires the density's grid maximum to be INTERIOR before
  reporting a mode. For `k >= 1` with `h < 1` both terms of
  `(log q)'(u) = (h-1)/u - (k-1) h u^(h-1)/(1-u^h)` are negative, so the quantile
  density is strictly decreasing, the density is strictly increasing, and the
  argmax lands on the support endpoint. The routine previously returned that
  endpoint as a mode together with two readings computed from it -- finite,
  plausible-looking, and meaningless. Both readings are now `NaN` there, which is
  correct: neither is defined when the curve has no interior steepest point.
  Found while re-deriving the equivalence locus of the four-parameter kappa
  family, where the artefact had been read as a second branch of the locus.

# arcstat 0.1.0

* First release. The computation runs on a shared pure-C back-end that is
  also bound from Python, and the two fronts are checked against each other
  value by value.
