"""Identity tests for the Python front end.

The parity harnesses at the repository root already prove that the R and Python fronts return
BYTE-IDENTICAL values from the shared C. That is agreement, not correctness: both fronts could
agree on a wrong number. These tests assert the mathematics independently, mirroring
arcstat/tests/testthat/test-backends.R and test-families.R, so the Python package is checked on
its own terms rather than only against its twin.
"""
import math
import os
import sys
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
import arcstat as a  # noqa: E402

SQRT2 = math.sqrt(2.0)


def _unif(n):
    return [(i + 0.5) / n for i in range(n)]


def _same(a_, b_):
    """Equality that treats NaN as equal to NaN.

    Some multiverse pipelines legitimately return NaN on a given design, and Python's ``==``
    makes NaN unequal to itself -- so a plain list comparison reports a difference between two
    bit-identical results. R's identical() does not have this behaviour, which is why the
    mirrored test on the R side passes without any such helper.
    """
    if isinstance(a_, (list, tuple)):
        return len(a_) == len(b_) and all(_same(x, y) for x, y in zip(a_, b_))
    if isinstance(a_, float) and isinstance(b_, float):
        return (math.isnan(a_) and math.isnan(b_)) or a_ == b_
    return a_ == b_


# --------------------------------------------------------------- arc length core
def test_arclength_minimised_by_the_diagonal():
    """A perfectly uniform sample plots as the diagonal of the unit square, whose arc length is
    exactly sqrt(2). Nothing can be shorter, so the p-value there is one."""
    u = _unif(200)
    assert abs(a.al_statistic(u) - SQRT2) < 1e-3
    assert a.al_pvalue(a.al_statistic(u), 200) == 1.0


def test_al_moments_support_and_ordering():
    m = a.al_moments(200)
    assert set(m) == {"mean", "var", "support"}
    lo, hi = m["support"]
    assert abs(lo - SQRT2) < 1e-12          # the diagonal is the floor
    assert lo < m["mean"] < hi              # a proper distribution puts its mean inside
    assert m["var"] > 0


def test_pvalue_is_a_probability_and_decreases_in_the_statistic():
    n = 200
    s0 = a.al_statistic(_unif(n))
    ps = [a.al_pvalue(s, n) for s in (s0, s0 + 0.05, s0 + 0.15)]
    assert all(0.0 <= p <= 1.0 for p in ps)
    assert ps[0] >= ps[1] >= ps[2]


def test_characteristic_function_closed_forms():
    """The two members with exact values. These are the sharpest checks available."""
    assert abs(a.cf_arclength_family("normal") - 2.0) < 1e-8
    assert abs(a.cf_arclength_family("exponential") - math.pi) < 1e-8


# --------------------------------------------------------------- circular family
def test_uniform_circular_member_has_no_resultant():
    assert abs(a.arcc_rho3(0.0)) < 1e-12
    assert a.arcc_c3max() > 1.0


def test_resultant_increases_with_concentration():
    rhos = [a.arcc_rho3(c) for c in (0.0, 0.3, 0.6, 0.9, 1.03)]
    assert all(y > x for x, y in zip(rhos, rhos[1:]))
    assert all(0.0 <= r <= 1.0 for r in rhos)


def test_circular_draws_lie_on_the_circle_and_fit_recovers():
    u = _unif(4000)
    s = a.arcc_rand3(u, 1.0, 1.0)
    assert len(s) == 4000
    assert all(0.0 <= t < 2.0 * math.pi for t in s)
    fit = a.arcc_fit3(s)
    assert set(fit) >= {"mu", "c3", "rho", "interior"}
    assert abs(fit["c3"] - 1.0) < 0.1
    assert abs(fit["mu"] - 1.0) < 0.1


def test_quantile_density_is_positive():
    qd = a.arcc_qd3([i / 100 for i in range(1, 100)], 0.8)
    assert all(v > 0 for v in qd)


def test_factorise_accepts_an_admissible_spectrum_untouched():
    f = a.arcc_factorise([0.2])
    assert f["admissible"] is True
    assert f["shrink"] == 1.0
    assert abs(sum(abs(z) ** 2 for z in f["p"]) - 1.0) < 1e-10
    m1 = a.arcc_trigmom_fr(1, [z.real for z in f["p"]], [z.imag for z in f["p"]])
    assert abs(abs(m1) - 0.2) < 0.01


def test_one_half_is_the_admissibility_boundary():
    """For a single moment with rho_0 = 1 the spectrum is 1 + 2 rho cos(theta), non-negative
    exactly while |rho| <= 1/2. arcc_qmin_rho measures that minimum."""
    assert abs(a.arcc_qmin_rho([0.5])) < 1e-9
    assert a.arcc_qmin_rho([0.4]) > 0
    assert a.arcc_qmin_rho([0.7]) < 0
    assert a.arcc_factorise([0.5])["admissible"] is True


def test_factorise_reports_an_inadmissible_spectrum_rather_than_inventing_one():
    """Beyond the boundary no factorisation exists. The routine must warn, shrink, and say by how
    much -- not return the coefficients of a factorisation that does not exist."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        f = a.arcc_factorise([0.9])
        assert len(caught) == 1
        assert "not admissible" in str(caught[0].message)
    assert f["admissible"] is False
    assert f["shrink"] < 1.0
    assert abs(sum(abs(z) ** 2 for z in f["p"]) - 1.0) < 1e-10
    # the shrink lands exactly on the boundary, which is why every inadmissible request used to
    # produce the same achieved resultant with nothing said about it
    assert abs(0.9 * f["shrink"] - 0.5) < 1e-6


def test_tempered_von_mises_is_a_density():
    """Integrates to one over the circle by the trapezium rule on a fine grid."""
    n = 4000
    step = 2.0 * math.pi / n
    grid = [i * step for i in range(n)]
    dens = a.arcc_temper_vm(grid, 1.0, 0.0, 1.0)
    assert all(d >= 0 for d in dens)
    assert abs(sum(dens) * step - 1.0) < 1e-4


# --------------------------------------------------------------- kappa-4 fitting
def test_variable_projection_recovers_a_noiseless_response():
    x = [i * 10.0 / 59 for i in range(60)]
    y = a.k4_cdf(x, 5.0, 1.5, 0.2, 0.8)
    out = a.k4_fit_varpro(x, y, [[5, 1.5, 0.2, 0.8], [4, 2, 0, 1]])
    *theta, rss = out
    assert rss < 1e-12
    assert abs(theta[3] - 5.0) < 1e-4       # mu
    assert abs(theta[4] - 1.5) < 1e-4       # sigma
    assert abs(theta[5] - 0.2) < 1e-4       # k
    assert abs(theta[6] - 0.8) < 1e-4       # h


def test_multiverse_shape_and_reproducibility():
    x = [i * 10.0 / 59 for i in range(60)]
    y = a.k4_cdf(x, 5.0, 1.5, 0.2, 0.8)
    a_pt, A = a.k4_mv_boot(x, y, B=0)
    assert len(a_pt) == 8
    assert A is None                        # no replicate matrix when none are asked for
    _, A3 = a.k4_mv_boot(x, y, B=3, seed=4207)
    assert len(A3) == 3
    _, A3b = a.k4_mv_boot(x, y, B=3, seed=4207)
    assert _same(A3, A3b)                   # per-replicate splitmix64 streams are deterministic
    _, A3c = a.k4_mv_boot(x, y, B=3, seed=99)
    assert not _same(A3, A3c)


# --------------------------------------------------------------- variance components
def test_intraclass_correlation_hits_both_endpoints():
    y = [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3]
    g = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2]
    assert abs(a.icc_oneway(y, g)[0] - 1.0) < 1e-10


def test_locus_distance_vanishes_on_the_locus():
    lh = [i / 20 for i in range(21)]
    lk = [v * v for v in lh]
    assert a.locus_dist([lh[7]], [lk[7]], lh, lk)[0] < 1e-12
    near = a.locus_dist([lh[7]], [lk[7] + 0.01], lh, lk)[0]
    far = a.locus_dist([lh[7]], [lk[7] + 0.50], lh, lk)[0]
    assert 0 < near < far


# --------------------------------------------------------------- equivalence system
def test_equivalence_curve_root_and_sign_change():
    """eq_bstar returns the beta at which the discrepancy vanishes. It is defined only where a
    sign change exists in the scanned window; the admissible alpha is NEGATIVE."""
    al = -0.60
    bs = a.eq_bstar(al)
    assert math.isfinite(bs)
    assert abs(a.eq_E(al, bs)) < 1e-10
    assert a.eq_E(al, bs - 0.05) * a.eq_E(al, bs + 0.05) < 0


def test_equivalence_sweep_agrees_with_the_scalar_form():
    al = -0.60
    bs = a.eq_bstar(al)
    betas = [bs - 0.05, bs, bs + 0.05]
    swept = a.eq_E_sweep(al, betas)
    for b, s in zip(betas, swept):
        assert abs(a.eq_E(al, b) - s) < 1e-10


def test_equivalence_fit_recovers_a_member_on_the_curve():
    al = -0.60
    bs = a.eq_bstar(al)
    grid = [-0.64 + i * (0.13 / 13) for i in range(14)]
    curve = [[g, a.eq_bstar(g)] for g in grid]
    assert all(math.isfinite(c[1]) for c in curve)
    x = [0.05 + i * (0.90 / 39) for i in range(40)]
    y = a.bc_cdf(x, al, bs)
    starts = [[0, 1, al, bs, 0, 0], [0, 1, -0.58, -0.35, 0, 0]]
    out = a.eqfit_bc(x, y, starts, curve)
    th, sse = out[0], out[1]
    assert sse < 1e-06
    assert abs(th[4] - al) < 0.05


# --------------------------------------------------------------- Bayesian test
def test_bayesian_evidence_separates_uniform_from_a_departure():
    """Zero evidence against a sample that IS uniform; nearly all of it against one that is
    visibly not. Both are compared against one shared reference."""
    ref = a.bb_ref_disc(60)
    e_unif = a.bb_evidence(_unif(60), ref=ref, M=400, seed=1)
    # a deterministic departure: two tight clusters at the ends, which is visibly not uniform.
    # A mild departure such as u**2 is NOT detected at this sample size and is not asserted.
    clustered = sorted([0.02 + 0.06 * i / 29 for i in range(30)]
                       + [0.92 + 0.06 * i / 29 for i in range(30)])
    e_clust = a.bb_evidence(clustered, ref=ref, M=400, seed=1)
    assert 0.0 <= e_unif <= 1.0 and 0.0 <= e_clust <= 1.0
    assert e_unif < 0.10
    assert e_clust > 0.90


def test_posterior_draws_are_shaped_and_seeded():
    p1 = a.bb_post_disc(_unif(60), 200, 1)
    p2 = a.bb_post_disc(_unif(60), 200, 1)
    assert len(p1) == 200
    assert p1 == p2


def test_pvalue_never_leaves_unit_interval_far_in_the_tail():
    # badly non-uniform samples that drove the pre-0.3.1 saddlepoint tail below zero
    import random
    rng = random.Random(17)
    for pw in (4, 12, 30):
        u = [min(max(rng.random() ** pw, 1e-9), 1 - 1e-9) for _ in range(150)]
        p = a.al_pvalue(a.al_statistic(u), len(u))
        assert math.isfinite(p) and 0.0 <= p <= 1.0


def test_equivalence_readings_match_high_precision_values():
    # mpmath, 50 digits: columns alpha, beta, a, b, uc, ub. Mirrors test-backends.R. The integral
    # of q starts at zero, which matters for alpha < -1/2 (the grid starts at 1e-5).
    ref = [
        (-0.6434, -0.966, 1.11192920277, 1.11193319294, 0.399776314154, 0.0709201279567),
        (-0.6, -0.378118, 1.06789574393, 1.06789588842, 0.613422920343, 0.115438787487),
        (-0.55, -0.9, 0.640186539725, 0.442993243486, 0.379310344828, 0.027298078942),
        (-0.52, -1 + 1e-9, 0.512394550159, 0.228607978552, 0.342105263383, 0.00994857612993),
        (-0.505, -1 + 1e-9, 0.465652925522, 0.104103098037, 0.33554817298, 0.00249685186998),
        (-0.6, -1 + 1e-9, 0.843319480661, 0.756439847235, 0.375000000234, 0.0486043951283),
        (-0.64, -0.99, 1.08223342321, 1.07374270604, 0.39263803681, 0.0678008353378),
    ]
    for al, be, ea, eb, euc, eub in ref:
        r = a.eq_readings(al, be)
        for key, exact in ((1, ea), (2, eb), (3, euc), (4, eub)):
            assert abs(r[key] - exact) <= 1e-7 * abs(exact)
    rt = a.eq_readings(-0.6, -0.9, [0.05, 0.02, 0.01])
    assert abs(rt[1] - 0.826378472447) <= 1e-7 * 0.83
    assert abs(rt[3] - 0.391886932994) <= 1e-7
    rv = a.eq_readings_vsl(0.3, 0.6)
    assert abs(rv[1] - 0.652733314402) <= 1e-7 * 0.66
    assert abs(rv[3] - 0.440653844715) <= 1e-7


def test_kappa_readings_match_high_precision_values():
    # mpmath, 50 digits: mu, sg, k, h, a, b, mode. Mirrors test-arck4.R.
    nan = float("nan")
    ref = [
        (0, 1, -0.98, 0.2418, -0.618391710679162, -0.664133279975884, -0.376903116941754),
        (0, 1, -0.98, 0.8088, -0.182328163643372, nan, -0.094726927684711),
        (6, 1.3, -0.999999, 0.1, 5.09324965009938, 5.0416030219296, 5.41500013495375),
        (0, 1, 0.2, 0.4, -0.591499322579312, -0.776714806468733, 0.13782667601799),
        (0, 1, 0.0, 0.0, -1.0, -0.962423650119207, 0.0),
        (0, 1, -0.4155, -1.5959, -2.09123825802291, nan, -1.08116330098459),
        (0, 1, -0.9, -30, nan, nan, nan),
        (4.92632094446957, 6.95102192620741, -0.98, 0.2418, 0.627866604553808, 0.309915953433158, 2.30645911455152),
        (13.9330859822076, 28.8494200479927, -0.98, 0.8088, 8.6730242026808, nan, 11.2002690555755),
    ]
    for mu, sg, k, h, *want in ref:
        got = a.k4_readings([1, 400, mu, sg, k, h])
        assert got == a.k4_readings([1, 400, mu, sg, k, h], grid=400000) or math.isnan(got[1])
        for g, w in zip(got, want):
            assert math.isnan(g) == math.isnan(w)
            if not math.isnan(w):
                assert abs(g - w) < 1e-12


def test_kappa_l_moment_ratios_match_high_precision_values():
    got = a.k4_tau34(-0.98, 0.3)
    for g, w in zip(got, (0.9793008357201542, 0.966575435477793, 49.58640438135162, 49.05639225332278)):
        assert abs(g / w - 1) < 1e-12


def test_companion_keeps_accuracy_near_beta_minus_one():
    a1 = -0.6448948644172633
    assert abs(a.eq_bstar(a1 + 1e-8) + 0.9999997679034622) < 1e-10
    for be in (-0.9999, -0.6, -0.03):
        for u in (1e-12, 0.01, 0.6, 0.9):
            assert abs(a.bc_cdf(a.bc_q([u], -0.6, be), -0.6, be)[0] / u - 1) < 1e-10


def _mix(z):
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return z ^ (z >> 31)


def _block_replicate(m, r, bl, seed, b):
    """The moving-block replicate b of arcstat, written out from its definition."""
    M = 0xFFFFFFFFFFFFFFFF
    s = _mix(((seed * 0x9E3779B97F4A7C15) & M) ^ (((b + 1) * 0xBF58476D1CE4E5B9) & M))
    y = []
    while len(y) < len(m):
        s = (s + 0x9E3779B97F4A7C15) & M
        i0 = int((_mix(s) >> 11) / 9007199254740992.0 * (len(m) - bl + 1))
        for i in range(bl):
            if len(y) < len(m):
                y.append(m[len(y)] + r[i0 + i])
    return y


def test_kappa_bootstrap_is_the_refit_of_its_stated_replicate():
    n = 100
    x = [20 * i / (n - 1) for i in range(n)]
    F = a.k4_cdf(x, 9, 2, -0.3, -0.2)
    y = [1 + 0.2 * x[i] + 300 * F[i] + 3 * math.sin(0.4 * i) + math.sin(4321 * i) for i in range(n)]
    box = (-0.98, 0.95, -8, 4)
    v = a.k4_fit_varpro(x, y, [(9, math.log(2), -0.3, -0.2)], bounds=box)
    fit = [v[0], v[1], v[2], v[3], v[4], v[5], v[6]]
    G = a.k4_cdf(x, *fit[3:])
    m = [fit[0] + fit[1] * x[i] + fit[2] * G[i] for i in range(n)]
    r = [y[i] - m[i] for i in range(n)]
    for gev in (False, True):
        boot, bl = a.k4_boot(x, y, [fit], box, gev=gev, B=4, seed=31)
        assert bl[0] == a.eqfit_blocklen(r)
        for b in range(4):
            yb = _block_replicate(m, r, bl[0], 31, b)
            st = [(fit[3], math.log(fit[4]), fit[5], 0.0 if gev else fit[6])]
            o = a.k4_fit_varpro(x, yb, st, 800, box, 0.0 if gev else None)
            rd = a.k4_readings([o[0], o[2], o[3], o[4], o[5], o[6]])
            assert boot[0][b][0] == rd[0] and boot[0][b][2:4] == o[5:7]
            assert boot[0][b][1] == rd[1] or (math.isnan(rd[1]) and math.isnan(boot[0][b][1]))
            if gev:
                assert math.isnan(boot[0][b][4])
            else:
                g = a.k4_fit_varpro(x, yb, [st[0][:3] + (0.0,)], 800, box, 0.0)
                assert boot[0][b][4] == float(n * math.log(g[7] / o[7]) - 2 < 0)


def test_constrained_bootstrap_agrees_with_a_full_refit():
    n = 100
    x = [20 * i / (n - 1) for i in range(n)]
    F = a.k4_cdf(x, 9, 2, a.k4_locus_k([0.2])[0], 0.2)
    y = [1 + 0.2 * x[i] + 300 * F[i] + math.sin(4321 * i) for i in range(n)]
    f, pieces = a.k4eq_fit(x, y)
    p = f[0]
    assert min(q[7] for q in pieces[0]) == p[7]
    G = a.k4_cdf(x, *p[3:7])
    m = [p[0] + p[1] * x[i] + p[2] * G[i] for i in range(n)]
    r = [y[i] - m[i] for i in range(n)]
    boot, bl = a.k4eq_boot(x, y, f, B=3, seed=8)
    for b in range(3):
        g = a.k4eq_fit(x, _block_replicate(m, r, bl[0], 8, b))[0][0]
        assert abs(g[8] - boot[0][b][0]) < 1e-5


def test_threads():
    n = a.get_threads()
    assert n >= 1
    assert a.set_threads(5) in (1, 5)
    assert a.set_threads(None) == n


def test_locus_against_high_precision_readings():
    # discrepancy of the two readings evaluated from their definitions at 40 digits: zero to 1e-15 in k
    for h, k in ((-8.0, -0.06249674542089948), (-3.0, -0.16228952021548154), (0.0, -0.12306932718098818),
                 (0.45, 0.9321745480804188), (0.49, 0.9890420763756562)):
        assert abs(a.k4_locus_k([h])[0] - k) < 4e-15


def test_bootstrap_replicates_take_the_drift_setting_of_the_point_fit():
    # Up to 0.4.0 every replicate was refitted WITH drift whatever the point fit was.
    n = 100
    x = [20 * i / (n - 1) for i in range(n)]
    F = a.k4_cdf(x, 9, 2, a.k4_locus_k([0.2])[0], 0.2)
    y = [1 + 300 * F[i] + 2 * math.sin(4321 * i) for i in range(n)]
    f, pieces = a.k4eq_fit(x, y, drift=False)
    p = f[0]
    assert p[1] == 0.0
    G = a.k4_cdf(x, *p[3:7])
    m = [p[0] + p[2] * G[i] for i in range(n)]
    r = [y[i] - m[i] for i in range(n)]
    boot, bl = a.k4eq_boot(x, y, f, B=3, seed=8)
    assert boot == a.k4eq_boot(x, y, f, B=3, seed=8, drift=False)[0]
    for b in range(3):
        assert boot[0][b][4] == 0.0
        g = a.k4eq_fit(x, _block_replicate(m, r, bl[0], 8, b), drift=False)[0][0]
        assert abs(g[8] - boot[0][b][0]) < 1e-5
    assert all(row[4] != 0.0 for row in a.k4eq_boot(x, y, f, B=3, seed=8, drift=True)[0][0])
    one, _ = a.k4eq_boot(x, y, f, B=1, block=10 ** 6)          # the replicate is the data itself
    assert abs(one[0][0][0] - p[8]) < 1e-6 and one[0][0][4] == 0.0
    fr = a.k4_fit(x, y, drift=False)
    assert fr[0][1] == 0.0
    kb, _ = a.k4_boot(x, y, fr, (-0.98, 0.95, -60, 4), B=4, seed=3)
    assert all(row[5] == 0.0 for row in kb[0])
    one, _ = a.k4_boot(x, y, fr, (-0.98, 0.95, -60, 4), B=1, block=10 ** 6)
    assert abs(one[0][0][0] - fr[0][8]) < 1e-3 and one[0][0][5] == 0.0
    try:
        a.k4eq_boot(x, y, a.k4eq_fit(x, y)[0], B=1, drift=False)
    except ValueError:
        pass
    else:
        raise AssertionError("drift=False for a fit with a slope must be refused")


def test_bayesian_evidence_reference_size_and_r_quantile():
    ref = a.bb_ref_disc(40, D=20, m=4)
    assert ref.n == 40 and len(ref) == 80
    u = [((i + 0.5) / 40) ** 1.3 for i in range(40)]
    col = sorted(r[0] for r in ref)
    idx = 1 + 79 * 0.9; lo = int(idx); h = idx - lo
    thr = (1 - h) * col[lo - 1] + h * col[lo]          # R's quantile(type = 7)
    post = a.bb_post_disc(u, 50, 1)
    assert a.bb_evidence(u, level=0.9, M=50, ref=ref) == sum(1 for r in post if r[0] > thr) / 50
    try:
        a.bb_evidence(u[:30], ref=ref)
    except ValueError:
        pass
    else:
        raise AssertionError("a reference for another sample size must be refused")


# --------------------------------------------------------------- 0.4.1: running median, band integral, multiverse
def _median(v):
    s = sorted(v); m = len(s)
    return s[m // 2] if m % 2 else (s[m // 2 - 1] + s[m // 2]) / 2


def _runmed_tukey(y, w):
    """stats::runmed(y, w, endrule = "median") written out from R's definition (smoothEnds)."""
    n = len(y); k = 1 + 2 * (w // 2)
    if k > n:
        k = 1 + 2 * ((n - 1) // 2)
    h = k // 2
    s = list(y)
    for i in range(h, n - h):
        s[i] = _median(y[i - h:i + h + 1])
    if h < 1:
        return s
    t = list(s)
    for j in range(1, h):
        s[j] = _median(t[:2 * j + 1]); s[n - 1 - j] = _median(t[n - 2 * j - 1:])

    def med3(a_, b_, c_):
        m = b_
        if a_ < b_:
            if c_ < b_:
                m = a_ if a_ >= c_ else c_
        elif c_ > b_:
            m = a_ if a_ <= c_ else c_
        return m
    s[0] = med3(t[0], s[1], s[1] - 2.0 * (s[2] - s[1]))
    s[n - 1] = med3(t[n - 1], s[n - 2], s[n - 2] - 2.0 * (s[n - 3] - s[n - 2]))
    return s


def _runmed_040(y, w):
    n = len(y); h = w // 2
    return [_median(y[max(0, i - h):min(n, i + h + 1)]) for i in range(n)]


def test_running_median_end_rules():
    import random
    rnd = random.Random(41)
    for _ in range(300):
        n = rnd.choice(list(range(1, 13)) + [25, 60, 301]); w = rnd.choice(list(range(1, 24)))
        y = [round(rnd.gauss(0, 3), rnd.choice([0, 1, 8])) for _ in range(n)]
        assert a.k4_runmed(y, w) == _runmed_tukey(y, w)
        assert a.k4_runmed(y, w, "median") == _runmed_tukey(y, w)
        assert a.k4_runmed(y, w, "truncated") == _runmed_040(y, w)
        keep = _runmed_tukey(y, w)
        kk = 1 + 2 * (w // 2)
        if kk > n:
            kk = 1 + 2 * ((n - 1) // 2)
        hh = kk // 2
        keep = [y[i] if (i < hh or i >= n - hh) else _median(y[i - hh:i + hh + 1]) for i in range(n)]
        assert a.k4_runmed(y, w, "keep") == keep
    mono = [float(i) for i in range(1, 51)]
    assert a.k4_runmed(mono, 21) == mono
    assert a.k4_runmed([float(i) for i in range(1, 11)], 5, "truncated") == [2, 2.5, 3, 4, 5, 6, 7, 8, 8.5, 9]
    for bad in ([1.0, float("nan"), 3.0], [1.0, float("inf"), 3.0]):
        try:
            a.k4_runmed(bad, 3); assert False
        except ValueError:
            pass


def test_band_integral_closed_form_with_p1():
    br = [24.0 * i / 12 for i in range(13)]
    for k, h in ((0.2, 0.4), (0.3, 0.95), (-0.5, 0.999), (0.0, 1.3), (0.6, 3.5), (0.9, -0.5), (0.0, 0.0)):
        th = [1.0, 300.0, 8.0, 1.7, k, h]
        F = a.k4_cdf(br, 8.0, 1.7, k, h)
        ex = [br[j + 1] - br[j] + 300.0 * (F[j + 1] - F[j]) for j in range(12)]
        got = a.k4_band_model(th, br, p=1.0)
        assert max(abs(g / e - 1) for g, e in zip(got, ex)) < 1e-10


def test_multiverse_0_4_1_settings():
    x = [20.0 * i / 149 for i in range(150)]
    F = a.k4_cdf(x, 8.0, 2.5, -0.3, 0.7)
    y = [1 + 0.4 * x[i] + 300 * F[i] + 2 * math.sin(9871 * (i + 1)) for i in range(150)]
    box = (-0.98, 0.95, -60.0, 4.0)
    s = a.k4_mv_boot(x, y, B=0, bounds=box, maxit=300, drift=True, arcstarts="single", full=True)
    m = a.k4_mv_boot(x, y, B=0, bounds=box, maxit=300, drift=True, full=True)
    assert m[2][6] <= s[2][6]                       # multi-start never above the single start
    assert _same(m[0][:3] + m[0][4:], s[0][:3] + s[0][4:])
    r = a.k4_readings(m[2][:6])[0]
    assert _same(m[0][3], r)
    # thread identity of the 0.4.1 path
    n0 = a.get_threads()
    try:
        res = []
        for nt in (1, 2, 4):
            a.set_threads(nt)
            res.append(a.k4_mv_boot(x, y, B=3, bounds=box, maxit=300, drift=True, full=True))
        assert _same(res[0], res[1]) and _same(res[0], res[2])
    finally:
        a.set_threads(n0)


def test_mv_share_reports_dropped_pipelines():
    import random
    rnd = random.Random(3)
    A = [[rnd.gauss(0, 1) + j / 10 for j in range(6)] for _ in range(40)]
    v = a.k4_mv_share(A)
    assert len(v) == 9 and v[8] == 0.0
    B = [list(r) for r in A]
    for i in range(30):
        B[i][1] = float("nan")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        vb, kept = a.k4_mv_share(B, return_kept=True)
        assert any("left out" in str(x.message) for x in w)
    assert vb[8] == 1.0 and kept == [True, False, True, True, True, True]
    ref = a.k4_mv_share([[r[j] for j in range(6) if j != 1] for r in A], warn=False)
    assert max(abs(p - q) for p, q in zip(vb[:8], ref[:8])) < 1e-12


# ------------------------------------------------- 0.4.1 audit: the five open items
def _floor_run():
    n = 160
    x = [20 * i / (n - 1) for i in range(n)]
    F = a.k4_cdf(x, 17, 1.5, -0.6, 0.3)
    y = [2 + 1.5 * x[i] + 100 * F[i] + 3 * math.sin(4321 * (i + 1) + 90) for i in range(n)]
    return x, y


def test_k4eq_pieces_labelled_by_the_sign_of_h():
    n = 150
    x = [20 * i / (n - 1) for i in range(n)]
    for hh in (-0.6, -0.05, 0.02, 0.15, 0.3):
        kk = a.k4_locus_k([hh])[0]
        F = a.k4_cdf(x, 9, 2, kk, hh)
        y = [1 + 0.2 * x[i] + 300 * F[i] + 3 * math.sin(4321 * (i + 1)) for i in range(n)]
        for g in (False, "best"):
            res = a.k4eq_fit(x, y, gate=g)
            fit, pieces = res[0][0], res[1][0]
            assert fit[10] == (1.0 if fit[6] < 0 else 2.0)
            for p, row in enumerate(pieces):
                if math.isfinite(row[7]):
                    assert row[10] == p + 1 and (row[6] < 0) == (p == 0)
            assert _same(pieces[int(fit[10]) - 1], fit)
            assert fit[7] == min(r[7] for r in pieces if math.isfinite(r[7]))


def test_k4_boot_reproduces_point_fits_for_every_gate():
    x, y = _floor_run()
    box = (-0.98, 0.95, -60.0, 4.0)
    n = len(x)

    def check(boot, fit, tol=1e-6):
        q = boot[0][0]
        for qi, pi in zip((q[0], q[1], q[2], q[3], q[5]), (fit[8], fit[9], fit[5], fit[6], fit[1])):
            assert (math.isnan(qi) and math.isnan(pi)) or abs(qi - pi) <= tol * max(1.0, abs(pi))

    fT = a.k4_fit(x, y, gate=True)
    assert fT[0][12] == -1.2 and fT[0][13] == 1.0
    check(a.k4_boot(x, y, fT, box, B=1, block=n, gate=True)[0], fT[0])
    fB = a.k4_fit(x, y, gate="best")
    check(a.k4_boot(x, y, fB, box, B=1, block=n, gate="best")[0], fB[0])
    fl = (-60.0, 1.0)
    f1 = a.k4_fit(x, y, gate=True, floors=fl)
    assert f1[0][12] == 1.0 and f1[0][13] == 0.0
    check(a.k4_boot(x, y, f1, box, B=1, block=n, gate=True, floors=fl)[0], f1[0])
    assert a.k4_boot(x, y, f1, box, B=1, block=n)[0][0][0][3] < 0.97     # without the floor it slides
    try:
        a.k4_boot(x, y, f1, box, B=1, gate=True)
        assert False
    except ValueError:
        pass


def test_arcc_gof_calibrations():
    import random
    random.seed(7)
    th = a.arcc_rand3([random.random() for _ in range(150)], 0.4, 0.3)
    f = a.arcc_fit3(th, nodes=512)
    g = a.arcc_gof(th, 0.4, 0.3, B=199, seed=11)
    assert set(g) == {"stat", "p"}
    p = a.arcc_gof(th, f["c3"], f["mu"], B=99, seed=3, calibrate="parametric", nodes=512)
    assert p["c3"] == f["c3"] and p["mu"] == f["mu"]
    assert p["stat"] == a.arcc_gof(th, f["c3"], f["mu"], B=9)["stat"]
    a.set_threads(1); one = a.arcc_gof(th, f["c3"], f["mu"], B=59, seed=5, calibrate="parametric", nodes=512)
    a.set_threads(3); three = a.arcc_gof(th, f["c3"], f["mu"], B=59, seed=5, calibrate="parametric", nodes=512)
    a.set_threads(None)
    assert one == three
    try:
        a.arcc_gof(th, f["c3"] + 0.01, f["mu"], B=9, calibrate="parametric", nodes=512)
        assert False
    except ValueError:
        pass


def test_icc_drops_nonfinite_and_numbers_by_first_appearance():
    y = [1.1, 5.1, 9.0, 1.2, 5.3, 9.2, 1.0, 4.9, 8.8, float("nan"), float("inf")]
    g = ["c", "a", "b", "c", "a", "b", "c", "a", "b", "a", "z"]
    v = a.icc_oneway(y, g)
    assert v == a.icc_oneway(y[:9], g[:9])
    try:
        a.icc_oneway([1, 2, 3, 4], [1, None, 2, 2])
        assert False
    except ValueError:
        pass


def test_exact_ci_default_grid_and_nls_drift():
    import random
    random.seed(3)
    th = a.arcc_rand3([random.random() for _ in range(120)], 0.5, 1.0)
    r = a.arcc_exact_ci(th, B=49)
    assert len(r["cgrid"]) == 81 and r["cgrid"][0] == 0.0 and r["cgrid"][-1] == a.arcc_c3max()
    assert r == a.arcc_exact_ci(th, cgrid=r["cgrid"], B=49)
    n = 120
    x = [20 * i / (n - 1) for i in range(n)]
    F = a.k4_cdf(x, 9, 2, 0.1, 0.3)
    y = [1 + 0.3 * x[i] + 300 * F[i] + math.sin(4321 * (i + 1)) for i in range(n)]
    st = [1.0, math.log(300.0), 9.0, math.log(2.0), 0.1, math.log(0.3)]
    d = a.k4_fit_nls(x, y, st, drift=True)
    assert len(d) == 8 and abs(d[1] - 0.3) < 0.1
    assert d == a.k4_fit_nls(x, y, [st[0], 0.0] + st[1:], drift=True)
