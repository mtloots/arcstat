"""arcstat: Python (ctypes) binding to the shared arc-length C back-end. Pure standard library.

The same C sources back the R package 'arcstat'; parity harnesses in the repository require every
exported quantity to agree byte for byte between the two front ends.

LOADING, and why it has two paths. An INSTALLED package carries a library that pip built at
install time from setup.py -- no compiler is needed here and nothing is written to disk. A
SOURCE CHECKOUT has the .c files but no built library, so it is compiled on demand into a cache
directory to keep the edit-a-C-file-and-re-import development loop working. The previous version
compiled on every fresh import AND wrote into its own site-packages directory, which fails on
read-only installs and needs a compiler at import rather than install.
"""
import ctypes as _ct
import glob as _glob
import os as _os
import sys as _sys
import warnings as _warnings

_here = _os.path.dirname(_os.path.abspath(__file__))

def _find_built():
    """A library placed beside this file by pip at install time."""
    pats = ("_libarcstat*.so", "_libarcstat*.dylib", "_libarcstat*.pyd", "_libarcstat*.dll")
    for pat in pats:
        hits = sorted(_glob.glob(_os.path.join(_here, pat)))
        if hits:
            return hits[0]
    return None

def _cache_dir():
    """Somewhere writable, preferring the package directory only if it actually is."""
    if _os.access(_here, _os.W_OK):
        return _here
    base = _os.environ.get("XDG_CACHE_HOME") or _os.path.join(_os.path.expanduser("~"), ".cache")
    d = _os.path.join(base, "arcstat")
    _os.makedirs(d, exist_ok=True)
    return d

def _compile_from_source():
    """Development fallback: build the bundled sources. Never reached in an installed package."""
    import subprocess as _sp
    srcs = sorted(f for f in _glob.glob(_os.path.join(_here, "*.c"))
                  if _os.path.basename(f) != "init.c")
    if not srcs:
        return None
    ext = "dll" if _sys.platform == "win32" else ("dylib" if _sys.platform == "darwin" else "so")
    out = _os.path.join(_cache_dir(), "libarcstat." + ext)
    cc = _os.environ.get("CC") or "cc"
    base = [cc, "-O2", "-fPIC", "-shared", "-I", _here] + srcs + ["-lm", "-o", out]
    # with OpenMP where the compiler has it, so that the thread setting does something; the results
    # are the same either way
    if _sys.platform == "darwin":
        omp = []
        for d in ("/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"):
            if _os.path.isdir(d):
                omp = ["-Xpreprocessor", "-fopenmp", "-I" + d + "/include", "-L" + d + "/lib", "-lomp"]
                break
    else:
        omp = ["-fopenmp"]
    try:
        if omp and _sp.call(base + omp, stdout=_sp.DEVNULL, stderr=_sp.DEVNULL) == 0:
            return out
        _sp.check_call(base)
    except (OSError, _sp.CalledProcessError) as exc:
        raise ImportError(
            "arcstat could not build its C back-end from the bundled sources (%s). "
            "In an installed copy this should never happen -- pip builds the library at install "
            "time. In a source checkout, a C compiler is required; set CC if it is not 'cc'." % exc
        )
    return out

_libpath = _find_built()
if _libpath is None:
    _cached = _os.path.join(_cache_dir(), "libarcstat." +
                            ("dll" if _sys.platform == "win32" else
                             "dylib" if _sys.platform == "darwin" else "so"))
    _libpath = _cached if _os.path.exists(_cached) else _compile_from_source()
if _libpath is None:
    raise ImportError("arcstat: no compiled back-end and no C sources to build one from.")

_lib = _ct.CDLL(_libpath)
_dp, _ip = _ct.POINTER(_ct.c_double), _ct.POINTER(_ct.c_int)
_lib.al_statistic.argtypes = [_ip, _dp, _dp]
_lib.al_pvalue.argtypes = [_dp, _ip, _dp]
_lib.al_moments.argtypes = [_ip, _dp]
_lib.arcq_qd.argtypes = [_dp, _ip, _dp, _ip, _dp, _dp]
_lib.arcq_arclength.argtypes = [_dp, _ip, _dp, _ip, _dp]
_lib.al_band_model.argtypes = [_dp, _dp, _dp, _ip, _dp]
_lib.al_band_model_star.argtypes = [_dp, _dp, _dp, _ip, _dp]
_lib.al_band_sample.argtypes = [_dp, _ip, _dp, _dp, _dp]
_lib.al_scale.argtypes = [_dp, _ip, _dp, _dp, _dp]
_lib.al_scale_raw.argtypes = [_dp, _ip, _dp, _dp, _dp]
_lib.sample_lmoments_c.argtypes = [_dp, _ip, _ip, _dp]
_lib.arcq_fit_cf_c.argtypes = [_dp, _ip, _dp]
_lib.bb_post.argtypes = [_ip, _dp, _ip, _ip, _dp]
_lib.bb_ref.argtypes = [_ip, _ip, _ip, _ip, _dp]
_lib.cf_arclength_emp.argtypes = [_dp, _ip, _dp, _ip, _dp]
_lib.arcc_c3max.argtypes = [_dp]
_lib.arcc_qd3.argtypes = [_dp, _ip, _dp, _dp]
_lib.arcc_Q3.argtypes = [_dp, _ip, _dp, _dp]
_lib.arcc_dens3.argtypes = [_dp, _ip, _dp, _dp, _dp]
_lib.arcc_trigmom3.argtypes = [_ip, _dp, _dp, _ip, _dp]
_lib.arcc_gof.argtypes = [_dp, _ip, _dp, _dp, _ip, _ip, _dp]
_lib.arcc_gof_pb.argtypes = [_dp, _ip, _ip, _ip, _ip, _dp]
def arcc_gof(theta, c3, mu, B=999, seed=4207, calibrate="fixed", nodes=4096):
    """Goodness of fit of a circular arc-length member (c3, mu): the arc-length spacings statistic of
    the probability-integral transform through the member; see the R function of the same name.
    calibrate="fixed" refers it to its law under uniform data, which is exact in level for any n and B
    when the member is fixed in advance, and NOT exact for a member fitted to the same data (it can err
    either way: estimation makes it conservative, a fitted c3 of the wrong sign makes it liberal).
    calibrate="parametric" is for the member fitted by arcc_fit3(theta, nodes) (which (c3, mu) must be; it
    is recomputed and checked): each reference sample is drawn from the fitted member and fitted again,
    the parametric bootstrap; not exact either, and in simulation never above the nominal level. Returns {"stat", "p"}, with
    "parametric" also "c3" and "mu". Same bytes as R."""
    import math
    if calibrate not in ("fixed", "parametric"):
        raise ValueError("calibrate must be 'fixed' or 'parametric'")
    if len(theta) < 2 or B < 1 or not all(math.isfinite(float(v)) for v in theta):
        raise ValueError("arcc_gof: at least two finite angles, B >= 1")
    if calibrate == "fixed":
        out = (_ct.c_double * 2)()
        _lib.arcc_gof(_vec(theta), _i(len(theta)), _d1(c3), _d1(mu), _i(B), _i(seed), out)
        return {"stat": out[0], "p": out[1]}
    out = (_ct.c_double * 4)()
    _lib.arcc_gof_pb(_vec(theta), _i(len(theta)), _i(B), _i(seed), _i(nodes), out)
    # all.equal of R with tolerance 1e-10: mean relative difference
    tgt, cur = [float(c3), float(mu)], [out[2], out[3]]
    sa = sum(abs(t) for t in tgt)
    dif = sum(abs(t - c) for t, c in zip(tgt, cur))
    if not (math.isfinite(dif) and (dif / sa if sa > 0 else dif) <= 1e-10):
        raise ValueError('calibrate="parametric" needs (c3, mu) = arcc_fit3(theta, nodes) for these theta and nodes')
    return {"stat": out[0], "p": out[1], "c3": out[2], "mu": out[3]}

_lib.arcc_exact_ci.argtypes = [_dp, _ip, _ip, _ip, _dp, _ip, _ip, _ip, _dp, _dp]
def _seq_len_out(a, b, n):
    """R's seq(a, b, length.out = n), to the last bit: both ends exact, a + i (b - a)/(n - 1) between"""
    if n == 1:
        return [float(a)]
    if n == 2:
        return [float(a), float(b)]
    if a == b:
        return [float(a)] * n
    n1 = n - 1
    by = (b - a) / n1
    return [float(a)] + [a + i * by for i in range(1, n1)] + [float(b)]

def arcc_exact_ci(theta, cgrid=None, B=999, stat=0, group=0, level=0.10, seed=4207):
    """Exact confidence interval for |c3| of the wrapped order-three family, by inverting a Monte
    Carlo test on a rotation-invariant statistic. Level exact for any n and any B; the rotation is
    removed by invariance. cgrid None is the grid of the R front, 81 points from 0 to arcc_c3max().
    Returns lower, upper, stat, pcurve, cgrid and excludes_uniform, as the R front. Same bytes as R."""
    if cgrid is None:
        cgrid = _seq_len_out(0.0, arcc_c3max(), 81)
    cgrid = [float(v) for v in cgrid]
    ng = len(cgrid)
    out = (_ct.c_double * (3 + ng))()
    _lib.arcc_exact_ci(_vec(theta), _i(len(theta)), _i(B), _i(seed), _vec(cgrid), _i(ng),
                       _i(stat), _i(group), _d1(level), out)
    o = list(out)
    return {"lower": o[0], "upper": o[1], "stat": o[2], "pcurve": o[3:3+ng], "cgrid": cgrid,
            "excludes_uniform": (o[0] == o[0]) and o[0] > 0}

_lib.arcc_rand3.argtypes = [_dp, _ip, _dp, _dp, _dp]
_lib.arcc_fit3.argtypes = [_dp, _ip, _ip, _dp]
_lib.arcc_qd_fr.argtypes = [_dp, _ip, _dp, _dp, _ip, _dp]
_lib.arcc_trigmom_fr.argtypes = [_ip, _dp, _dp, _ip, _dp, _ip, _dp]
_lib.arcc_Q_fr.argtypes = [_dp, _ip, _dp, _dp, _ip, _ip, _dp]
_lib.arcc_dens_fr.argtypes = [_dp, _ip, _dp, _dp, _ip, _dp, _ip, _dp]
_lib.arcc_rand_fr.argtypes = [_dp, _ip, _dp, _dp, _ip, _dp, _ip, _dp]
_lib.arcc_lmom.argtypes = [_dp, _ip, _ip, _dp]
_lib.arcc_rho_from_lmom.argtypes = [_dp, _dp, _ip, _dp]
_lib.arcc_qmin_rho.argtypes = [_dp, _dp, _ip, _ip, _dp]
_lib.arcc_admiss.argtypes = [_dp, _dp, _ip, _dp, _ip, _dp]
_lib.arcc_factorise.argtypes = [_dp, _dp, _ip, _dp]
_lib.arcc_fit_fr.argtypes = [_dp, _ip, _ip, _dp, _ip, _dp]
_lib.arcc_temper_vm.argtypes = [_dp, _ip, _dp, _dp, _dp, _ip, _dp]
_lib.arcc_temper_vm_trigmom.argtypes = [_ip, _dp, _dp, _dp, _ip, _dp]

def _d(seq):
    a = (_ct.c_double * max(len(seq), 1))()
    for i, v in enumerate(seq): a[i] = v
    return a
def _i2(seq):
    a = (_ct.c_int * len(seq))()
    a[:] = [int(v) for v in seq]
    return a

def _i(v): a = (_ct.c_int * 1)(); a[0] = v; return a
def _iv(v): a = (_ct.c_int * len(v))(); a[:] = [int(t) for t in v]; return a
def _d1(v): a = (_ct.c_double * 1)(); a[0] = v; return a

# ---- goodness of fit ----
def al_statistic(u):
    """Arc-length goodness-of-fit statistic (C back-end)"""
    out = _d1(0.0); _lib.al_statistic(_i(len(u)), _d(u), out); return out[0]
def al_pvalue(s, n):
    """Saddlepoint right-tail probability of the arc-length statistic (C back-end)"""
    out = _d1(0.0); _lib.al_pvalue(_d1(s), _i(n), out); return out[0]
def al_moments(n):
    """Exact mean, variance and support of the arc-length statistic (C back-end)"""
    out = (_ct.c_double * 4)(); _lib.al_moments(_i(n), out)
    return {"mean": out[0], "var": out[1], "support": (out[2], out[3])}

# ---- distributions ----
def arcq_qd(u, coef=(), sigma=1.0):
    """Quantile density of the arcq family. Binding to the C routine arcq_qd."""
    n = len(u); out = (_ct.c_double * n)()
    _lib.arcq_qd(_d(u), _i(n), _d(coef), _i(len(coef)), _d1(sigma), out); return list(out)
def arcq_arclength(coef=(), sigma=1.0, nodes=24):
    """Arc length of the quantile function of the arcq family, by Gauss-Legendre quadrature.
    A shape functional: shifting the distribution cannot change it. Binding to the C routine
    arcq_arclength; the R front calls this arclength()."""
    out = _d1(0.0); _lib.arcq_arclength(_d(coef), _i(len(coef)), _d1(sigma), _i(nodes), out); return out[0]
def sample_lmoments(x, nmom=4):
    """Sample L-moments of data"""
    out = (_ct.c_double * nmom)(); _lib.sample_lmoments_c(_d(x), _i(len(x)), _i(nmom), out); return list(out)


def fit_arcq_cf(x):
    """Closed-form order-two L-moment fit of the arcq family.

    The family's L-moments are an exact linear function of its shape coefficients, so matching
    inverts explicitly and no numerical search is involved.  The inversion is derived on the
    admissible set only, so the last return value flags whether the estimate stayed inside it.
    Returns (c1, c2, mu, sigma, admissible).
    """
    out = (_ct.c_double * 5)()
    _lib.arcq_fit_cf_c(_d(x), _i(len(x)), out)
    return out[0], out[1], out[2], out[3], out[4] > 0.5

# ---- Bayesian test ----
def bb_post_disc(u, M, seed=1):
    """Bayesian-bootstrap posterior arc-length discrepancies"""
    u = sorted(u); out = (_ct.c_double * (2 * M))()
    _lib.bb_post(_i(len(u)), _d(u), _i(M), _i(seed), out)
    return [(out[2 * i], out[2 * i + 1]) for i in range(M)]
class _BBRef(list):
    """A reference of bb_ref_disc: a list of (arc, ks) pairs that remembers its sample size n."""
    n = None
def bb_ref_disc(n, D=300, m=16, seed=7):
    """Null reference distribution of the arc-length discrepancy, for samples of size n"""
    out = (_ct.c_double * (2 * D * m))(); _lib.bb_ref(_i(n), _i(D), _i(m), _i(seed), out)
    ref = _BBRef((out[2 * i], out[2 * i + 1]) for i in range(D * m)); ref.n = int(n)
    return ref
def bb_evidence(u, which="arc", level=0.95, M=1500, ref=None, seed=1):
    """Bayesian arc-length goodness-of-fit evidence. ref must be a reference for len(u) (one of
    another size is refused); the threshold is the level quantile of the reference by linear
    interpolation between order statistics, as R's quantile() (type 7)."""
    j = 0 if which == "arc" else 1
    if ref is None: ref = bb_ref_disc(len(u))
    if getattr(ref, "n", None) is not None and ref.n != len(u):
        raise ValueError("ref was computed for samples of size %d, not %d" % (ref.n, len(u)))
    col = sorted(r[j] for r in ref)
    idx = 1 + max(len(col) - 1, 0) * level; lo = int(_math.floor(idx)); h = idx - lo   # as R, type 7
    thr = col[lo - 1]
    if h > 0 and col[min(lo, len(col) - 1)] != thr:
        thr = (1 - h) * thr + h * col[lo]
    return sum(1 for r in bb_post_disc(u, M, seed) if r[j] > thr) / M

# ---- characteristic-function arc length ----
import math as _math
def cf_arclength(x, T=6.0, ngrid=1200):
    """Windowed arc length of the empirical characteristic function of a sample (standardised
    internally, so scale free). A symmetric law tends to two; asymmetry adds length."""
    xf = [float(v) for v in x if v == v and abs(v) != _math.inf]
    out = _d1(0.0)
    _lib.cf_arclength_emp(_d(xf), _i(len(xf)), _d1(float(T)), _i(int(ngrid)), out)
    return out[0]

def cf_arclength_family(family="exponential", k=1.0, delta=0.0, alpha=1.5, beta=0.0, lam=1.0):
    """Closed-form total arc length of the characteristic-function curve for a named family:
    'exponential', 'gamma' (shape k), 'normal' (drift ratio delta), 'cauchy' (delta),
    'skewstable' (alpha, beta), 'poisson' (rate lam, per period). Scale free; a symmetric monotone
    law carries two. The normal and Poisson forms use modified Bessel functions."""
    from math import pi, sqrt, exp, tan, gamma
    def _besselI0(z):
        s, term, k2 = 1.0, 1.0, 0
        while True:
            k2 += 1; term *= (z / 2) ** 2 / (k2 * k2)
            s += term
            if term < 1e-16 * s: break
        return s
    def _besselK01(z):
        # K0, K1 by numerical integration of the standard integral representations
        n = 2000; hi = 40.0 / max(z, 0.1); h = hi / n
        k0 = k1 = 0.0
        for i in range(n + 1):
            t = i * h; w = 0.5 if (i == 0 or i == n) else 1.0
            k0 += w * exp(-z * _math.cosh(t)) * h
            k1 += w * exp(-z * _math.cosh(t)) * _math.cosh(t) * h
        return k0, k1
    if family == "exponential": return pi
    if family == "gamma": return 2 * sqrt(pi) * gamma(k / 2 + 1) / gamma((k + 1) / 2)
    if family == "normal":
        x = delta * delta / 4
        if x == 0: return 2.0
        k0, k1 = _besselK01(x); return 2 * x * exp(x) * (k0 + k1)
    if family == "cauchy": return 2 * sqrt(1 + delta * delta)
    if family == "skewstable": return 2 * sqrt(1 + (beta * tan(pi * alpha / 2)) ** 2)
    if family == "poisson": return 2 * pi * lam * exp(-lam) * _besselI0(lam)
    raise ValueError("unknown family")


def al_band_model(sigma, a=0.05, b=0.95, nodes=400):
    """Band arc length of the normal reference curve."""
    out = _d1(0.0); _lib.al_band_model(_d1(sigma), _d1(a), _d1(b), _i(nodes), out); return out[0]

def al_band_sample(x, a=0.05, b=0.95):
    """Sample band arc length of the empirical distribution curve."""
    out = _d1(0.0); _lib.al_band_sample(_d(x), _i(len(x)), _d1(a), _d1(b), out); return out[0]

def al_band_model_star(sigma, a=0.05, b=0.95, nodes=400):
    """Spacing-corrected band arc length S*(sigma) = E S(sigma E), E ~ Exp(1).

    The sample band arc length does not converge to al_band_model. Order statistics inside the band
    are spaced like Q'(u)E/n with E standard exponential, so the polygonal sum converges to S*
    instead, which differs from S by a constant factor that does not vanish with the sample size.
    This is the functional al_scale matches.
    """
    out = _d1(0.0); _lib.al_band_model_star(_d1(sigma), _d1(a), _d1(b), _i(nodes), out); return out[0]

def al_scale(x, a=0.05, b=0.95):
    """Scale by arc-length band matching, in the scale-equivariant standardised form.

    Matches the sample band length to al_band_model_star, which makes the estimator consistent.
    Matching to al_band_model instead is inconsistent, biased high by a constant factor of about
    five per cent at the standard normal on the default band; al_scale_raw retains that form.
    """
    out = _d1(0.0); _lib.al_scale(_d(x), _i(len(x)), _d1(a), _d1(b), out); return out[0]

def al_scale_raw(x, a=0.05, b=0.95):
    """The uncorrected band-matching scale estimator. INCONSISTENT; see al_scale."""
    out = _d1(0.0); _lib.al_scale_raw(_d(x), _i(len(x)), _d1(a), _d1(b), out); return out[0]


# ---- circular (wrapped) arc-length family ----
# The linear family has Q(0)=0 and Q(1)=1 identically, so theta = 2 pi Q(U) covers the circle exactly
# once: the wrapping series has one term. Order three is the first smooth non-uniform member.
def arcc_c3max():
    """Largest admissible shape parameter of the smooth circular family"""
    out = _d1(0.0); _lib.arcc_c3max(out); return out[0]

def arcc_qd3(u, c3):
    """The smooth circular arc-length family. Binding to the C routine arcc_qd3; the R front
    calls this qd_arccirc()."""
    n = len(u); out = (_ct.c_double * max(n,1))()
    _lib.arcc_qd3(_d(u), _i(n), _d1(c3), out); return list(out)[:n]

def arcc_Q3(u, c3):
    """The smooth circular arc-length family. Binding to the C routine arcc_Q3; the R front
    calls this Q_arccirc()."""
    n = len(u); out = (_ct.c_double * max(n,1))()
    _lib.arcc_Q3(_d(u), _i(n), _d1(c3), out); return list(out)[:n]

def arcc_dens3(theta, c3, mu=0.0):
    """The smooth circular arc-length family. Binding to the C routine arcc_dens3; the R front
    calls this darccirc()."""
    n = len(theta); out = (_ct.c_double * max(n,1))()
    _lib.arcc_dens3(_d(theta), _i(n), _d1(c3), _d1(mu), out); return list(out)[:n]

def arcc_trigmom3(p, c3, mu=0.0, nodes=4096):
    """The smooth circular arc-length family. Binding to the C routine arcc_trigmom3; the R
    front calls this trigmom_arccirc()."""
    out = (_ct.c_double * 2)()
    _lib.arcc_trigmom3(_i(p), _d1(c3), _d1(mu), _i(nodes), out)
    return complex(out[0], out[1])

def arcc_rho3(c3, mu=0.0, nodes=4096):
    """Mean resultant length of the circular arc-length family, the modulus of its first
    trigonometric moment."""
    return abs(arcc_trigmom3(1, c3, mu, nodes))

def arcc_rand3(unif, c3, mu=0.0):
    """The smooth circular arc-length family. Binding to the C routine arcc_rand3; the R front
    calls this rarccirc()."""
    n = len(unif); out = (_ct.c_double * max(n,1))()
    _lib.arcc_rand3(_d(unif), _i(n), _d1(c3), _d1(mu), out); return list(out)[:n]

def arcc_fit3(theta, nodes=4096):
    """Method-of-moments fit of the smooth circular arc-length family. Binding to the C routine
    arcc_fit3; the R front calls this fit_arccirc()."""
    out = (_ct.c_double * 4)()
    _lib.arcc_fit3(_d(theta), _i(len(theta)), _i(nodes), out)
    return {"mu": out[0], "c3": out[1], "rho": out[2], "interior": out[3] == 1.0}

def arcc_qd_fr(u, pre, pim):
    """Fejer-Riesz form of the circular arc-length family. Binding to the C routine arcc_qd_fr;
    the R front calls this qd_arccirc_fr()."""
    n = len(u); out = (_ct.c_double * max(n,1))()
    _lib.arcc_qd_fr(_d(u), _i(n), _d(pre), _d(pim), _i(len(pre)), out); return list(out)[:n]

def arcc_trigmom_fr(p, pre, pim, mu=0.0, nodes=4096):
    """Fejer-Riesz form of the circular arc-length family. Binding to the C routine
    arcc_trigmom_fr; the R front calls this trigmom_arccirc_fr()."""
    out = (_ct.c_double * 2)()
    _lib.arcc_trigmom_fr(_i(p), _d(pre), _d(pim), _i(len(pre)), _d1(mu), _i(nodes), out)
    return complex(out[0], out[1])


def arcc_Q_fr(u, pre, pim, nodes=4096):
    """Fejer-Riesz form of the circular arc-length family. Binding to the C routine arcc_Q_fr;
    the R front calls this Q_arccirc_fr()."""
    n = len(u); out = (_ct.c_double * max(n,1))()
    _lib.arcc_Q_fr(_d(u), _i(n), _d(pre), _d(pim), _i(len(pre)), _i(nodes), out); return list(out)[:n]

def arcc_dens_fr(theta, pre, pim, mu=0.0, nodes=4096):
    """Fejer-Riesz form of the circular arc-length family. Binding to the C routine
    arcc_dens_fr; the R front calls this darccirc_fr()."""
    n = len(theta); out = (_ct.c_double * max(n,1))()
    _lib.arcc_dens_fr(_d(theta), _i(n), _d(pre), _d(pim), _i(len(pre)), _d1(mu), _i(nodes), out)
    return list(out)[:n]

def arcc_rand_fr(unif, pre, pim, mu=0.0, nodes=4096):
    """Fejer-Riesz form of the circular arc-length family. Binding to the C routine
    arcc_rand_fr; the R front calls this rarccirc_fr()."""
    n = len(unif); out = (_ct.c_double * max(n,1))()
    _lib.arcc_rand_fr(_d(unif), _i(n), _d(pre), _d(pim), _i(len(pre)), _d1(mu), _i(nodes), out)
    return list(out)[:n]

def arcc_lmom(x, nm):
    """Circular L-moments. Binding to the C routine arcc_lmom; the R front calls this
    lmom_circ()."""
    out = (_ct.c_double * (2*nm))()
    _lib.arcc_lmom(_d(x), _i(len(x)), _i(nm), out)
    return [complex(out[2*m], out[2*m+1]) for m in range(nm)]

def arcc_rho_from_lmom(ell):
    """Circular L-moments. Binding to the C routine arcc_rho_from_lmom; the R front calls this
    rho_from_lmom()."""
    nm = len(ell); out = (_ct.c_double * (2*nm))()
    _lib.arcc_rho_from_lmom(_d([e.real for e in ell]), _d([e.imag for e in ell]), _i(nm), out)
    return [complex(out[2*m], out[2*m+1]) for m in range(nm)]

def arcc_qmin_rho(rho, nodes=4096):
    """Circular L-moments. Binding to the C routine arcc_qmin_rho; the R front calls this
    qmin_rho()."""
    out = _d1(0.0)
    _lib.arcc_qmin_rho(_d([r.real for r in rho]), _d([r.imag for r in rho]), _i(len(rho)),
                       _i(nodes), out)
    return out[0]

def arcc_admiss(rho, margin=0.0, nodes=4096):
    """Circular L-moments. Binding to the C routine arcc_admiss; the R front calls this
    admiss_rho()."""
    nm = len(rho); out = (_ct.c_double * (2*nm+1))()
    _lib.arcc_admiss(_d([r.real for r in rho]), _d([r.imag for r in rho]), _i(nm),
                     _d1(margin), _i(nodes), out)
    return [complex(out[2*m], out[2*m+1]) for m in range(nm)], out[2*nm]

def arcc_factorise(rho, margin=0.0, nodes=4096):
    """Fejer-Riesz spectral factorisation. The R front calls this factorise_rho().

    A factorisation exists only where the implied quantile density is non-negative, which
    arcc_qmin_rho measures; for a single moment with rho_0 = 1 that reduces to |rho| <= 1/2.
    Asked for an inadmissible spectrum this used to run the root finder anyway and return the
    coefficients of a factorisation that does not exist, silently and at any modulus. It now does
    what the fitting path in the C back end has always done: shrink towards the circular uniform
    until the spectrum is admissible, and REPORT that it did.

    Returns {"p": coefficients, "shrink": factor applied (1.0 if none), "admissible": whether the
    spectrum AS SUPPLIED was admissible}, mirroring the R front's list.
    """
    admissible = arcc_qmin_rho(rho, nodes) >= 0.0
    shrink = 1.0
    if not admissible:
        rho, shrink = arcc_admiss(rho, margin, nodes)
        _warnings.warn(
            "spectrum is not admissible: no Fejer-Riesz factorisation exists for it, so it was "
            "shrunk towards the circular uniform by a factor of %.6g. The returned coefficients "
            "describe the SHRUNKEN spectrum, not the one supplied." % shrink,
            RuntimeWarning, stacklevel=2)
    nm = len(rho); out = (_ct.c_double * (2*(nm+1)))()
    _lib.arcc_factorise(_d([r.real for r in rho]), _d([r.imag for r in rho]), _i(nm), out)
    return {"p": [complex(out[2*j], out[2*j+1]) for j in range(nm+1)],
            "shrink": shrink, "admissible": admissible}

def arcc_fit_fr(theta, nm, margin=0.0, nodes=4096):
    """Closed-form fit of the Fejer-Riesz circular arc-length family. Binding to the C routine
    arcc_fit_fr; the R front calls this fit_arccirc_fr()."""
    out = (_ct.c_double * (2*(nm+1)+3))()
    _lib.arcc_fit_fr(_d(theta), _i(len(theta)), _i(nm), _d1(margin), _i(nodes), out)
    p = [complex(out[2*j], out[2*j+1]) for j in range(nm+1)]
    b = 2*(nm+1)
    return {"p": p, "mu": out[b], "shrink": out[b+1], "admissible": out[b+2] == 1.0}


def arcc_temper_vm(theta, kappa, mu=0.0, s=1.0, nodes=4096):
    """Arc-length tempering of a von Mises base. Binding to the C routine arcc_temper_vm; the R
    front calls this dtemper_vm()."""
    n=len(theta); out=(_ct.c_double*max(n,1))()
    _lib.arcc_temper_vm(_d(theta), _i(n), _d1(kappa), _d1(mu), _d1(s), _i(nodes), out)
    return list(out)[:n]

def arcc_temper_vm_trigmom(p, kappa, mu=0.0, s=1.0, nodes=4096):
    """Arc-length tempering of a von Mises base. Binding to the C routine
    arcc_temper_vm_trigmom; the R front calls this trigmom_temper_vm()."""
    out=(_ct.c_double*2)()
    _lib.arcc_temper_vm_trigmom(_i(p), _d1(kappa), _d1(mu), _d1(s), _i(nodes), out)
    return complex(out[0], out[1])


# ---- four-parameter kappa module (induction-curve paper) ----------------------------------------
_lib.arck4_q.argtypes          = [_dp, _ip, _dp, _dp, _dp, _dp, _dp]
_lib.arck4_cdf.argtypes        = [_dp, _ip, _dp, _dp, _dp, _dp, _dp]
_lib.arck4_pdf.argtypes        = [_dp, _ip, _dp, _dp, _dp, _dp, _dp]
_lib.arck4_tau34.argtypes      = [_dp, _dp, _ip, _dp]
_lib.arck4_runmed.argtypes     = [_dp, _ip, _ip, _ip, _dp]
_lib.arck4_band_model.argtypes = [_dp, _dp, _ip, _ip, _dp, _ip, _dp]
_lib.arck4_band_sample.argtypes= [_dp, _dp, _ip, _dp, _ip, _dp, _dp]
_lib.arck4_readings.argtypes   = [_dp, _ip, _dp]
_lib.arck4_fit_lmom.argtypes   = [_dp, _dp, _ip, _dp]
_lib.arck4_fit_aleq.argtypes   = [_dp, _ip, _dp, _ip, _dp, _dp]
_lib.arck4_fit_nls.argtypes    = [_dp, _dp, _ip, _dp, _dp]
_lib.arck4_fit_nls_drift.argtypes = [_dp, _dp, _ip, _dp, _dp]
_lib.arck4_fit_nalr.argtypes   = [_dp, _dp, _ip, _ip, _dp, _ip, _dp, _ip, _ip, _dp, _ip, _ip, _dp]

def _pcode(p):
    """The tropical norm is p = inf; the C signals it with any non-positive p."""
    import math
    return -1.0 if (isinstance(p,(int,float)) and math.isinf(p) and p > 0) else float(p)

def _vec(v): return (_ct.c_double * len(v))(*[float(t) for t in v])

def k4_q(u, mu, sg, k, h):
    """Four-parameter kappa quantile, distribution and density functions"""
    u = list(u); out = (_ct.c_double * len(u))()
    _lib.arck4_q(_vec(u), _i(len(u)), _d1(mu), _d1(sg), _d1(k), _d1(h), out); return list(out)

def k4_cdf(x, mu, sg, k, h):
    """Four-parameter kappa quantile, distribution and density functions"""
    x = list(x); out = (_ct.c_double * len(x))()
    _lib.arck4_cdf(_vec(x), _i(len(x)), _d1(mu), _d1(sg), _d1(k), _d1(h), out); return list(out)

def k4_pdf(x, mu, sg, k, h):
    """Four-parameter kappa quantile, distribution and density functions"""
    x = list(x); out = (_ct.c_double * len(x))()
    _lib.arck4_pdf(_vec(x), _i(len(x)), _d1(mu), _d1(sg), _d1(k), _d1(h), out); return list(out)

def k4_tau34(k, h, nodes=200):
    """Theoretical L-moment ratios of the standard kappa distribution"""
    out = (_ct.c_double * 4)(); _lib.arck4_tau34(_d1(k), _d1(h), _i(nodes), out); return list(out)

_ENDRULES = {"tukey": 0, "median": 0, "keep": 1, "truncated": 2}
def _endrule(e):
    if e not in _ENDRULES:
        raise ValueError("endrule must be one of 'tukey' ('median'), 'keep', 'truncated'")
    return _ENDRULES[e]

def k4_runmed(y, w=9, endrule="tukey"):
    """Running median of window w (an even w is taken as w + 1, a window longer than the series as the
    largest odd number not above its length, as stats::runmed). endrule "tukey" (synonym "median") is
    the end rule of stats::runmed(endrule = "median"), to the last bit; "keep" leaves the first and last
    w // 2 points unchanged; "truncated" is the rule of arcstat 0.4.0 (median of the window cut to the
    points available). See the R help page k4_runmed. y must be finite."""
    import math
    y = [float(v) for v in y]
    if not all(math.isfinite(v) for v in y):
        raise ValueError("k4_runmed: y must be finite")
    if w < 1:
        raise ValueError("k4_runmed: w must be at least one")
    out = (_ct.c_double * len(y))()
    _lib.arck4_runmed(_vec(y), _i(len(y)), _i(w), _i(_endrule(endrule)), out); return list(out)

_QUADS = {"gl": 0, "quantile": 1}
def _quad(q):
    if q not in _QUADS:
        raise ValueError("quad must be 'quantile' or 'gl'")
    return _QUADS[q]

def k4_band_model(theta, breaks, nodes=60, p=2.0, quad="quantile"):
    """Band arc lengths of a scaled kappa curve, under the p-norm (p=inf is the tropical one). quad:
    "quantile" integrates in the level u = F(x) (accurate at the ends of the support, where the density
    has a power singularity); "gl" is the Gauss-Legendre rule of 0.4.0 (nodes per band). See the R help."""
    J = len(breaks) - 1; out = (_ct.c_double * J)()
    _lib.arck4_band_model(_vec(theta), _vec(breaks), _i(J), _i(nodes), _d1(_pcode(p)), _i(_quad(quad)), out)
    return list(out)

def k4_band_sample(x, y, breaks, p=2.0):
    """Band arc lengths of a data polyline, under the p-norm (p=inf is the tropical one)"""
    J = len(breaks) - 1; out = (_ct.c_double * J)()
    _lib.arck4_band_sample(_vec(x), _vec(y), _i(len(x)), _vec(breaks), _i(J), _d1(_pcode(p)), out)
    return list(out)

def k4_readings(theta, grid=4000):
    """The two standard induction-period readings [a, b, mode] of a fitted kappa curve, in closed
    form. grid is ignored and kept so that existing calls work. NaN where a reading does not exist:
    the mode needs k < 1, h < 1, h k < 1, and b needs also h < 1/2, h k < 1/2."""
    out = (_ct.c_double * 3)(); _lib.arck4_readings(_vec(theta), _i(grid), out); return list(out)

def k4_fit_lmom(t3, t4, nodes=200):
    """Deterministic kappa fits: L-moment shape inversion, quantile-domain arc-length shape fit,
    curve-domain NLS and NALR (banded arc lengths of the running-median presmoothed polyline)"""
    out = (_ct.c_double * 3)(); _lib.arck4_fit_lmom(_d1(t3), _d1(t4), _i(nodes), out); return list(out)

def k4_fit_aleq(y_sorted, bands_flat, J, start):
    """Deterministic kappa fits: L-moment shape inversion, quantile-domain arc-length shape fit,
    curve-domain NLS and NALR (banded arc lengths of the running-median presmoothed polyline)"""
    out = (_ct.c_double * 4)()
    _lib.arck4_fit_aleq(_vec(y_sorted), _i(len(y_sorted)), _vec(bands_flat), _i(J), _vec(start), out)
    return list(out)

def k4_fit_nls(x, y, start, drift=False):
    """Curve-domain NLS fit of the kappa curve. Without drift: start and result in the transformed
    six-vector of the R front, returns 7 values (g0, g1, mu, sigma, k, h, obj) in the order of R's
    c(theta, obj). drift=True fits y = g0 + m x + g1 F(x), as R's k4_fit_nls(drift = TRUE): a start of six
    gets m = 0 inserted after g0 (seven are used as given), and the 8 values returned are (g0, m, g1, mu,
    sigma, k, h, obj), R's theta, drift and obj."""
    start = [float(v) for v in start]
    if drift:
        if len(start) == 6:
            start = [start[0], 0.0] + start[1:]
        out = (_ct.c_double * 8)()
        _lib.arck4_fit_nls_drift(_vec(x), _vec(y), _i(len(x)), _vec(start), out); return list(out)
    out = (_ct.c_double * 7)()
    _lib.arck4_fit_nls(_vec(x), _vec(y), _i(len(x)), _vec(start), out); return list(out)

def k4_fit_nalr(x, y, start, J=12, lam=1.0, w=9, p=2.0, endrule="tukey", polish=False, quad="quantile"):
    """NALR fit (banded arc lengths of the running-median presmoothed polyline). start: one transformed
    start (6 values) or a list of them, each searched and the lowest objective kept (the earlier on a
    tie). endrule: of the running median (k4_runmed); "truncated" reproduces 0.4.0. polish: restart
    Nelder-Mead until it stops improving. Returns theta (6) and the objective, as the R front."""
    import math
    x = [float(v) for v in x]; y = [float(v) for v in y]
    if len(x) != len(y) or len(x) < 3 or not all(math.isfinite(v) for v in x + y):
        raise ValueError("k4_fit_nalr: x and y must be finite, of one length, at least 3")
    S = [list(start)] if not hasattr(start[0], "__len__") else [list(r) for r in start]
    if any(len(r) != 6 for r in S):
        raise ValueError("k4_fit_nalr: a start has six values")
    out = (_ct.c_double * 7)()
    _lib.arck4_fit_nalr(_vec(x), _vec(y), _i(len(x)), _i(J), _d1(lam), _i(w),
                        _d1(_pcode(p)), _i(_endrule(endrule)), _i(_quad(quad)), _vec([v for r in S for v in r]),
                        _i(len(S)), _i(int(bool(polish))), out)
    return list(out)

_lib.arceqfit_bc.argtypes = [_dp, _dp, _ip, _dp, _ip, _ip, _ip, _dp, _dp, _ip, _dp, _dp, _dp]
def eqfit_bc(x, y, starts, curve, maxit=4000):
    """Beta-companion sigmoid fit (free: 6-column starts; equivalence-constrained: 5-column),
    deterministic Nelder-Mead in the shared C, two passes per start, best kept.
    Returns (theta[6], sse, a, b). Same semantics and bytes as the R front."""
    flat = [float(v) for row in starts for v in row]
    np_ = len(starts[0]); ns = len(starts)
    cal = [float(r[0]) for r in curve]; cbe = [float(r[1]) for r in curve]
    out = (_ct.c_double * 9)()
    _lib.arceqfit_bc(_vec(x), _vec(y), _i(len(x)), _vec(flat), _i(ns), _i(np_), _i(maxit),
                     _vec(cal), _vec(cbe), _i(len(cal)), _d1(min(cal)), _d1(max(cal)), out)
    return list(out[0:6]), out[6], out[7], out[8]

_lib.arceqfit_estsim.argtypes = [_dp, _dp, _ip, _ip, _ip, _ip, _ip, _dp]
def eqfit_estsim(a0, b0, R, nsizes, seed=4207, maxit=500):
    """Three-estimator study of the equivalence member: MLE, moments, L-moments, OpenMP over
    replicates with per-replicate splitmix64 streams. Returns the flat R x 3 x 2 x len(nsizes)
    array in R's column-major order."""
    nn = len(nsizes)
    out = (_ct.c_double * (R * 3 * 2 * nn))()
    _lib.arceqfit_estsim(_d1(a0), _d1(b0), _i(R), _iv(nsizes), _i(nn), _i(seed), _i(maxit), out)
    return list(out)

_lib.arceqfit_msim.argtypes = [_ip, _dp, _ip, _ip, _dp, _dp, _ip, _dp, _dp, _ip, _dp, _dp, _dp, _dp]
def eqfit_msim(nM, sde, Rm, th0, st5, curve, awin, thref, seed=4207, maxit=2000):
    """The manifold-test simulation of the equivalence paper: four arms (truth, three
    displacements), two-stage profiled minimisation over the manifold interpolant inside the
    identifiable nuisance set, truth-arm audit and displaced-arm reference certificates.
    thref is a 3x4 sequence of (mu, sigma, alpha, beta) reference members. Same bytes as R."""
    cal = [float(r[0]) for r in curve]; cbe = [float(r[1]) for r in curve]
    tr = [float(v) for row in thref for v in row]
    out = (_ct.c_double * (8 * Rm))()
    _lib.arceqfit_msim(_i(nM), _d1(sde), _i(Rm), _i(seed), _vec(th0), _vec(st5), _i(maxit),
                       _vec(cal), _vec(cbe), _i(len(cal)), _d1(awin[0]), _d1(awin[1]),
                       _vec(tr), out)
    o = list(out)
    return {k: o[j*Rm:(j+1)*Rm] for j, k in enumerate(
        ["Tlev","Taud","Tp2","Tp15","Tp4","Tref2","Tref15","Tref4"])}

_lib.arceqfit_nullT.argtypes = [_ip, _dp, _ip, _ip, _dp, _dp, _ip, _dp, _dp, _ip, _dp, _dp, _dp]
def eqfit_nullT(nM, sde, R2, th0, st5, curve, awin, seed=4207, maxit=2000):
    """Null draws of the profiled manifold statistic at one member; same bytes as R."""
    cal = [float(r[0]) for r in curve]; cbe = [float(r[1]) for r in curve]
    out = (_ct.c_double * R2)()
    _lib.arceqfit_nullT(_i(nM), _d1(sde), _i(R2), _i(seed), _vec(th0), _vec(st5), _i(maxit),
                        _vec(cal), _vec(cbe), _i(len(cal)), _d1(awin[0]), _d1(awin[1]), out)
    return list(out)

_lib.arceqfit_blocklen.argtypes = [_dp, _ip, _ip]
def eqfit_blocklen(res):
    """Moving-block length rule of the residual bootstraps: first lag at which the sample
    autocorrelation enters the 2/sqrt(n) noise band, with an n^(1/3) fallback, floor 2."""
    out = (_ct.c_int * 1)()
    _lib.arceqfit_blocklen(_vec(res), _i(len(res)), out)
    return out[0]

_lib.arceqfit_bsweep.argtypes = [_dp, _ip, _dp, _dp]
def k4_b_sweep(k, h):
    """Derivative reading of the standardised kappa member over a k grid at fixed h."""
    out = (_ct.c_double * len(k))()
    _lib.arceqfit_bsweep(_vec(k), _i(len(k)), _d1(h), out)
    return list(out)

_lib.arceqfit_Esweep.argtypes = [_dp, _dp, _ip, _dp]
def eq_E_sweep(alpha, betas):
    """Closed-form equivalence discrepancy E over a beta grid at fixed alpha."""
    out = (_ct.c_double * len(betas))()
    _lib.arceqfit_Esweep(_d1(alpha), _vec(betas), _i(len(betas)), out)
    return list(out)

_lib.arc_set_threads.argtypes = [_ip, _ip]
def set_threads(n=None):
    """Number of threads for every parallel loop of the back end. An integer sets it, None clears the
    setting, which leaves the environment variable ARCSTAT_THREADS and then at most two. Returns the
    number in force (1 where the library was built without OpenMP). Results do not depend on it."""
    if n is not None and not 1 <= int(n) <= 1024:
        raise ValueError("n must be between 1 and 1024")
    now = _i(0)
    _lib.arc_set_threads(_i(0 if n is None else n), now)
    return now[0]

def get_threads():
    """The number of threads in force; see set_threads."""
    now = _i(0)
    _lib.arc_set_threads(_i(-1), now)
    return now[0]

def _runs(x, y):
    """One run as two sequences of numbers, or many as two sequences of sequences."""
    try:
        len(x[0])
    except TypeError:
        x, y = [x], [y]
    if len(x) != len(y) or any(len(a) != len(b) or len(a) < 8 for a, b in zip(x, y)):
        raise ValueError("x and y must match, with at least eight points per run")
    off = [0]
    for a in x:
        off.append(off[-1] + len(a))
    return ([float(v) for a in x for v in a], [float(v) for b in y for v in b], off, len(x))

def _locus(locus):
    if locus is None:
        return 0, [0.0], [0.0], [0]
    try:
        len(locus[0][0])
    except TypeError:
        locus = [locus]
    h, k, off = [], [], [0]
    for m in locus:
        m = sorted((float(r[0]), float(r[1])) for r in m)
        if len(m) < 2 or any(b[0] <= a[0] for a, b in zip(m, m[1:])):
            raise ValueError("each locus table needs at least two rows with distinct h")
        h += [r[0] for r in m]; k += [r[1] for r in m]; off.append(len(h))
    return len(locus), h, k, off

def _rows(v, nc):
    return [list(v[i:i + nc]) for i in range(0, len(v), nc)]

_lib.arcbt_locus_k.argtypes = [_dp, _ip, _dp]
def k4_locus_k(h):
    """The k of the kappa equivalence locus at each h (NaN where h >= 1/2)."""
    out = (_ct.c_double * len(h))()
    _lib.arcbt_locus_k(_vec(h), _i(len(h)), out)
    return list(out)

def _gate(gate):
    if gate not in (False, "best"):
        raise ValueError('gate must be False or "best"')
    return int(gate == "best")

_lib.arcbt_k4eq.argtypes = [_dp, _dp, _ip, _ip, _ip, _dp, _dp, _ip, _dp, _ip, _ip, _ip, _ip, _ip, _dp, _dp, _dp]
def k4eq_fit(x, y, locus=None, bounds=(-0.98, 0.95, -60.0, 4.0), drift=True, gate=False,
             it1=12, it2=150, keep=6):
    """Equivalence-constrained kappa fits with drift, many runs in one call; see the R function of the
    same name. Returns (fit, pieces): per run (g0, m, g1, mu, sigma, k, h, rss, a, b, piece), and the
    same for the best fit on every piece of the locus. Nothing is refused on physical
    grounds unless gate is "best", which takes the lowest interior physical minimum (NaN where there is
    none) and returns a third value: per run (status, inf_rss, inf_k, inf_h, inf_a)."""
    X, Y, off, R = _runs(x, y)
    n_p, h, k, toff = _locus(locus)
    npo = n_p if n_p > 0 else 2
    out = (_ct.c_double * (11 * R))()
    pv = (_ct.c_double * (11 * npo * R))()
    st = (_ct.c_double * (5 * R))()
    _lib.arcbt_k4eq(_vec(X), _vec(Y), _iv(off), _i(R), _i(n_p), _vec(h), _vec(k), _iv(toff),
                    _vec(bounds), _i(int(bool(drift))), _i(it1), _i(it2), _i(keep), _i(_gate(gate)), out, pv, st)
    res = _rows(list(out), 11), [_rows(r, 11) for r in _rows(list(pv), 11 * npo)]
    return res + (_rows(list(st), 5),) if gate == "best" else res

_lib.arcbt_host.argtypes = [_dp, _dp, _ip, _ip, _dp, _dp, _ip, _dp, _ip, _ip, _ip, _ip, _dp, _dp]
def bc_host_fit(x, y, curve=None, it1=15, it2=200, keep=6, eps=1e-6, dense=True):
    """Beta-companion fits with drift, free and on the equivalence curve (alpha, beta), many runs in
    one call; curve None is the whole curve with beta at least -1 + eps, computed inside; see the R function of the same name. Returns (free, con): per run (g0, m, g1, s, w,
    alpha, beta, rss, a, b)."""
    X, Y, off, R = _runs(x, y)
    curve = [] if curve is None else curve
    cal = [float(r[0]) for r in curve]; cbe = [float(r[1]) for r in curve]
    if len(cal) == 1 or any(b <= a for a, b in zip(cal, cal[1:])):
        raise ValueError("curve needs at least two rows, increasing in alpha")
    f = (_ct.c_double * (10 * R))(); c = (_ct.c_double * (10 * R))()
    _lib.arcbt_host(_vec(X), _vec(Y), _iv(off), _i(R), _vec(cal or [0.0]), _vec(cbe or [0.0]),
                    _i(len(cal)), _d1(eps), _i(int(bool(dense))), _i(it1), _i(it2), _i(keep), f, c)
    return _rows(list(f), 10), _rows(list(c), 10)

_lib.arcbt_k4fit.argtypes = [_dp, _dp, _ip, _ip, _dp, _dp, _ip, _ip, _ip, _dp, _ip, _ip, _ip, _ip, _ip, _ip, _dp, _dp]
def k4_fit(x, y, bounds=(-0.98, 0.95, -60.0, 4.0), floors=(-60, -8, -3, -1.2, -0.5, 0), gate=False,
           gev=False, hfix=None, drift=True, it1=12, it2=200, keep=8, infimum=False, dense=False):
    """Free kappa fits with drift from the built-in start grid, many runs in one call; see the R
    function of the same name. gate: False, True or "best". Returns per run (g0, m, g1, mu, sigma, k,
    h, rss, a, b, gev, dAIC, h_floor, physical), and with infimum=True (gate "best", h free) also (status, inf_rss, inf_k,
    inf_h, inf_a)."""
    X, Y, off, R = _runs(x, y)
    g = 2 if gate == "best" else int(gate is True)
    fl = list(floors) if g == 1 else [bounds[2]]
    out = (_ct.c_double * (14 * R))()
    st = (_ct.c_double * (5 * R))()
    if infimum and (g != 2 or hfix is not None):
        raise ValueError('infimum goes with gate="best" and free h')
    _lib.arcbt_k4fit(_vec(X), _vec(Y), _iv(off), _i(R), _vec(bounds), _vec(fl), _i(len(fl)), _i(g),
                     _i(int(bool(gev))), _d1(float("nan") if hfix is None else float(hfix)),
                     _i(int(bool(drift))), _i(it1), _i(it2), _i(keep),
                     _i(int(bool(infimum))), _i(int(bool(dense))), out, st)
    res = _rows(list(out), 14)
    return [a + b for a, b in zip(res, _rows(list(st), 5))] if infimum else res

_lib.arcbt_wald.argtypes = [_dp, _dp, _ip, _ip, _ip, _ip, _ip, _ip, _dp]
def wald_fit(x, y, drift=True, it1=25, it2=200, keep=6):
    """Wald (inverse Gaussian) curve fits with drift, many runs in one call; see the R function of the
    same name. Returns per run (g0, m, g1, mu, lambda, phi, rss, a, b, mode)."""
    X, Y, off, R = _runs(x, y)
    out = (_ct.c_double * (10 * R))()
    _lib.arcbt_wald(_vec(X), _vec(Y), _iv(off), _i(R), _i(int(bool(drift))), _i(it1), _i(it2), _i(keep), out)
    return _rows(list(out), 10)

_lib.arcbt_wald_cdf.argtypes = [_dp, _ip, _dp, _dp, _dp]
def wald_cdf(x, mu, lam):
    """Wald (inverse Gaussian) distribution function."""
    out = (_ct.c_double * len(x))()
    _lib.arcbt_wald_cdf(_vec(x), _i(len(x)), _d1(mu), _d1(lam), out)
    return list(out)

_lib.arcbt_wald_readings.argtypes = [_dp, _dp, _ip, _dp]
def wald_readings(mu, lam):
    """(a, b, mode) of each pair (mu, lambda): tangent, third-derivative reading, steepest point."""
    if len(mu) != len(lam):
        raise ValueError("mu and lam must have the same length")
    out = (_ct.c_double * (3 * len(mu)))()
    _lib.arcbt_wald_readings(_vec(mu), _vec(lam), _i(len(mu)), out)
    return _rows(list(out), 3)

_lib.arcbt_lmomw.argtypes = [_dp, _dp, _ip, _ip, _dp, _dp, _ip, _ip, _ip, _ip, _dp]
def k4_lmom_window(x, y, lin, bounds=(-0.98, 0.95, -8.0, 4.0), window=21, ngrid=3000, nmodel=4000,
                   endrule="tukey"):
    """Windowed L-moment matching of kappa shapes, many runs in one call; see the R function of the same
    name. lin: rows (g0, m, g1). Returns per run (k, h, obj, t3, t4, lo, hi, nsol, h_min, h_max)."""
    X, Y, off, R = _runs(x, y)
    L = [float(v) for row in lin for v in list(row)[:3]]
    if len(L) != 3 * R or window % 2 != 1 or any(b - a <= window for a, b in zip(off, off[1:])):
        raise ValueError("lin needs three columns and a row per run; window must be odd and below n")
    out = (_ct.c_double * (10 * R))()
    _lib.arcbt_lmomw(_vec(X), _vec(Y), _iv(off), _i(R), _vec(L), _vec(bounds), _i(window),
                     _i(_endrule(endrule)), _i(ngrid), _i(nmodel), out)
    return _rows(list(out), 10)

_lib.arcbt_mvshare.argtypes = [_dp, _ip, _ip, _dp, _dp, _ip]
def k4_mv_share(A, frac=0.6, warn=True, return_kept=False):
    """Variance components of the pipelines of k4_mv_boot; see the R function of the same name. Returns
    (M, B, v, w, delta2, share_delta, tau2, share_tau, dropped). A pipeline with fewer than frac * len(A)
    finite readings is left out (dropped counts them, and a warning is issued unless warn=False); of the
    others only the replicates finite in all are used. return_kept=True returns (values, kept), kept a
    list of booleans, one per pipeline."""
    import warnings
    if not 0.0 <= frac <= 1.0:
        raise ValueError("frac must lie in [0, 1]")
    M = len(A[0])
    out = (_ct.c_double * 8)(); kept = (_ct.c_int * M)()
    _lib.arcbt_mvshare(_vec([v for r in A for v in r]), _i(len(A)), _i(M), _d1(frac), out, kept)
    kb = [bool(v) for v in kept]
    nd = kb.count(False)
    if warn and nd:
        warnings.warn("k4_mv_share: %d pipeline(s) left out, fewer than %g per cent finite readings: %s"
                      % (nd, 100 * frac, ", ".join(str(i + 1) for i, k in enumerate(kb) if not k)))
    vals = list(out) + [float(nd)]
    return (vals, kb) if return_kept else vals

_lib.arcsh_fit.argtypes = [_dp, _dp, _ip, _ip, _ip, _ip, _ip, _dp, _ip, _ip, _dp, _dp]
def k4_shared_fit(x, y, sets=None, bounds=(-0.98, 0.95, -3.0, 4.0), drift=True, dense=False):
    """Kappa curves sharing one shape, for many sets of runs in one call; see the R function of the
    same name. sets: lists of 0-based run indices (default one set of all). Returns (fit, runs):
    per set (rss, k, h), and per set a list of (g0, m, g1, mu, sigma, rss) per member."""
    X, Y, off, R = _runs(x, y)
    sets = [list(range(R))] if sets is None else [list(s) for s in sets]
    flat = [int(v) for s in sets for v in s]
    if not sets or any(not s for s in sets) or any(not 0 <= v < R for v in flat):
        raise ValueError("sets must be non-empty lists of run indices")
    soff = [0]
    for s in sets:
        soff.append(soff[-1] + len(s))
    out = (_ct.c_double * (3 * len(sets)))(); run = (_ct.c_double * (6 * len(flat)))()
    _lib.arcsh_fit(_vec(X), _vec(Y), _iv(off), _i(R), _i(len(sets)), _iv(flat), _iv(soff), _vec(bounds),
                   _i(int(bool(drift))), _i(int(bool(dense))), out, run)
    rows = _rows(list(run), 6)
    return _rows(list(out), 3), [rows[soff[i]:soff[i + 1]] for i in range(len(sets))]

_lib.arcsh_perm.argtypes = [_dp, _dp, _ip, _ip, _ip, _ip, _dp, _ip, _ip, _dp, _ip, _ip, _dp, _dp]
def k4_shared_perm(x, y, group, problem=None, rss_free=None, bounds=(-0.98, 0.95, -3.0, 4.0), drift=True,
                   slack=(1e-9, 0.01), dense=False, maxalloc=2000000):
    """Permutation test of one shared kappa shape against a shape per group; see the R function of the
    same name. Returns (stat, p): per problem (rss_tr, rss_w, lambda_t, lambda_w, n_alloc, min_rss_w),
    and per problem one p-value per slack."""
    X, Y, off, R = _runs(x, y)
    prob = [0] * R if problem is None else list(problem)
    if len(group) != R or len(prob) != R:
        raise ValueError("group and problem need one label per run")
    labels, pi = [], []
    for v in prob:
        if not labels or labels[-1] != v:
            if v in labels:
                raise ValueError("the runs of a problem must be consecutive")
            labels.append(v)
        pi.append(len(labels) - 1)
    Q = len(labels); poff = [0] * (Q + 1); g = []
    for q in range(Q):
        idx = [i for i in range(R) if pi[i] == q]
        poff[q + 1] = poff[q] + len(idx); seen = []
        for i in idx:
            if group[i] not in seen:
                seen.append(group[i])
            g.append(seen.index(group[i]))
    if any(v >= 32 for v in g):
        raise ValueError("at most 32 groups in a problem, as in the R front")
    out = (_ct.c_double * (5 * Q))(); p = (_ct.c_double * (Q * len(slack)))()
    _lib.arcsh_perm(_vec(X), _vec(Y), _iv(off), _i(Q), _iv(poff), _iv(g), _vec(bounds), _i(int(bool(drift))),
                    _i(int(bool(dense))), _vec(slack), _i(len(slack)), _i(int(maxalloc)), out, p)
    o = _rows(list(out), 5)
    rf = [float("nan")] * Q if rss_free is None else list(rss_free)
    stat = [[r[0], r[1], r[2], r[1] / rf[q], r[3], r[4]] for q, r in enumerate(o)]
    return stat, _rows(list(p), len(slack))

def _seeds(seed, R):
    s = [int(seed) + r for r in range(R)] if not hasattr(seed, "__len__") else [int(v) for v in seed]
    if len(s) != R:
        raise ValueError("one seed, or one per run")
    return s

def _drift(drift, fit, R):
    """The drift setting of every run of a point fit: by default read off the fit, whose slope m is
    exactly 0 when it was made with drift=False; drift=False for a fit with a slope is refused."""
    m = [float(list(row)[1]) for row in fit]
    if drift is None:
        return [0 if (_math.isfinite(v) and v == 0.0) else 1 for v in m]
    d = list(drift) if hasattr(drift, "__len__") else [drift] * R
    if len(d) != R:
        raise ValueError("drift must be one flag or one per run")
    d = [int(bool(v)) for v in d]
    if any(not v and _math.isfinite(s) and s != 0.0 for v, s in zip(d, m)):
        raise ValueError("drift=False for a fit with a nonzero slope m: the bootstrap must use the point fit's own setting")
    return d

_lib.arcbt_k4_boot.argtypes = [_dp, _dp, _ip, _ip, _dp, _dp, _ip, _ip, _ip, _dp, _dp, _ip, _ip, _ip, _ip, _ip, _ip, _dp]
def k4_boot(x, y, fit, box, gev=None, B=400, seed=4207, block=0, maxit=800, drift=None, gate=False,
            floors=(-60, -8, -3, -1.2, -0.5, 0)):
    """Moving-block residual bootstrap of free kappa fits, many runs in one call; see the R function
    of the same name. fit: rows (g0, m, g1, mu, sigma, k, h, ...); box: one (k_lo, k_hi, h_lo, h_hi)
    or one per run; gev: one flag or one per run, None reads column 10 of rows of k4_fit (14 or more
    numbers) and is False otherwise; drift: None reads it off the fit (False where m is exactly 0);
    gate: False, True or "best", as given to k4_fit. "best" keeps only physical refits. True is the floor
    rule of k4_fit from the point fit's own floor on: it needs rows of k4_fit (14 or more numbers) and the
    floors of that call; the free refit is made with h at least the fit's h_floor (column 12) and kept if
    physical, and otherwise remade at each later floor, the first physical refit kept and the refit at the
    last floor if none is. With either gate the h = 0 refit counts for sel only if physical. Every
    replicate is fitted under the point fit's box, floor, submodel, drift and gate; with block as long as
    the run the refit returns the point fit wherever that is a minimum of the refit's objective.
    Returns (boot, block): boot[r][b] is (a, b, k, h, sel, m), m the fitted slope (exactly 0 without drift)."""
    X, Y, off, R = _runs(x, y)
    fit = [list(row) for row in fit]
    F = [float(v) for row in fit for v in row[:7]]
    try:
        len(box[0])
    except TypeError:
        box = [box]
    if len(box) == 1:
        box = list(box) * R
    if gev is None:
        gev = [len(row) >= 14 and row[10] == 1 for row in fit]
    g = list(gev) if hasattr(gev, "__len__") else [gev] * R
    if len(F) != 7 * R or len(box) != R or len(g) != R:
        raise ValueError("fit, box and gev must have one row per run")
    dr = _drift(drift, fit, R)
    bx = [[float(v) for v in r] for r in box]
    if any(len(r) != 4 for r in bx) or B < 1 or block < 0:
        raise ValueError("box rows of four, B >= 1, block >= 0")
    hfl = [r[2] for r in bx]
    gb = [bool(v) for v in g]
    fl = [float(v) for v in floors]
    if gate is True:
        if any(len(row) < 14 for row in fit):
            raise ValueError("with gate=True fit must be rows of k4_fit, with h_floor")
        if len(fl) < 1 or not all(_math.isfinite(v) for v in fl):
            raise ValueError("floors must be finite")
        hfl = [float(row[12]) for row in fit]
        if any(not e and v not in fl for e, v in zip(gb, hfl)):
            raise ValueError("with gate=True every h_floor of a free fit must be one of floors")
        if any(v >= min(r[3] for r in bx) for v in fl):
            raise ValueError("every floor must be below the upper bound on h")
        hfl = [r[2] if e else v for e, v, r in zip(gb, hfl, bx)]
        gv = [2] * R
    else:
        gv = [_gate(gate)] * R
        fl = [0.0]
    bl = (_ct.c_int * R)(); out = (_ct.c_double * (6 * B * R))()
    _lib.arcbt_k4_boot(_vec(X), _vec(Y), _iv(off), _i(R), _vec(F), _vec([v for r in bx for v in r]),
                       _iv([int(v) for v in gb]), _iv(dr), _iv(gv), _vec(hfl), _vec(fl), _i(len(fl)), _i(B),
                       _iv(_seeds(seed, R)),
                       _i(block), _i(maxit), bl, out)
    return [_rows(r, 6) for r in _rows(list(out), 6 * B)], list(bl)

_lib.arcbt_k4eq_boot.argtypes = [_dp, _dp, _ip, _ip, _dp, _ip, _ip, _dp, _dp, _ip, _dp, _ip, _ip, _ip,
                                 _ip, _ip, _ip, _ip, _dp]
def k4eq_boot(x, y, fit, locus=None, bounds=(-0.98, 0.95, -60.0, 4.0), B=400, seed=4207, block=0,
              it2=100, gate=False, drift=None):
    """The bootstrap of a k4eq_fit, refitted on its own piece of the locus under the point fit's
    bounds, gate and drift. Returns (boot, block): boot[r][b] is (a, b, k, h, m), m the fitted slope. gate="best" keeps
    only refits that end at an interior physical minimum; the others are NaN. drift: None reads it
    off the fit (False where m is exactly 0, as for a fit made with drift=False); until 0.4.0 the
    replicates were always refitted with drift."""
    X, Y, off, R = _runs(x, y)
    n_p, h, k, toff = _locus(locus)
    fit = [list(row) for row in fit]
    F = [float(v) for row in fit for v in row[:7]]
    piece = [int(row[10]) if n_p > 0 else 1 for row in fit]
    if len(F) != 7 * R or any(not 1 <= p <= max(n_p, 1) for p in piece):
        raise ValueError("fit must have one row per run, with its piece")
    dr = _drift(drift, fit, R)
    bl = (_ct.c_int * R)(); out = (_ct.c_double * (5 * B * R))()
    _lib.arcbt_k4eq_boot(_vec(X), _vec(Y), _iv(off), _i(R), _vec(F), _iv(piece), _i(n_p), _vec(h),
                         _vec(k), _iv(toff), _vec(bounds), _i(B), _iv(_seeds(seed, R)), _i(block),
                         _i(it2), _i(_gate(gate)), _iv(dr), bl, out)
    return [_rows(r, 5) for r in _rows(list(out), 5 * B)], list(bl)

_lib.arck4_mv_boot.argtypes = [_dp, _dp, _ip, _dp, _ip, _ip, _dp, _ip, _ip, _ip, _ip, _ip, _ip, _dp, _dp, _dp]
def k4_mv_boot(x, y, cut=float("-inf"), B=50, seed=4207, bounds=(-0.98, 0.95, 0.0, 4.0),
               maxit=1500, drift=False, endrule="tukey", arcstarts="multi", arcquad="quantile",
               full=False, lsgate="both"):
    """The fitting-method multiverse of one induction run: eight admissible pipelines under one
    moving-block residual bootstrap, all in the shared C back end. Same pipelines, replicate
    policy and per-replicate splitmix64 streams as the R front; byte-identical output whatever
    the thread count. Returns (a_pt, A): the eight point estimates in method order (LS, med9-LS,
    med21-LS, arc, GEV-LS, transient-excised, grid-odd, grid-even), and B rows of replicate
    readings (None when B == 0). drift: med9-LS, med21-LS and arc carry the linear drift too.
    endrule: of every running median of the call (k4_runmed). arcstarts: "multi" fits the arc pipeline
    from several starts, "single" as 0.4.0 (see the R help page). arcquad: "quantile" or the "gl" rule
    of 0.4.0 for its band lengths. lsgate: the rule on physical fits of the least-squares pipelines, "both"
    (point fits and replicates), "point" (point fits only, the rule up to 0.4.1) or "none"; see the R help
    page. endrule="truncated", arcstarts="single", arcquad="gl", lsgate="point" reproduces 0.4.0. full=True
    returns (a_pt, A, arc_fit), arc_fit the point fit of the arc pipeline (g0, g1, mu, sg, k, h, obj, m)."""
    import math
    if arcstarts not in ("multi", "single"):
        raise ValueError("arcstarts must be 'multi' or 'single'")
    if lsgate not in ("both", "point", "none"):
        raise ValueError("lsgate must be 'both', 'point' or 'none'")
    n = len(x)
    if len(y) != n or len(bounds) != 4 or B < 0 or not all(math.isfinite(float(v)) for v in list(x) + list(y)):
        raise ValueError("k4_mv_boot: x and y finite and of one length, bounds of four, B >= 0")
    a_pt = (_ct.c_double * 8)()
    A = (_ct.c_double * (max(1, B) * 8))()
    af = (_ct.c_double * 8)()
    _lib.arck4_mv_boot(_vec(x), _vec(y), _i(n),
                       _d1(cut if math.isfinite(cut) else -1e300),   # as R: a non-finite cut excises nothing
                       _i(B), _i(seed), _vec(bounds), _i(maxit),
                       _i(int(bool(drift))), _i(_endrule(endrule)), _i(int(arcstarts == "multi")),
                       _i(_quad(arcquad)), _i({"none": 0, "point": 1, "both": 2}[lsgate]),
                       a_pt, A, af)
    rows = [list(A[r * 8:(r + 1) * 8]) for r in range(B)] if B > 0 else None
    return (list(a_pt), rows, list(af)) if full else (list(a_pt), rows)

_lib.arck4_fit_varpro.argtypes = [_dp, _dp, _ip, _dp, _ip, _ip, _dp, _dp, _dp]
def k4_fit_varpro(x, y, starts, maxit=1500, bounds=(-0.98, 0.95, 0.0, 4.0), hfix=None):
    """Variable-projection fit of the drifted kappa response y = g0 + m x + g1 F(x; mu, sg, k, h).
    The three coefficients are linear and solve exactly at any shape, so only the four shape
    parameters are searched, from a grid of starts; the C back end runs the starts in parallel and
    picks the best serially, so the answer does not depend on the thread count. starts is a sequence
    of 4-tuples (mu, log sigma, k, h) -- h is carried DIRECTLY, not on the log scale, so negative
    values are admissible; bounds is the admissible shape box (k_lo, k_hi, h_lo, h_hi), defaulting
    to the one the edible-oil analysis settled on.
    hfix=None asks for the free four-parameter fit. Any finite hfix holds h at that value and fits
    the other three, which is how the named submodels are fitted in their own right: h = 0 is the
    generalised extreme value distribution, now an INTERIOR point of the free search rather than a
    boundary at minus infinity, and with k = 0 the Gumbel; h = -1 is the log-logistic.
    Returns (g0, m, g1, mu, sigma, k, h, rss)."""
    flat = [float(v) for row in starts for v in row]
    ns = len(flat) // 4
    if ns * 4 != len(flat):
        raise ValueError("starts must have four columns: (mu, log sigma, k, h)")
    out = (_ct.c_double * 8)()
    _lib.arck4_fit_varpro(_vec(x), _vec(y), _i(len(x)), _vec(flat), _i(ns), _i(maxit), _vec(bounds),
                          _vec([float('nan') if hfix is None else float(hfix)]), out)
    return list(out)

_lib.arck4_band_trop_mean.argtypes = [_dp, _ip, _dp, _dp, _dp, _ip, _dp]
def k4_band_trop_mean(x, theta, sigma, breaks):
    """Exact mean of the tropical band arc length under Gaussian error. The max-plus element
    max(dx,|dy|) has an expectation elementary in Phi and phi, where the Euclidean element's is a
    confluent hypergeometric; the observed band arc length can therefore be compared with its own
    mean. Only the mean: consecutive increments share an observation, so a band's variance is not
    the sum of its elements' variances and summing as if independent understates it by about a
    fifth."""
    J = len(breaks) - 1
    if len(theta) != 6 or J < 1:
        raise ValueError("theta must have six entries and breaks at least two")
    out = (_ct.c_double * J)()
    _lib.arck4_band_trop_mean(_vec(x), _i(len(x)), _vec(theta), _d1(float(sigma)),
                              _vec(breaks), _i(J), out)
    return list(out)

_lib.arceq_readings.argtypes = [_dp, _dp, _ip, _dp, _ip, _dp]
def eq_readings(alpha, beta, theta=(), ngrid=20001):
    """Quantile-domain induction readings and equivalence discrepancy for tilted beta-kernel
    quantile densities q(u) = u^alpha (1-u)^beta exp(sum theta_j P_j(u)).

    Returns [D, a, b, u_c, u_b]. Q is the integral of q from zero, so a and b are quantile values
    on the same footing as bc_q; the mass below the first grid node (1e-5) is included and the
    singular power factor is integrated exactly on every cell. Versions up to 0.3.1 omitted both,
    which lowered a and b by up to 5 per cent for alpha in (-0.6435, -0.505)."""
    th = list(theta); out = (_ct.c_double * 5)()
    _lib.arceq_readings(_d1(alpha), _d1(beta), _i(len(th)),
                        _vec(th) if th else (_ct.c_double * 1)(), _i(ngrid), out)
    return list(out)

_lib.arceq_readings_vsl.argtypes = [_dp, _dp, _ip, _dp]
def eq_readings_vsl(lam, delta, ngrid=20001):
    """Induction readings [D, a, b, u_c, u_b] of the van Staden-Loots host
    q(u) = (1-d) u^(l-1) + d (1-u)^(l-1); Q is closed form, and from zero for l > 0."""
    out = (_ct.c_double * 5)()
    _lib.arceq_readings_vsl(_d1(lam), _d1(delta), _i(ngrid), out)
    return list(out)


def bc_q(u, alpha, beta):
    """Beta-companion quantile function (standardised support)."""
    n = len(u); out = (_ct.c_double * n)()
    _lib.arceq2_bc_q(_i(n), _d(u), _d1(alpha), _d1(beta), out)
    return list(out)

def bc_cdf(x, alpha, beta):
    """Beta-companion distribution function."""
    n = len(x); out = (_ct.c_double * n)()
    _lib.arceq2_bc_cdf(_i(n), _d(x), _d1(alpha), _d1(beta), out)
    return list(out)

def bc_pdf(x, alpha, beta):
    """Beta-companion density."""
    n = len(x); out = (_ct.c_double * n)()
    _lib.arceq2_bc_pdf(_i(n), _d(x), _d1(alpha), _d1(beta), out)
    return list(out)

def eq_ub_quad(alpha, beta):
    """Quadratic shoulder and mode of the kernel family: (u_b, u_c)."""
    out = (_ct.c_double * 2)()
    _lib.arceq2_ub_quad(_d1(alpha), _d1(beta), out)
    return [out[0], out[1]]

def eq_E(alpha, beta):
    """Closed-form equivalence discrepancy E(alpha, beta)."""
    out = _d1(0.0)
    _lib.arceq2_E(_d1(alpha), _d1(beta), out)
    return out[0]

def eq_bstar(alpha):
    """Equivalence curve beta*(alpha)."""
    out = _d1(0.0)
    _lib.arceq2_bstar(_d1(alpha), out)
    return out[0]

def icc_oneway(y, g):
    """One-way variance components: (icc, sd_within, sd_between).

    Groups may be unequal in size; the between-group mean square is divided by the unbalanced
    constant k0 = (N - sum n_i^2 / N) / (G - 1), not by the mean group size. A negative
    between-group variance estimate is truncated at zero.
    """
    import math
    if len(y) != len(g):
        raise ValueError("y and g must have one length")
    keep = [i for i, v in enumerate(y) if math.isfinite(float(v))]   # as R: non-finite y dropped first
    y = [float(y[i]) for i in keep]
    g = [g[i] for i in keep]
    lab = {}
    gi = []
    for v in g:
        if v is None or (isinstance(v, float) and math.isnan(v)):
            raise ValueError("missing group label")                   # as R
        if v not in lab:
            lab[v] = len(lab)                                         # first appearance, as R since 0.4.1
        gi.append(lab[v])
    n = len(y)
    out = (_ct.c_double * 3)()
    _lib.arcvc_icc_oneway(_d(y), _i2(gi), _i(n), _i(len(lab)), out)
    return [out[0], out[1], out[2]]

def locus_dist(h, k, locus_h, locus_k):
    """Shortest distance in the (h,k) plane from each shape to the locus polyline.

    Measured to the polyline's segments rather than its vertices.
    """
    n = len(h)
    out = (_ct.c_double * n)()
    _lib.arcvc_locus_dist(_d(h), _d(k), _i(n), _d(locus_h), _d(locus_k), _i(len(locus_h)), out)
    return list(out)
