#!/bin/sh
# Parity harness for the multiverse bootstrap module (arcmv.c).
# The two fronts call the same C entry with the same synthetic curve; the eight point estimates
# and every replicate reading must agree byte for byte at full double precision. The resampling
# never touches a host RNG -- per-replicate splitmix64 streams live in the C -- so thread count,
# front language and platform scheduling are all outside the value path by construction.
set -e
OUT=${TMPDIR:-/tmp}/parity_mv
mkdir -p "$OUT"
PKG="$(cd "$(dirname "$0")" && pwd)"
sh "$PKG/parity_sync_guard.sh" "$PKG/arcstat/src" "$PKG/arcstat-py/src/arcstat" || exit 1
Rscript -e '
suppressMessages(library(arcstat))
th <- c(1, 400, 8, 2.5, 0.2, 0.4)
n  <- 200
x  <- 20*(0:(n-1))/(n-1)
y  <- th[1] + th[2]*k4_cdf(x, th[3], th[4], th[5], th[6]) + 2*sin(9871*(1:n))
mv <- k4_mv_boot(x, y, cut = 0.4, B = 6, seed = 4207)
m2 <- k4_mv_boot(x, y, cut = 0.4, B = 4, seed = 4207, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE)
m3 <- k4_mv_boot(x, y, cut = 0.4, B = 4, seed = 4207, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE,
                 endrule = "truncated", arcstarts = "single", arcquad = "gl", lsgate = "point")
xl <- 12*(0:149)/149
yl <- 0.62 + 3.1857*xl + 366.8431*k4_cdf(xl, 9.4158, 7.865, -0.98, 0.6312) + 9*sin(9871*(1:150) + 1)
m4 <- k4_mv_boot(xl, yl, B = 5, seed = 4207, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE,
                 arcstarts = "single", lsgate = "both")
m5 <- k4_mv_boot(xl, yl, B = 3, seed = 4207, bounds = c(-0.98, 0.95, -60, 4), maxit = 300L, drift = TRUE,
                 arcstarts = "single", lsgate = "none")
vals <- c(unname(mv$a_pt), as.vector(t(mv$A)), unname(mv$arc_fit), unname(m2$a_pt), as.vector(t(m2$A)),
          unname(m2$arc_fit), unname(m3$a_pt), as.vector(t(m3$A)), unname(m3$arc_fit),
          unname(m4$a_pt), as.vector(t(m4$A)), unname(m5$a_pt), as.vector(t(m5$A)))
cat(sprintf("%.17g", vals), sep="\n")
' > "$OUT/r.txt"
PYTHONPATH="$PKG/arcstat-py/src" python3 - <<PY > "$OUT/py.txt"
import math
from arcstat import k4_cdf, k4_mv_boot
th = [1, 400, 8, 2.5, 0.2, 0.4]
n = 200
x = [20*i/(n-1) for i in range(n)]
F = k4_cdf(x, th[2], th[3], th[4], th[5])
y = [th[0] + th[1]*F[i] + 2*math.sin(9871*(i+1)) for i in range(n)]
a_pt, A, af = k4_mv_boot(x, y, cut=0.4, B=6, seed=4207, full=True)
vals = list(a_pt) + [v for row in A for v in row] + af
box = (-0.98, 0.95, -60.0, 4.0)
for kw in ({}, {"endrule": "truncated", "arcstarts": "single", "arcquad": "gl", "lsgate": "point"}):
    a2, A2, f2 = k4_mv_boot(x, y, cut=0.4, B=4, seed=4207, bounds=box, maxit=300, drift=True, full=True, **kw)
    vals += list(a2) + [v for row in A2 for v in row] + f2
xl = [12*i/149 for i in range(150)]
Fl = k4_cdf(xl, 9.4158, 7.865, -0.98, 0.6312)
yl = [0.62 + 3.1857*xl[i] + 366.8431*Fl[i] + 9*math.sin(9871*(i+1) + 1) for i in range(150)]
for B, g in ((5, "both"), (3, "none")):
    a4, A4 = k4_mv_boot(xl, yl, B=B, seed=4207, bounds=box, maxit=300, drift=True, arcstarts="single", lsgate=g)
    vals += list(a4) + [v for row in A4 for v in row]
print("\n".join("NaN" if v != v else "%.17g" % v for v in vals))   # R prints NaN as NaN
PY
if cmp -s "$OUT/r.txt" "$OUT/py.txt"; then
  echo "VERDICT: PARITY -- $(wc -l < "$OUT/r.txt" | tr -d ' ') values byte-identical"
else
  echo "VERDICT: MISMATCH"; diff "$OUT/r.txt" "$OUT/py.txt" | head; exit 1
fi
