"""Channel functions, the entries of Table 1 and the numerical facts used in Lemma 11 (Appendix A).

Run from the folder code: python scalar_lemma_check.py
- closed form of C(d) against the maximum of I_p(d) at the stationary point (50 digits);
- every entry of results/frontier.csv recomputed at 50 digits;
- the numerical constants of the appendix proof with interval arithmetic;
- the auxiliary estimate lambda*I'(s) <= 1/2, i.e. C(c) <= I(L(c)), on a
  subdivision of lambda in [1e-3, 1-1e-3] with interval arithmetic;
- the scalar inequality on a dense floating grid (supplementary only);
- symbolic identities used in the appendix (sympy).
"""
import csv
import math
import pathlib
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 50


def h2(x):
    x = mp.mpf(x)
    if x <= 0 or x >= 1:
        return mp.mpf(0)
    return -(x * mp.log(x, 2) + (1 - x) * mp.log(1 - x, 2))


def Ip(p, d):
    return h2(p * d) - p * h2(d)


def I(d):
    return Ip(mp.mpf(1) / 2, d)


def Cclosed(d):
    d = mp.mpf(d)
    if d <= 0:
        return mp.mpf(0)
    if d >= 1:
        return mp.mpf(1)
    return mp.log(1 + d * (1 - d) ** ((1 - d) / d), 2)


def Cnum(d):
    d = mp.mpf(d)
    if d <= 0:
        return mp.mpf(0), mp.mpf(0)
    if d >= 1:
        return mp.mpf(1), mp.mpf(1) / 2
    # derivative in p: d*log2((1-pd)/(pd)) - h2(d) = 0  ->  p* = 1/(d(1+2^{h2(d)/d}))
    p = 1 / (d * (1 + mp.power(2, h2(d) / d)))
    return Ip(p, d), p


def Iinv(y):
    return mp.findroot(lambda d: I(d) - y, (mp.mpf("1e-30"), 1 - mp.mpf("1e-30")), solver="bisect") if 0 < y < 1 else mp.mpf(y)


def dI(d):
    return mp.log((2 - d) / (1 - d), 2) / 2


def frontier(lam):
    lam = mp.mpf(lam)
    if lam <= 0:
        return mp.mpf(1) / 2
    if lam >= 1:
        return mp.mpf(1)
    R = Cclosed(1 - lam)
    s = Iinv(R)
    return s / (2 * R)


def loose(lam):
    lam = mp.mpf(lam)
    if lam <= 0:
        return mp.mpf(1) / 2
    if lam >= 1:
        return mp.mpf(1)
    c = 1 - lam
    return c / (2 * I(c))


out = []
# 1. closed form of C
err = mp.mpf(0)
pmax = mp.mpf(0)
for k in range(1, 1000):
    d = mp.mpf(k) / 1000
    cn, p = Cnum(d)
    # brute-force check that p is the maximizer (concavity in p)
    for pp in (p - mp.mpf("1e-6"), p + mp.mpf("1e-6"), mp.mpf(1) / 2):
        assert Ip(pp, d) <= cn + mp.mpf("1e-40")
    err = max(err, abs(cn - Cclosed(d)))
    pmax = max(pmax, p)
out.append(f"max |C closed - C numeric| over d=k/1000: {mp.nstr(err, 5)}")
out.append(f"max capacity-achieving p over the grid: {mp.nstr(pmax, 12)} (claim: <= 1/2)")
assert err < mp.mpf("1e-40") and pmax <= mp.mpf(1) / 2

# 2. table
rows = []
for lam in ["0", "0.01", "0.1", "0.25", "0.5", "0.75", "0.9", "0.99", "1"]:
    l = mp.mpf(lam)
    pd = mp.mpf(1) / 2 if l < 1 else mp.mpf(1)
    pl = max(mp.mpf(1) / 2, min(mp.mpf(1), l))
    rows.append((lam, pd, pl, frontier(l), loose(l)))
out.append("lambda | pure det | pure lottery | mixed s/(2R) | loose (1-l)/(2I(1-l))")
for r in rows:
    out.append(" | ".join([r[0]] + [mp.nstr(x, 12) for x in r[1:]]))
csv_path = pathlib.Path(__file__).resolve().parents[1] / "results" / "frontier.csv"
with csv_path.open() as f:
    saved = {float(r["lambda"]): [float(r[k]) for k in ("pure_deterministic", "pure_lottery", "mixed_optimum", "loose_bound")]
             for r in csv.DictReader(f)}
for r in rows:
    for x, y in zip(r[1:], saved[float(r[0])]):
        assert abs(float(x) - y) <= 1e-9, (r[0], float(x), y)
    # strict ordering inside (0,1): mixed > pure lottery and mixed <= loose
    if 0 < float(r[0]) < 1:
        assert r[3] > r[2] and r[3] <= r[4]
out.append("all entries agree with results/frontier.csv to 1e-9")

# 3. constants of the appendix (interval arithmetic)
iv = mp.iv
iv.dps = 40
ln2 = iv.log(2)
c1 = iv.mpf(9) / 14 * (1 + 1 / (3 * ln2))
c2 = 1 / (iv.e * ln2) - iv.mpf(1) / 2
out.append(f"(9/14)(1+1/(3 ln2)) in {c1}  (< 1: {c1.b < 1})")
out.append(f"1/(e ln2) - 1/2 in {c2}  (< 1/7: {c2.b < iv.mpf(1)/7})")
out.append(f"ln2 > 2/3: {ln2.a > iv.mpf(2)/3};  exp(-1/2) > 1/2: {iv.exp(-iv.mpf(1)/2).a > 0.5}")
assert c1.b < 1 and c2.b < iv.mpf(1) / 7 and ln2.a > iv.mpf(2) / 3
z13 = 1 / (iv.mpf(2) ** 3 - 1)
out.append(f"z(1/3)/(1/3)^2 = {z13 * 9}  (claim 9/7)")


# 4. auxiliary estimate C(c) <= I(L(c)) with intervals: lambda subdivided
def ivh2(x):
    return -(x * iv.log(x) + (1 - x) * iv.log(1 - x)) / ln2


def ivI(d):
    return ivh2(d / 2) - ivh2(d) / 2


def ivC(d):
    return iv.log(1 + d * iv.exp((1 - d) / d * iv.log(1 - d))) / ln2


# monotonicity: C increasing in c, I(L(c)) increasing in c (L increasing, I increasing).
# On [c_lo, c_hi] it suffices that C(c_hi) < I(L(c_lo)).
N = 4000
bad = 0
minmargin = None
lo, hi = mp.mpf("0.001"), mp.mpf("0.999")
for k in range(N):
    l1 = lo + (hi - lo) * k / N
    l2 = lo + (hi - lo) * (k + 1) / N
    iv.dps = int(40 + 0.35 / float(l1))  # 1-L(c) is about 2^(-1/lambda)
    c_lo, c_hi = iv.mpf(1 - l2), iv.mpf(1 - l1)
    L_lo = 1 - 1 / (iv.mpf(2) ** (1 / (1 - c_lo)) - 1)
    marg = ivI(L_lo) - ivC(c_hi)
    if not marg.a > 0:
        bad += 1
    minmargin = marg.a if minmargin is None else min(minmargin, marg.a)
iv.dps = 40
out.append(f"auxiliary estimate on {N} lambda-cells of [0.001,0.999]: failures {bad}, smallest margin (lower end of the interval) {mp.nstr(minmargin, 6)}")
assert bad == 0

# 5. scalar inequality, dense floating grid (supplementary)
from scipy.special import xlogy
from scipy.optimize import brentq


def H(p):
    p = np.clip(p, 0, 1)
    return -(xlogy(p, p) + xlogy(1 - p, 1 - p)) / math.log(2)


def fI(d):
    return H(d / 2) - H(d) / 2


def fC(d):
    if d <= 0:
        return 0.
    if d >= 1:
        return 1.
    return math.log1p(d * math.exp((1 - d) * math.log1p(-d) / d)) / math.log(2)


worst = 1.
cnt = 0
ds = np.linspace(0, 1, 2001)
for lam in np.r_[np.linspace(0.002, 0.998, 250), 1e-4, 1 - 1e-4]:
    c = 1 - lam
    R = fC(c)
    s = brentq(lambda d: float(fI(d)) - R, 0, 1, xtol=1e-15)
    A = 1 / (.5 * math.log2((2 - s) / (1 - s)))
    D = s / R - A
    assert D > 0 and lam * (1 / A) <= .5 + 1e-12
    for r in np.r_[np.linspace(0, 3, 601), lam, 1.]:
        t = max(0., 1 - lam / r) if r > 0 else 0.
        gap = A * fI(ds) + D * fC(t) - min(1., r) * ds
        worst = min(worst, float(gap.min()))
        cnt += len(ds)
out.append(f"scalar inequality: {cnt} grid evaluations, min slack {worst:.3e} (tangency points give 0)")
assert worst > -1e-10

# 6. symbolic identities
z, lamS, p, x, u = sp.symbols("z lambda p x u", positive=True)
h = lambda y: -(y * sp.log(y) + (1 - y) * sp.log(1 - y)) / sp.log(2)
Iexpr = lambda d: h(d / 2) - h(d) / 2
expr = 1 - Iexpr(1 - z) - (sp.log(1 + z, 2) / 2 + z / 2 * sp.log((1 + z) / z, 2))
out.append(f"1-I(1-z) - [log2(1+z)/2 + (z/2)log2((1+z)/z)] simplifies to {sp.simplify(sp.expand_log(expr, force=True))}")
Ipx = h(p * x) - p * h(x)
d2 = sp.simplify(sp.diff(Ipx, x, 2) - p * (1 - p) / (sp.log(2) * (1 - p * x) * (1 - x)))
out.append(f"I_p''(x) - p(1-p)/(ln2(1-px)(1-x)) = {d2}")
Lc = 1 - 1 / (2 ** (1 / u) - 1)  # as a function of u = 1-c; dL/dc = -dL/du
zz = 1 / (2 ** (1 / u) - 1)
dd = sp.simplify(-sp.diff(Lc, u) - sp.log(2) / u ** 2 * zz * (1 + zz))
out.append(f"L'(c) - (ln2/u^2) z(1+z) = {dd}")

print("\n".join(out))
