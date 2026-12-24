# -*- coding: utf-8 -*-
"""
goldbach_1_plus_alpha_opt.py  --  Paper 12, single-thread numerical part.

Proposition (1+alpha):  N = p + r q,  r <= q^(alpha-1)   (Li--Liu, arXiv:2606.05224).
Write b = alpha - 1 and tau_b = b/(1+b).

What this script does (floating point, NOT a certificate):

 A. Calibration.  Recomputes printed constants of Li--Liu (G1,G2,G3,G8; T1,T3,...,T8)
    and the thresholds of Li--Liu and of Guo--Li--Luo--Shen--Yan (arXiv:2612.04463)
    from the two-term transfer inequality  D_b >= c - (sector price)(b).

 B. Band weights as a linear programme.  For a weight
        W(n) = 1 - sum_i phi_i n_i + sum_{i<=j} psi_ij (pairs)
    on N^alpha0-rough n = N - p, with n_i = number of prime factors in band i,
        D_b  >=  sum W(n) - sum_{Omega>=3} [W]_+ - sum_{sector semiprimes} [W]_+ .
    Every term is bounded with the linear sieve (level function of the profile) or with
    the switching principle; per band the cheaper of the two is taken.  The resulting
    lower bound is concave piecewise linear in (phi, psi): an LP.

 Profiles:
    GB-BV    Goldbach, Bombieri--Vinogradov / Pan--Ding level 1/2 everywhere (self-contained)
    TW-LL    twin primes, levels of Li--Liu Section 6 (BFI 4/7, Fouvry--Grupp, Lemma 3.4)
    GB-PROJ  Goldbach, levels displayed in arXiv:2612.04463 Section 2.1 (PROJECTION ONLY:
             their support conditions are not checked here)

Single thread, run time about two minutes.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time
from math import comb, factorial, log
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


EG = 0.5772156649015329

# ----------------------------------------------------------------------------------------
# linear sieve functions  A+(s) = s F(s)/(2 e^gamma),  A-(s) = s f(s)/(2 e^gamma),  Buchstab w
# ----------------------------------------------------------------------------------------
DS = 1.0e-3
SMAX = 16.0
_n = int(round(SMAX / DS)) + 1
_k = int(round(1.0 / DS))
SG = np.arange(_n) * DS
AP = np.ones(_n)
AM = np.zeros(_n)
for i in range(2 * _k + 1, _n):
    # A-'(s) = A+(s-1)/(s-1)
    g0 = AP[i - 1 - _k] / SG[i - 1 - _k]
    g1 = AP[i - _k] / SG[i - _k]
    AM[i] = AM[i - 1] + 0.5 * DS * (g0 + g1)
    if i > 3 * _k:
        h0 = AM[i - 1 - _k] / SG[i - 1 - _k]
        h1 = AM[i - _k] / SG[i - _k]
        AP[i] = AP[i - 1] + 0.5 * DS * (h0 + h1)
UW = np.zeros(_n)            # u w(u)
UW[: 2 * _k + 1] = 1.0
WB = np.zeros(_n)
WB[_k: 2 * _k + 1] = 1.0 / SG[_k: 2 * _k + 1]
for i in range(2 * _k + 1, _n):
    UW[i] = UW[i - 1] + 0.5 * DS * (WB[i - 1 - _k] + WB[i - _k])
    WB[i] = UW[i] / SG[i]


def Aplus(s):
    s = np.clip(s, 1.0, SMAX)
    return np.interp(s, SG, AP)


def Aminus(s):
    return np.interp(np.clip(s, 0.0, SMAX), SG, AM)


def wbuch(u):
    return np.interp(np.clip(u, 1.0, SMAX), SG, WB)


def Ffun(s):
    return 2 * math.exp(EG) * Aplus(s) / s


def ffun(s):
    return 2 * math.exp(EG) * Aminus(s) / s


# ----------------------------------------------------------------------------------------
# level profiles
# ----------------------------------------------------------------------------------------
def theta_LL(nu):
    """Li--Liu Lemma 3.4 (twin setting, fixed shift): level for alpha*beta, beta of size X^nu."""
    nu = np.asarray(nu, dtype=float)
    out = np.full(nu.shape, 0.5)
    c = [(nu <= 1 / 15, (6 - 5 * nu) / 10),
         ((nu > 1 / 15) & (nu <= 1 / 10), 0.5 + nu),
         ((nu > 1 / 10) & (nu <= 3 / 14), (5 - 2 * nu) / 8),
         ((nu > 3 / 14) & (nu <= 1 / 4), (3 + 2 * nu) / 6),
         ((nu > 1 / 4) & (nu <= 2 / 7), (2 - nu) / 3),
         ((nu > 2 / 7) & (nu <= 2 / 5), (2 + nu) / 4),
         ((nu > 2 / 5) & (nu <= 1 / 2), 1 - nu)]
    for m, v in c:
        out = np.where(m, v, out)
    return np.maximum(out, 0.5)


class Profile:
    def __init__(self, name, kappa, root_level, single, pair, theta_sw, note):
        self.name, self.kappa, self.root_level = name, kappa, root_level
        self.single, self.pair, self.theta_sw, self.note = single, pair, theta_sw, note


def _gb_single(t):
    return 0.5 - t


def _gb_pair(u, v):
    return 0.5 - u - v


def _tw_single(t):
    t = np.asarray(t, dtype=float)
    return np.where(t <= 2 / 7, 4 / 7 - t,
                    np.where(t <= 0.29, 2 - 6 * t, np.where(t <= 1 / 3, 11 / 20 - t, 0.5 - t)))


def _tw_pair(u, v):       # u <= v ; Li--Liu (6.22): p1^2 p2 <= x^(4/7)
    ok = (2 * u + v <= 4 / 7) & (2 * v <= 4 / 7)
    return np.where(ok, 4 / 7 - u - v, 0.5 - u - v)


def _proj_single(t):      # v(t) - t, arXiv:2612.04463 Section 2.1
    t = np.asarray(t, dtype=float)
    v = np.where(t < 57 / 224, np.minimum((1 + t) / 2, 57 / 64 - 1.5 * t), 0.5)
    return v - t


K_GLLSY = 6.76099103
PROFILES = {
    "GB-BV": Profile("GB-BV", 4.0, 0.5, _gb_single, _gb_pair,
                     lambda t: np.full(np.shape(t), 0.5), "Goldbach, level 1/2"),
    "TW-LL": Profile("TW-LL", 2.0, 4 / 7, _tw_single, _tw_pair, theta_LL,
                     "twin primes, Li--Liu Section 6 levels"),
    "GB-PROJ": Profile("GB-PROJ", 4.0, 249 / 448, _proj_single, _gb_pair,
                       lambda t: np.full(np.shape(t), 4.0 / K_GLLSY),
                       "Goldbach, displayed levels of 2612.04463 (projection)"),
}


# ----------------------------------------------------------------------------------------
# bands and pattern masses
# ----------------------------------------------------------------------------------------
NG = 2000
H = 1.0 / NG


def make_edges(alpha0, coarse=0.03, fine=0.01, fine_from=0.40):
    pts = [alpha0]
    x = alpha0
    while x + coarse < fine_from - 1e-9:
        x += coarse
        pts.append(x)
    x = fine_from
    while x < 0.5 - 1e-9:
        pts.append(x)
        x += fine
    pts += [1 / 7, 3 / 14, 2 / 7, 1 / 3, 0.5]
    pts = sorted(p for p in pts if alpha0 - 1e-12 <= p <= 0.5 + 1e-12)
    out = [pts[0]]
    for p in pts[1:]:
        if p - out[-1] < 0.008:
            if abs(p - 1 / 3) < 1e-9 or abs(p - 2 / 7) < 1e-9 or abs(p - 0.5) < 1e-9 or abs(p - 1 / 7) < 1e-9:
                out[-1] = p if len(out) > 1 else out[-1]
            continue
        out.append(p)
    if abs(out[-1] - 0.5) > 1e-9:
        out.append(0.5)
    return out + [1.0]


def cell_masses(lo, hi):
    """mass of dt/t on each grid cell intersected with [lo,hi); returns (first index, array)."""
    j0 = int(math.floor(lo / H + 1e-12))
    j1 = int(math.ceil(hi / H - 1e-12))
    a = np.maximum(np.arange(j0, j1) * H, lo)
    b = np.minimum(np.arange(j0 + 1, j1 + 1) * H, hi)
    return j0, np.log(b / a)


def enumerate_patterns(edges):
    """All band multisets of rank >= 3 that meet sum t = 1, with their masses
       int delta(1 - sum t) prod dt/t / prod n_i!   (unordered prime tuples)."""
    B = len(edges) - 1
    ker = [cell_masses(edges[i], edges[i + 1]) for i in range(B)]
    lo = edges[:-1]
    hi = edges[1:]
    pats = []
    rank2 = {}

    def value_at_one(off, arr, i, k):
        j0, g = ker[i]
        tot = 0.0
        for J, wgt in ((NG - k // 2, 1.0),) if k % 2 == 0 else ((NG - (k + 1) // 2, 0.5), (NG - (k - 1) // 2, 0.5)):
            # sum_j arr[J - j - off] * g[j - j0]
            ja = max(j0, J - off - (len(arr) - 1))
            jb = min(j0 + len(g) - 1, J - off)
            if jb >= ja:
                seg_g = g[ja - j0: jb - j0 + 1]
                seg_a = arr[J - off - jb: J - off - ja + 1][::-1]
                tot += wgt * float(np.dot(seg_a, seg_g))
        return tot / H

    def dfs(start, counts, off, arr, smin, smax, k):
        for i in range(start, B):
            if smin + lo[i] > 1.0 + 1e-12:
                break
            counts[i] += 1
            if smax + hi[i] >= 1.0 - 1e-12 and k + 1 >= 2:
                m = value_at_one(off, arr, i, k + 1)
                if m > 1e-13:
                    mult = 1
                    for c in counts:
                        mult *= factorial(c)
                    if k + 1 == 2:
                        rank2[tuple(counts)] = m / mult
                    else:
                        pats.append((tuple(counts), m / mult))
            if smin + 2 * lo[i] <= 1.0 + 1e-12 and i < B - 1:
                j0, g = ker[i]
                na = np.convolve(arr, g)
                noff = off + j0
                if noff + len(na) - 1 > NG:
                    na = na[: NG - noff + 1]
                if len(na):
                    dfs(i, counts, noff, na, smin + lo[i], smax + hi[i], k + 1)
            counts[i] -= 1

    for i in range(B - 1):
        counts = [0] * B
        counts[i] = 1
        j0, g = ker[i]
        dfs(i, counts, j0, g.copy(), lo[i], hi[i], 1)
    return pats, rank2


def gl_nodes(a, b, n=24):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


class Model:
    def __init__(self, prof, alpha0, coarse=0.03):
        self.p, self.a0 = prof, alpha0
        self.edges = make_edges(alpha0, coarse=coarse)
        self.B = len(self.edges) - 1           # last band = [1/2, 1), unmarked
        self.M = self.B - 1                    # marked bands
        k = prof.kappa
        self.root = k * float(Aminus(prof.root_level / alpha0)) / prof.root_level
        # single marks: direct and switched prices per band
        self.U = np.zeros(self.M)
        self.Udir = np.zeros(self.M)
        self.Usw = np.zeros(self.M)
        self.frac_sw = np.zeros(self.M)
        self.thmin = np.zeros(self.B)
        for i in range(self.M):
            t, w = gl_nodes(self.edges[i], self.edges[i + 1], 48)
            d, s = self.direct(t), self.switched(t)
            self.Udir[i] = float(np.sum(w * np.minimum(d, 1e6) / t))
            self.Usw[i] = float(np.sum(w * s / t))
            self.U[i] = float(np.sum(w * np.minimum(d, s) / t))
            self.frac_sw[i] = float(np.sum(w * (s < d)) / np.sum(w))
            tt = np.linspace(self.edges[i], self.edges[i + 1], 41)
            self.thmin[i] = float(np.min(prof.theta_sw(tt)))
        self.thmin[self.B - 1] = 0.5
        # pair marks
        self.pairs, self.P = [], []
        for i in range(self.M):
            for j in range(i, self.M):
                v = self.pair_lower(i, j)
                if v > 1e-7:
                    self.pairs.append((i, j))
                    self.P.append(v)
        self.P = np.array(self.P)
        # patterns
        pats, self.rank2 = enumerate_patterns(self.edges)
        self.pats = pats
        self.price = np.array([k / max(self.thmin[i] for i, c in enumerate(cn) if c) * m for cn, m in pats])
        self.mass3 = float(sum(m for _, m in pats))
        self.mass2 = float(sum(self.rank2.values()))
        self._build_rows()

    def direct(self, t):
        L = np.asarray(self.p.single(t), dtype=float)
        Ls = np.where(L > 1e-9, L, 1.0)
        return np.where(L > 1e-9, self.p.kappa * Aplus(Ls / self.a0) / Ls, np.inf)

    def switched(self, t):
        K = self.p.kappa / np.maximum(self.p.theta_sw(t), 0.5)
        return K * wbuch((1 - t) / self.a0) / self.a0

    def pair_lower(self, i, j):
        e = self.edges
        u, wu = gl_nodes(e[i], e[i + 1], 20)
        v, wv = gl_nodes(e[j], e[j + 1], 20)
        Ug, Vg = np.meshgrid(u, v, indexing="ij")
        W = np.outer(wu, wv)
        L = self.p.pair(np.minimum(Ug, Vg), np.maximum(Ug, Vg))
        Ls = np.where(L > 1e-9, L, 1.0)
        val = np.where(L > 1e-9, self.p.kappa * Aminus(Ls / self.a0) / Ls, 0.0) / (Ug * Vg)
        tot = float(np.sum(W * val))
        return 0.5 * tot if i == j else tot

    def sector_prices(self, b):
        tb = b / (1 + b)
        out = np.zeros(self.M)
        for i in range(self.M):
            lo, hi = max(self.edges[i], tb), self.edges[i + 1]
            if hi > lo + 1e-12:
                t, w = gl_nodes(lo, hi, 24)
                K = self.p.kappa / np.maximum(self.p.theta_sw(t), 0.5)
                out[i] = float(np.sum(w * K / (t * (1 - t))))
        return out

    def _build_rows(self):
        M, npair = self.M, len(self.pairs)
        pidx = {pr: q for q, pr in enumerate(self.pairs)}
        rows, cols, vals = [], [], []
        for r, (cn, _) in enumerate(self.pats):
            nz = [i for i in range(M) if cn[i]]
            for i in nz:
                rows.append(r); cols.append(i); vals.append(-float(cn[i]))
            for a, i in enumerate(nz):
                if (i, i) in pidx and cn[i] >= 2:
                    rows.append(r); cols.append(M + pidx[(i, i)]); vals.append(float(comb(cn[i], 2)))
                for j in nz[a + 1:]:
                    if (i, j) in pidx:
                        rows.append(r); cols.append(M + pidx[(i, j)]); vals.append(float(cn[i] * cn[j]))
        self._rcv = (np.array(rows), np.array(cols), np.array(vals))
        self.nvar0 = M + npair

    def weights_of_patterns(self, phi, psi):
        x = np.concatenate([phi, psi])
        r, c, v = self._rcv
        A = csr_matrix((v, (r, c)), shape=(len(self.pats), self.nvar0))
        return 1.0 + A @ x

    def value_fixed(self, phi, psi, b):
        """lower-bound functional at a given weight (no optimisation)."""
        Wp = self.weights_of_patterns(phi, psi)
        sec = self.sector_prices(b) if b < 1 else np.zeros(self.M)
        return (self.root - float(phi @ self.U) + float(psi @ self.P)
                - float(self.price @ np.maximum(Wp, 0)) - float(sec @ np.maximum(1 - phi, 0)))

    def solve(self, b, pairs_on=True):
        M, npair, R = self.M, len(self.pairs), len(self.pats)
        sec = self.sector_prices(b) if b < 1 else np.zeros(M)
        act = np.nonzero(sec > 0)[0]
        nv = M + npair + R + len(act)
        c = np.concatenate([self.U, -self.P, self.price, sec[act]])
        r, cc, v = self._rcv
        rows = [r, np.arange(R)]
        cols = [cc, M + npair + np.arange(R)]
        vals = [v, -np.ones(R)]
        # sector: -phi_i - u_i <= -1
        rows.append(R + np.arange(len(act))); cols.append(act); vals.append(-np.ones(len(act)))
        rows.append(R + np.arange(len(act))); cols.append(M + npair + R + np.arange(len(act)))
        vals.append(-np.ones(len(act)))
        A = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(R + len(act), nv))
        bub = -np.ones(R + len(act))
        bounds = [(0, 4)] * M + [(0, 4 if pairs_on else 0)] * npair + [(0, None)] * (R + len(act))
        res = linprog(c, A_ub=A, b_ub=bub, bounds=bounds, method="highs-ds",
                      options={"presolve": True})
        if res.status != 0:
            raise RuntimeError(res.message)
        return self.root - res.fun, res.x[:M], res.x[M:M + npair]

    def threshold(self, pairs_on=True, lo=0.5, hi=1.0, it=13):
        vlo = self.solve(lo, pairs_on)[0]
        if vlo > 0:
            return lo
        if self.solve(hi - 1e-9, pairs_on)[0] <= 0:
            return float("nan")
        for _ in range(it):
            mid = 0.5 * (lo + hi)
            if self.solve(mid, pairs_on)[0] > 0:
                hi = mid
            else:
                lo = mid
        return hi


OUT = {"note": "floating point; not a certificate", "calibration": {}, "profiles": {}}

# ----------------------------------------------------------------------------------------
# A. calibration against printed constants
# ----------------------------------------------------------------------------------------
say("=" * 78)
say("A. Calibration against printed constants")
say("=" * 78)


def dbl(fun, a, b, glo, ghi, n=160):
    x, w = gl_nodes(a, b, n)
    tot = 0.0
    for xi, wi in zip(x, w):
        l, h = glo(xi), ghi(xi)
        if h > l:
            y, wy = gl_nodes(l, h, 64)
            tot += wi * float(np.sum(wy * fun(xi, y)))
    return tot


cal = []
g1 = 4 * float(Aminus(0.5 / (4 / 53))) / 0.5
g2 = 4 * float(Aminus(0.5 / (4 / 33))) / 0.5
cal.append(("LL (5.12) g1  = (53/2)e^-g f(53/8)", g1, 14.87710))
cal.append(("LL (5.16) g2  = (33/2)e^-g f(33/8)", g2, 9.11587))
cal.append(("LL (5.40) g3  = 8 log(10/9)", 8 * log(10 / 9), 0.84289))
g8 = 8 * dbl(lambda u, v: 1 / (u * v * (1 - u - v)), 3 / 11, 1 / 3, lambda u: u, lambda u: (1 - u) / 2)
cal.append(("LL (5.42) g8  = 8 x mass(p1p2p3, t1>=3/11)", g8, 0.60962))
t1 = 2 * float(Aminus((4 / 7) / (1 / 12))) / (4 / 7)
cal.append(("LL (6.9)  t1  = 12 e^-g f(48/7)", t1, 6.73680))
tw = PROFILES["TW-LL"]


def tw_dir(t):
    L = tw.single(t)
    return 2 * Aplus(L / (1 / 12)) / L


def seg_int(fun, a, b, brk):
    pts = [a] + [x for x in brk if a < x < b] + [b]
    s = 0.0
    for l, h in zip(pts[:-1], pts[1:]):
        x, w = gl_nodes(l, h, 64)
        s += float(np.sum(w * fun(x)))
    return s


brk = [13 / 84, 2 / 7, 0.29, 1 / 3]
cal.append(("LL (6.19) t4  single marks to x^(1/3)", seg_int(lambda t: tw_dir(t) / t, 1 / 12, 1 / 3, brk), 9.65921))
cal.append(("LL (6.21) t5  single marks to x^(2/7)", seg_int(lambda t: tw_dir(t) / t, 1 / 12, 2 / 7, brk), 8.37847))


def tw_pairf(u, v):
    L = 4 / 7 - u - v
    return 2 * Aminus(L / (1 / 12)) / L / (u * v)


cal.append(("LL (6.23) t6  pairs in [1/12,1/7]^2", dbl(tw_pairf, 1 / 12, 1 / 7, lambda u: u, lambda u: 1 / 7), 0.96223))
cal.append(("LL (6.24) t7  pairs [1/12,1/7]x[1/7,2/7]", dbl(tw_pairf, 1 / 12, 1 / 7, lambda u: 1 / 7, lambda u: 2 / 7), 1.90760))
def tw_pairf_unclipped(u, v):   # formula f_1 used also where s < 2 (as printed in (6.24))
    L = 4 / 7 - u - v
    s = L * 12
    f1 = np.log(np.maximum(s - 1, 1e-300))
    f2 = np.where(s > 4, Aminus(s) - np.log(np.maximum(s - 1, 1e-300)), 0.0)
    return 2 * (f1 + f2) / L / (u * v)


cal.append(("   same, f_1 formula kept for s<2 (as printed)",
            dbl(tw_pairf_unclipped, 1 / 12, 1 / 7, lambda u: 1 / 7, lambda u: 2 / 7), 1.90760))
cal.append(("LL (6.35) t3  = 2(log(4/3)+1/4)", 2 * (log(4 / 3) + 0.25), 1.07537))
t8 = 2 * dbl(lambda u, v: 1 / (u * v * (1 - u - v) * ((2 + v) / 4)), 2 / 7, 1 / 3, lambda u: u, lambda u: (1 - u) / 2)
cal.append(("LL (6.33) t8  switched, level (2+v)/4", t8, 0.16037))
for nm, mine, theirs in cal:
    say("  %-44s %10.5f   printed %9.5f   diff %+.1e" % (nm, mine, theirs, mine - theirs))
OUT["calibration"]["constants"] = [{"name": a, "computed": b, "printed": c} for a, b, c in cal]

say("")
say("Two-term transfer  D_b >= c - K log(1/b)   =>   b* = exp(-c/K),  alpha* = 1 + b*")
c_LL = (0.00172 + 4 * 0.84289) / 4
rows = [
    ("Li--Liu 12-term weight, (5.51)", c_LL, 8.0, 1.9),
    ("Wu 0.899 with switched price 8", 0.899, 8.0, 1.894),
    ("GLLSY Prop. 2.2 / Prop. 2.3 (eight bands)", 2.0598778693902087 + 3.6159e-6 - 2e-8, K_GLLSY, 1.737365562),
    ("GLLSY (8) (twelve bands, W<=18)", 2.30338140, 6.66120, 1.7077),
]
tr = []
for nm, c, K, pr in rows:
    bs = math.exp(-c / K)
    say("  %-44s c=%.6f K=%.6f  alpha*=%.6f   stated %.9g" % (nm, c, K, 1 + bs, pr))
    tr.append({"name": nm, "c": c, "K": K, "alpha_star": 1 + bs, "stated": pr})
say("  Li--Liu: constant needed at alpha=1.9 is 8 log(10/9) = %.4f (printed 0.8429)" % (8 * log(10 / 9)))


def tw_sector(b):
    return 2 * (log(1 / b) + 1 - b)


def root_bis(f, lo, hi):
    for _ in range(60):
        m = 0.5 * (lo + hi)
        if f(m) > 0:
            hi = m
        else:
            lo = m
    return hi


c_tw = (0.14488 + 4 * 1.07537) / 4
tw_rows = [("Li--Liu twin weight, (6.49)", c_tw, 1.75), ("Cai 1.13 with Li--Liu sector bound", 1.13, None),
           ("Wu 1.104 with Li--Liu sector bound", 1.104, None)]
say("Twin primes: D_b >= c - 2(log(1/b)+1-b)   (sector priced with level 1-t, Li--Liu (6.35))")
for nm, c, pr in tw_rows:
    bs = root_bis(lambda b: c - tw_sector(b), 0.5, 1.0)
    say("  %-44s c=%.5f  alpha*=%.5f   stated %s" % (nm, c, 1 + bs, pr))
    tr.append({"name": nm, "c": c, "alpha_star": 1 + bs, "stated": pr})
OUT["calibration"]["transfer"] = tr

# ----------------------------------------------------------------------------------------
# B. band weights as a linear programme
# ----------------------------------------------------------------------------------------
say("")
say("=" * 78)
say("B. Band weights: fixed weight versus LP optimum, with per-band choice of bound")
say("=" * 78)
BGRID = [0.60, 0.65, 0.70, 0.75, 0.80, 0.84, 0.88, 0.90, 0.92, 0.94, 0.96, 0.98, 1.0]


def run_profile(key, alpha0, coarse):
    prof = PROFILES[key]
    t0 = time.time()
    m = Model(prof, alpha0, coarse)
    say("")
    say("[%s] %s ; alpha0 = %.5f ; %d marked bands ; %d pair marks ; %d patterns of rank >= 3 (%.1fs)"
        % (key, prof.note, alpha0, m.M, len(m.pairs), len(m.pats), time.time() - t0))
    # mass check: sum over ranks of masses = w(1/alpha0)/alpha0
    tot = 1.0 + m.mass2 + m.mass3
    ref = float(wbuch(1 / alpha0)) / alpha0
    say("    mass check  1 + rank2 + rank>=3 = %.5f   w(1/a0)/a0 = %.5f" % (tot, ref))
    say("    root term = %.5f" % m.root)
    # fixed weight: phi = 1/2 below N^(1/3), no pair marks
    phi_fix = np.array([0.5 if m.edges[i + 1] <= 1 / 3 + 1e-9 else 0.0 for i in range(m.M)])
    psi0 = np.zeros(len(m.pairs))
    # fixed weight uses direct sieve only (classical)
    Usave = m.U.copy()
    m.U = m.Udir.copy()
    fix = [m.value_fixed(phi_fix, psi0, b) for b in BGRID]
    b_fix = root_bis(lambda b: m.value_fixed(phi_fix, psi0, b), 0.5, 1.0) if fix[-1] > 0 else float("nan")
    m.U = Usave
    say("    fixed weight (1/2 below N^(1/3), direct sieve):   c(b=1) = %.5f   threshold alpha = %s"
        % (fix[-1], "%.5f" % (1 + b_fix) if b_fix == b_fix else "none"))
    res = {"alpha0": alpha0, "edges": m.edges, "root": m.root, "n_patterns": len(m.pats),
           "mass_check": [tot, ref], "bgrid": BGRID, "fixed_curve": fix, "fixed_threshold_b": b_fix,
           "U_direct": m.Udir.tolist(), "U_switched": m.Usw.tolist(), "frac_switched": m.frac_sw.tolist()}
    for tag, pon in (("lp_nopairs", False), ("lp", True)):
        curve = [m.solve(b, pon)[0] for b in BGRID]
        bs = m.threshold(pon)
        v, phi, psi = m.solve(bs + 1e-6, pon)
        say("    LP optimum%s:   c(b=1) = %.5f   threshold alpha = %.5f"
            % (" (single marks only)" if not pon else " (single + pair marks) ", curve[-1], 1 + bs))
        res[tag] = {"curve": curve, "threshold_b": bs, "phi": phi.tolist(),
                    "psi": {"%d,%d" % pr: float(x) for pr, x in zip(m.pairs, psi) if x > 1e-9}}
    phi = np.array(res["lp"]["phi"])
    psi = res["lp"]["psi"]
    if psi:
        say("    pair marks: " + ", ".join("psi[%s]=%.3f" % kv for kv in sorted(psi.items())))
    Wp = m.weights_of_patterns(np.array(res["lp"]["phi"]),
                               np.array([psi.get("%d,%d" % pr, 0.0) for pr in m.pairs]))
    pos = Wp > 1e-9
    res["switch_cost"] = float(m.price @ np.maximum(Wp, 0))
    res["mark_cost"] = float(np.array(res["lp"]["phi"]) @ m.U)
    res["pair_gain"] = float(np.array([psi.get("%d,%d" % pr, 0.0) for pr in m.pairs]) @ m.P) if len(m.pairs) else 0.0
    res["max_pattern_weight"] = float(Wp.max())
    say("    balance at the threshold: root %.4f - marks %.4f + pairs %.4f - switched(Omega>=3) %.4f ; "
        "%d of %d patterns have W>0, max W = %.3f"
        % (m.root, res["mark_cost"], res["pair_gain"], res["switch_cost"], int(pos.sum()), len(Wp), Wp.max()))
    say("    optimal single-mark coefficients at the threshold (band, phi, cheaper bound):")
    for i in range(m.M):
        pol = "switched" if m.frac_sw[i] > 0.5 else "direct"
        if phi[i] > 1e-9 or m.edges[i] >= 0.38:
            say("      [%.4f, %.4f)  phi = %.4f   direct %.3f  switched %.3f  -> %s"
                % (m.edges[i], m.edges[i + 1], phi[i], m.Udir[i], m.Usw[i], pol))
    # bang-bang check on the sector
    bs = res["lp"]["threshold_b"]
    tb = bs / (1 + bs)
    insec = [phi[i] for i in range(m.M) if m.edges[i] >= tb - 1e-9]
    say("    weights 1 - phi on the excluded sector t > tau_b = %.4f : max phi = %.2e"
        % (tb, max(insec) if insec else 0.0))
    res["sector_max_phi"] = float(max(insec)) if insec else 0.0
    say("    time %.1fs" % (time.time() - t0))
    return res


# scan of the roughness exponent alpha0 (LP with single + pair marks)
say("")
say("Scan of alpha0 (LP optimum, single + pair marks): constant at b=1 and threshold")
OUT["scan"] = {}
BEST = {}
for key, lst in (("GB-BV", [1 / 10, 1 / 12, 1 / 13.27, 1 / 14, 1 / 15]),
                 ("TW-LL", [1 / 10, 1 / 11, 1 / 12, 1 / 13])):
    OUT["scan"][key] = []
    for a0 in lst:
        if time.time() - T0 > 110:
            say("  (scan stopped: time budget)")
            break
        t0 = time.time()
        m = Model(PROFILES[key], a0, 0.03)
        c1 = m.solve(1.0)[0]
        bs = m.threshold()
        say("  %-6s alpha0 = 1/%-5.2f patterns %6d   c(b=1) = %.5f   threshold alpha = %.5f   (%.1fs)"
            % (key, 1 / a0, len(m.pats), c1, 1 + bs, time.time() - t0))
        OUT["scan"][key].append({"alpha0": a0, "c1": c1, "threshold_b": bs, "n_patterns": len(m.pats)})
        if key not in BEST or bs < BEST[key][1]:
            BEST[key] = (a0, bs)

OUT["profiles"]["GB-BV-classical"] = run_profile("GB-BV", 0.10, 0.03)
OUT["profiles"]["GB-BV"] = run_profile("GB-BV", BEST["GB-BV"][0], 0.03)
OUT["profiles"]["TW-LL"] = run_profile("TW-LL", BEST["TW-LL"][0], 0.03)
OUT["profiles"]["GB-PROJ"] = run_profile("GB-PROJ", 0.09, 0.03)

say("")
say("=" * 78)
say("Summary (floating point)")
say("=" * 78)
for k, r in OUT["profiles"].items():
    say("  %-8s fixed alpha %s | LP alpha %.5f | LP constant at b=1: %.5f"
        % (k, ("%.5f" % (1 + r["fixed_threshold_b"])) if r["fixed_threshold_b"] == r["fixed_threshold_b"] else "none ",
           1 + r["lp"]["threshold_b"], r["lp"]["curve"][-1]))
say("  literature: Goldbach 1.9 (Li--Liu), 1.699998 (GLLSY preprint); twin 1.75 (Li--Liu), 1.67293 / 1.67440 (Zenodo)")
say("  total time %.1fs" % (time.time() - T0))
OUT["seconds"] = time.time() - T0
with open(os.path.join(HERE, "goldbach_1_plus_alpha_opt.json"), "w", encoding="utf-8") as fh:
    json.dump(OUT, fh, indent=1)
with open(os.path.join(HERE, "goldbach_1_plus_alpha_opt.log"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(LOG) + "\n")
