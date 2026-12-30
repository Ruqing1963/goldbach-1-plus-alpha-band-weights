# -*- coding: utf-8 -*-
"""
check_pattern_mass_identity.py -- numerical check of Lemma 3.11 of Paper 12 and of the remark on
Buchstab's formula after Proposition 3.9.  Floating point; a check, NOT a proof.
The proof of Lemma 3.11 in the paper is analytic (symmetry of the measure and the delay equation
of Buchstab's function); nothing in the paper depends on this script.

Lemma 3.11: for a partition of [alpha0, 1) into bands, a band J = [c, c') with c' <= 1/2 and a
bounded function K on J,

      sum_{|P| >= 2} n_J(P) pi_P^(J)  =  int_J K(t) (1/alpha0) w((1 - t)/alpha0) dt/t ,

where P runs over the patterns (multisets of bands), pi_P^(J) is the pattern mass of Section 3.2
with the extra factor K(t_j) for one variable t_j in the band J (so pi_P^(J) = mu_P for K = 1) and
w is Buchstab's function.

Part 1.  K = 1.  The left side is computed by enumerating all patterns and convolving the band
         densities dt/t on cells of width 1/NN (midpoint rule for all variables but one; the
         last variable, taken in the highest band of the pattern, is eliminated exactly).  The
         right side is computed by integrating w, which is obtained from
         u w(u) = 1 + int_1^{u-1} w.  Two partitions: the eight bands of the weight W* (Table 6)
         and a second one.
Part 2.  The same with a weight K that is not constant, K(t) = 4/(1 - t), and again with K = 1;
         here the eliminated variable is the distinguished one in the band J, so that for K = 1
         this is a second computation of the left side of Part 1.
Part 3.  The series in the proof of the lemma:  sum_{m >= 1} rho_m(v) = w(v/alpha0)/alpha0.
Part 4.  The asymptotic formula Phi(y,z) ~ w(u) y/log z, u = log y/log z, is not uniform down to
         y = z: exact counts of the integers m <= y without prime factor below z, for u near 1
         and for u >= 2.  (Phi(z,z) = 1 for composite z.  The last two columns use the form
         (w(u) y - z)/log z with a second term; with it the relative error is of the order
         1/log z also for u close to 1.)

The differences in Parts 1-3 are discretisation errors of the midpoint rule; they are of the order
of the cell width and are halved when the number of cells is doubled.
Single thread, a few seconds.  Argument: cells per 1/2000 (default 8).
Writes check_pattern_mass_identity.log (default argument) or check_pattern_mass_identity_<arg>.log.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
from math import factorial
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


MULT = int(sys.argv[1]) if len(sys.argv) > 1 else 8
say("check_pattern_mass_identity.py, argument %d (cells of width 1/%d); floating point, not a proof" % (MULT, 2000 * MULT))

# ------------------------------------------------------------------ Buchstab's function
N1 = 20000                                      # mesh 1/N1 in u


def buchstab(umax):
    """w on [1, 1 + ceil(umax)] from u w(u) = 1 + int_1^{u-1} w (trapezoidal rule)."""
    nblk = int(math.ceil(umax))
    npts = nblk * N1 + 1
    u = 1.0 + np.arange(npts) / N1
    w = np.empty(npts)
    integ = np.zeros(npts)                      # integ[i] = int_1^{u_i} w
    w[:N1 + 1] = 1.0 / u[:N1 + 1]
    integ[1:N1 + 1] = np.cumsum((w[:N1] + w[1:N1 + 1]) / 2) / N1
    for m in range(1, nblk):
        lo, hi = m * N1 + 1, (m + 1) * N1 + 1
        w[lo:hi] = (1.0 + integ[lo - N1:hi - N1]) / u[lo:hi]
        integ[lo:hi] = integ[lo - 1] + np.cumsum((w[lo - 1:hi - 1] + w[lo:hi]) / 2) / N1
    return u, w


UGRID, WGRID = buchstab(14.0)


def w_of(x):
    """Buchstab's function, 0 below 1."""
    x = np.asarray(x, dtype=np.float64)
    return np.where(x < 1.0, 0.0, np.interp(x, UGRID, WGRID))


say("Buchstab's function: w(2) = %.8f (exact 0.5), w(3) = %.8f (exact (1+log 2)/3 = %.8f), w(10) = %.8f (e^-gamma = %.8f)"
    % (float(w_of(2.0)), float(w_of(3.0)), (1 + math.log(2)) / 3, float(w_of(10.0)), math.exp(-0.5772156649015329)))


# ------------------------------------------------------------------ pattern masses
class Partition:
    def __init__(self, edges, unit, mult):
        self.edges, self.unit = edges, unit
        self.NN = unit * mult
        self.a0 = edges[0] / unit
        self.LO = [e * mult for e in edges[:-1]]
        self.HI = [e * mult for e in edges[1:]]
        self.nb = len(self.LO)
        # mass of dt/t on the cell [j/NN, (j+1)/NN)
        self.KER = [np.log((np.arange(self.LO[i], self.HI[i]) + 1.0) / np.arange(self.LO[i], self.HI[i]))
                    for i in range(self.nb)]
        self.memo = {}
        self.pats = []
        self._enum(0, [0] * self.nb, 0, 0)

    def _enum(self, i, cnt, smin, smax):
        if i == self.nb:
            if sum(cnt) >= 2 and smin < self.NN < smax:
                self.pats.append(tuple(cnt))
            return
        c = 0
        while smin + c * self.LO[i] < self.NN:
            cnt[i] = c
            self._enum(i + 1, cnt, smin + c * self.LO[i], smax + c * self.HI[i])
            c += 1
        cnt[i] = 0

    def prefix(self, cnt):
        """(offset, array): mass of prod dt/t of the tuples of the multiset cnt, by sum of cell indices."""
        if cnt in self.memo:
            return self.memo[cnt]
        top = max(i for i in range(self.nb) if cnt[i])
        rest = list(cnt); rest[top] -= 1; rest = tuple(rest)
        if sum(rest) == 0:
            res = (self.LO[top], self.KER[top].copy())
        else:
            off, a = self.prefix(rest)
            room = self.NN - (off + self.LO[top])
            if room < 0:
                res = (off + self.LO[top], np.zeros(1))
            else:
                res = (off + self.LO[top], np.convolve(a[:room + 1], self.KER[top][:room + 1])[:room + 1])
        self.memo[cnt] = res
        return res

    def mass(self, cnt, last, K=None):
        """pattern mass with the variable of band `last` eliminated; optional factor K(t_last)."""
        k = sum(cnt)
        rest = list(cnt); rest[last] -= 1
        off, a = self.prefix(tuple(rest))
        J = off + np.arange(len(a))
        tk = self.NN - J - (k - 1) / 2.0        # last variable, in cells (midpoints for the others)
        ok = (tk >= self.LO[last]) & (tk < self.HI[last])
        f = a[ok] * self.NN / tk[ok]
        if K is not None:
            f = f * K(tk[ok] / self.NN)
        m = float(np.sum(f))
        for c in cnt:
            m /= factorial(c)
        return m

    def band(self, i):
        return self.edges[i] / self.unit, self.edges[i + 1] / self.unit


def buchstab_side(c, c1, a0, K=None, npts=200001):
    t = np.linspace(c, c1, npts)
    f = w_of((1.0 - t) / a0) / (a0 * t)
    if K is not None:
        f = f * K(t)
    return float(np.sum((f[:-1] + f[1:]) / 2) * (c1 - c) / (npts - 1))


def part1(name, part):
    tot = [0.0] * part.nb
    allmass = 0.0
    for cnt in part.pats:
        top = max(i for i in range(part.nb) if cnt[i])
        m = part.mass(cnt, top)
        allmass += m
        for i in range(part.nb):
            tot[i] += cnt[i] * m
    say("")
    say("Part 1 (K = 1), %s: alpha0 = %d/%d, band edges /%d = %s" % (name, part.edges[0], part.unit, part.unit, part.edges))
    say("   patterns with |P| >= 2: %d, largest |P| = %d" % (len(part.pats), max(sum(c) for c in part.pats)))
    say("   1 + sum of all pattern masses = %.6f ;  w(1/alpha0)/alpha0 = %.6f" % (allmass + 1.0, float(w_of(1.0 / part.a0)) / part.a0))
    say("   band J              sum n_J(P) mu_P    int_J w((1-t)/a0)/(a0 t) dt    difference")
    worst = 0.0
    for i in range(part.nb):
        c, c1 = part.band(i)
        if c1 > 0.5:
            continue                            # the lemma is stated for bands inside [alpha0, 1/2]
        rhs = buchstab_side(c, c1, part.a0)
        worst = max(worst, abs(tot[i] - rhs) / rhs)
        say("   [%.4f, %.4f)   %14.6f   %14.6f   %+.2e" % (c, c1, tot[i], rhs, tot[i] - rhs))
    say("   largest relative difference: %.1e" % worst)
    return worst


def part2(name, part, K, Kname):
    say("")
    say("Part 2 (%s, distinguished variable eliminated), %s" % (Kname, name))
    say("   band J              sum n_J(P) pi_P^(J)    int_J K w((1-t)/a0)/(a0 t) dt    difference")
    worst = 0.0
    for i in range(part.nb):
        c, c1 = part.band(i)
        if c1 > 0.5:
            continue
        lhs = sum(cnt[i] * part.mass(cnt, i, K) for cnt in part.pats if cnt[i])
        rhs = buchstab_side(c, c1, part.a0, K)
        worst = max(worst, abs(lhs - rhs) / rhs)
        say("   [%.4f, %.4f)   %14.6f   %14.6f   %+.2e" % (c, c1, lhs, rhs, lhs - rhs))
    say("   largest relative difference: %.1e" % worst)
    return worst


PW = Partition([151, 211, 286, 331, 391, 429, 667, 691, 2000], 2000, MULT)
P2 = Partition([200, 360, 600, 1000, 2000], 2000, MULT)
W = []
W.append(part1("partition of W*", PW))
W.append(part1("second partition", P2))
W.append(part2("partition of W*", PW, None, "K = 1"))
W.append(part2("partition of W*", PW, lambda t: 4.0 / (1.0 - t), "K(t) = 4/(1-t)"))
W.append(part2("second partition", P2, lambda t: 4.0 / (1.0 - t), "K(t) = 4/(1-t)"))

# ------------------------------------------------------------------ Part 3: the series for w
say("")
say("Part 3: sum_m rho_m(v) against w(v/alpha0)/alpha0, alpha0 = 151/2000")
A0 = 151 / 2000
NN = 2000 * MULT
lo0 = 151 * MULT
ker = np.log((np.arange(lo0, NN) + 1.0) / np.arange(lo0, NN))
pref = [None, (lo0, ker.copy())]                # pref[m]: sum of m variables in [alpha0, 1)
m = 1
while (m + 1) * lo0 < NN:
    off, a = pref[m]
    room = NN - (off + lo0)
    pref.append((off + lo0, np.convolve(a[:room + 1], ker[:room + 1])[:room + 1]))
    m += 1
W3 = 0.0
for v in (0.10, 0.20, 0.3455, 0.50, 0.6545, 0.849, 1.0):
    V = v * NN                                  # in cells
    total = 1.0 / v if v >= A0 else 0.0         # rho_1
    for mm in range(2, len(pref) + 1):          # rho_mm: mm-1 variables discretised, the last one exact
        off, a = pref[mm - 1]
        J = off + np.arange(len(a))
        tk = V - J - (mm - 1) / 2.0
        ok = tk >= lo0
        total += float(np.sum(a[ok] * NN / tk[ok])) / factorial(mm)
    exact = float(w_of(v / A0)) / A0
    W3 = max(W3, abs(total - exact) / exact)
    say("   v = %.4f  u = v/alpha0 = %7.4f   sum rho_m = %.6f   w(u)/alpha0 = %.6f   difference %+.2e"
        % (v, v / A0, total, exact, total - exact))
W.append(W3)

# ------------------------------------------------------------------ Part 4: Phi(y,z) near u = 1
say("")
say("Part 4: Phi(y,z) = #{m <= y : no prime factor below z}; the formula w(u) y/log z is not uniform near u = 1")
for z in (50, 100, 200):
    cnt = sum(1 for k in range(1, z + 1) if not any(k % q == 0 for q in range(2, z)))
    say("   y = z = %d (composite): Phi(z,z) = %d, w(1) z/log z = %.3f" % (z, cnt, z / math.log(z)))
Y = 2000000
spf = np.zeros(Y + 1, dtype=np.int32)           # smallest prime factor
for p in range(2, int(Y ** 0.5) + 1):
    if spf[p] == 0:
        blk = spf[p * p::p]
        blk[blk == 0] = p
idx = np.arange(Y + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]                   # primes (and 0, 1) get themselves
say("   y = %d:" % Y)
say("       u          z   Phi(y,z)   w(u) y/log z    ratio   (w(u) y - z)/log z    ratio")
for u in (1.0, 1.02, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0):
    z = Y ** (1.0 / u)
    phi = 1 + int(np.count_nonzero(spf[2:] >= z))               # m = 1 is counted
    main = float(w_of(u)) * Y / math.log(z)
    corr = (float(w_of(u)) * Y - z) / math.log(z)
    say("   %5.2f %10.1f %10d %14.1f %8.4f %19.1f %8s"
        % (u, z, phi, main, phi / main, corr, ("%.4f" % (phi / corr)) if corr > 0 else "-"))

say("")
say("largest relative differences, Parts 1-3: " + ", ".join("%.1e" % x for x in W))
say("time %.1fs" % (time.time() - T0))
name = "check_pattern_mass_identity.log" if MULT == 8 else "check_pattern_mass_identity_%d.log" % MULT
open(os.path.join(HERE, name), "w", encoding="utf-8").write("\n".join(LOG) + "\n")
