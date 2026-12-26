# -*- coding: utf-8 -*-
"""
verify_constant_enclosure.py -- independent check of the level-1/2 constant of Paper 12.

Shares no code with goldbach_1_plus_alpha_opt.py.  It takes ONE explicit weight with rational
band edges and rational coefficients and computes a guaranteed LOWER bound for

   Lambda_1 = 8 A_-(1/(2 a0)) - sum_i phi_i U_i + sum psi_ij P_ij - 8 sum_{|P|>=3} mu_P [W_P]_+

Every term is bounded on the safe side:
  * A_+, A_- : monotone step enclosures of the delay equations (mesh 1e-5);
  * U_i (upper), P_ij (lower): cellwise bounds, each factor at its worst endpoint;
  * mu_P (upper): all variables but one are discretised on cells of width 1/NN (band edges are
    multiples of the cell width), the last variable is eliminated exactly and 1/t_k is taken at
    its largest possible value; cells that may or may not meet the last band are all counted.
Rounding: every sum has non-negative terms only, so the floating-point error of a sum of n terms
is at most n*2^-53 relative; each result is moved by a factor 1 +- 1e-9 in the safe direction.
The factor also has to cover the delay recursion, the nested convolutions, the conversion of
arguments to mesh indices (one extra mesh cell is taken there) and the final additions; the
budget is written out before the final result below and in the paper.  Printed end points are
rounded outward.
This is an enclosure with a-priori rounding bounds, not an operation-by-operation interval library.
The proof in the paper refers to the default argument 32; other arguments (e.g. 48) are runs of
the same program and serve as a robustness check only.

What it does NOT check: the inequality D_{1,2}(N) >= (Lambda_1 - eps) H_N itself (Theorem 1.1(i)).
Single thread.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, json, math
from fractions import Fraction as Fr
from math import factorial, comb
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
PAD = 1e-9
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


# ------------------------------------------------------------------ the weight (exact data)
UNIT = 2000                                     # band edges are multiples of 1/2000
EDGE = [151, 211, 286, 331, 391, 429, 667, 691, 2000]      # last band [691/2000, 1) is unmarked
PHI = [Fr(5, 8), Fr(5, 8), Fr(5, 8), Fr(5, 8), Fr(1, 2), Fr(3, 8), Fr(1, 4), Fr(0)]
PSI = {(0, 0): Fr(1, 4), (0, 1): Fr(1, 4), (0, 2): Fr(1, 4), (0, 3): Fr(1, 4), (0, 4): Fr(1, 8),
       (1, 1): Fr(1, 4), (1, 2): Fr(1, 4), (1, 3): Fr(1, 4), (1, 4): Fr(1, 8),
       (2, 2): Fr(1, 4), (2, 3): Fr(1, 4)}
A0 = Fr(EDGE[0], UNIT)
NB = len(EDGE) - 1
MULT = int(sys.argv[1]) if len(sys.argv) > 1 else 32
NN = UNIT * MULT                                # cells of width 1/NN for the pattern masses
say("weight: alpha0 = %s, band edges /2000 = %s" % (A0, EDGE))
say("        phi = %s" % [str(x) for x in PHI[:-1]])
say("        psi = %s" % {k: str(v) for k, v in PSI.items()})

# ------------------------------------------------------------------ A_+ , A_- enclosures
N1 = 100000                                     # mesh 1e-5 in s
SMAX = 7
npts = SMAX * N1 + 1
s = np.arange(npts) / N1
ApL = np.ones(npts); ApU = np.ones(npts)        # valid on [0,3] as used (A_+ = 1 on [1,3])
AmL = np.zeros(npts); AmU = np.zeros(npts)      # A_- = 0 on [0,2]


def step(lo_src, up_src, m):
    """increments on [m, m+1] of  int g(u-1)/(u-1) du  with g nondecreasing >= 0."""
    i = np.arange(m * N1, (m + 1) * N1)         # cell [s_i, s_{i+1}]
    lo = lo_src[i - N1] / (s[i + 1] - 1.0) / N1
    up = up_src[i + 1 - N1] / (s[i] - 1.0) / N1
    return np.cumsum(lo) * (1 - 1e-11), np.cumsum(up) * (1 + 1e-11)


for m in range(2, SMAX):
    lo, up = step(ApL, ApU, m)                  # A_- on [m, m+1] from A_+ on [m-1, m]
    AmL[m * N1 + 1:(m + 1) * N1 + 1] = AmL[m * N1] + lo
    AmU[m * N1 + 1:(m + 1) * N1 + 1] = AmU[m * N1] + up
    if m >= 3:
        lo, up = step(AmL, AmU, m)              # A_+ on [m, m+1] from A_- on [m-1, m]
        ApL[m * N1 + 1:(m + 1) * N1 + 1] = ApL[m * N1] + lo
        ApU[m * N1 + 1:(m + 1) * N1 + 1] = ApU[m * N1] + up
say("check: A_-(4) in [%.9f, %.9f], exact log 3 = %.9f" % (AmL[4 * N1], AmU[4 * N1], math.log(3)))


def Ap_up(x):                                   # upper bound for A_+(x), x >= 1 (uses s<1 -> 1)
    x = np.maximum(x, 1.0)
    return ApU[np.minimum(np.ceil(x * N1 * (1 + 1e-13)).astype(np.int64) + 1, npts - 1)]


def Ap_lo(x):
    x = np.maximum(x, 1.0)
    return ApL[np.maximum(np.floor(x * N1 * (1 - 1e-13)).astype(np.int64) - 1, 0)]


def Am_lo(x):
    return AmL[np.clip(np.floor(x * N1 * (1 - 1e-13)).astype(np.int64) - 1, 0, npts - 1)]


def Am_up(x):
    return AmU[np.clip(np.ceil(x * N1 * (1 + 1e-13)).astype(np.int64) + 1, 0, npts - 1)]


a0 = float(A0)
s0 = 0.5 / a0
root_lo = 8 * float(Am_lo(np.array([s0]))[0]) * (1 - PAD)
root_up = 8 * float(Am_up(np.array([s0]))[0]) * (1 + PAD)
say("root 8 A_-(%.6f) in [%.7f, %.7f]" % (s0, root_lo, root_up))

# ------------------------------------------------------------------ single marks (upper bounds)
NT = 500                                        # cells of width 1/(2000*NT) = 1e-6
U_up, U_lo = [], []
for i in range(NB - 1):
    k = np.arange(EDGE[i] * NT, EDGE[i + 1] * NT)
    a = k / (UNIT * NT); b = (k + 1) / (UNIT * NT)
    lg_up = (b - a) / a; lg_lo = (b - a) / b    # bounds for log(b/a)
    up = Ap_up((0.5 - a) / a0) * 4.0 / (0.5 - b) * lg_up
    lo = Ap_lo((0.5 - b) / a0) * 4.0 / (0.5 - a) * lg_lo
    U_up.append(float(np.sum(up)) * (1 + PAD)); U_lo.append(float(np.sum(lo)) * (1 - PAD))
marks_up = sum(float(PHI[i]) * U_up[i] for i in range(NB - 1)) * (1 + PAD)
marks_lo = sum(float(PHI[i]) * U_lo[i] for i in range(NB - 1)) * (1 - PAD)
say("single marks sum phi_i U_i in [%.7f, %.7f]" % (marks_lo, marks_up))

# ------------------------------------------------------------------ pair marks (lower bounds)
NPAIR = 1200
pairs_lo = pairs_up = 0.0
for (i, j), psi in PSI.items():
    eu = np.linspace(EDGE[i] / UNIT, EDGE[i + 1] / UNIT, NPAIR + 1)
    ev = np.linspace(EDGE[j] / UNIT, EDGE[j + 1] / UNIT, NPAIR + 1)
    ul, uh = eu[:-1][:, None], eu[1:][:, None]
    vl, vh = ev[:-1][None, :], ev[1:][None, :]
    Lmin = 0.5 - uh - vh; Lmax = 0.5 - ul - vl
    lo = 4.0 * Am_lo(np.maximum(Lmin, 0) / a0 * (1 - 1e-12)) / Lmax * ((uh - ul) / uh) * ((vh - vl) / vh)
    up = 4.0 * Am_up(Lmax / a0 * (1 + 1e-12)) / np.maximum(Lmin, 1e-9) * ((uh - ul) / ul) * ((vh - vl) / vl)
    if i == j:
        iu, iv = np.indices(lo.shape)
        lo = np.where(iu < iv, lo, 0.0)
        up = np.where(iu <= iv, up, 0.0)
    pairs_lo += float(psi) * float(np.sum(lo)) * (1 - PAD)
    pairs_up += float(psi) * float(np.sum(up)) * (1 + PAD)
say("pair marks sum psi_ij P_ij in [%.7f, %.7f]" % (pairs_lo, pairs_up))

# ------------------------------------------------------------------ patterns with positive weight
LO = [e * MULT for e in EDGE[:-1]]              # in cells
HI = [e * MULT for e in EDGE[1:]]
pats = []


def enum(i, cnt, smin, smax):
    if i == NB:
        k = sum(cnt)
        if k >= 3 and smin < NN < smax:
            w = Fr(1) - sum(PHI[a] * cnt[a] for a in range(NB))
            for (a, b), v in PSI.items():
                w += v * (comb(cnt[a], 2) if a == b else cnt[a] * cnt[b])
            pats.append((tuple(cnt), w))
        return
    c = 0
    while smin + c * LO[i] < NN:
        cnt[i] = c
        enum(i + 1, cnt, smin + c * LO[i], smax + c * HI[i])
        c += 1
    cnt[i] = 0


enum(0, [0] * NB, 0, 0)
pos = [(c, w) for c, w in pats if w > 0]
say("patterns of rank >= 3 meeting sum t = 1: %d ; with W > 0: %d ; max W = %s ; max rank with W>0: %d"
    % (len(pats), len(pos), max(w for _, w in pos), max(sum(c) for c, _ in pos)))

# kernels: mass of dt/t on each cell, upper and lower bounds
KER = []
for i in range(NB):
    j = np.arange(LO[i], HI[i], dtype=np.float64)
    KER.append((1.0 / j, 1.0 / (j + 1.0)))      # (b-a)/a >= log(b/a) >= (b-a)/b
memo = {}


def prefix(cnt):
    """(offset, upper array, lower array) of the distribution of the index sum of the tuple cnt."""
    if cnt in memo:
        return memo[cnt]
    top = max(i for i in range(NB) if cnt[i])
    rest = list(cnt); rest[top] -= 1; rest = tuple(rest)
    ku, kl = KER[top]
    if sum(rest) == 0:
        res = (LO[top], ku.copy(), kl.copy())
    else:
        off, au, al = prefix(rest)
        room = NN - (off + LO[top])             # index sums above NN cannot be completed
        if room < 0:
            res = (off + LO[top], np.zeros(1), np.zeros(1))
        else:
            au2 = np.convolve(au[:room + 1], ku[:room + 1])[:room + 1] * (1 + 1e-11)
            al2 = np.convolve(al[:room + 1], kl[:room + 1])[:room + 1] * (1 - 1e-11)
            res = (off + LO[top], au2, al2)
    memo[cnt] = res
    return res


def mass_bounds(cnt):
    k = sum(cnt)
    top = max(i for i in range(NB) if cnt[i])
    rest = list(cnt); rest[top] -= 1
    off, au, al = prefix(tuple(rest))
    J = off + np.arange(len(au))
    # real partial sum S in [J, J+k-1] cells ; t_k = NN - S (cells)
    tmin = NN - J - (k - 1); tmax = NN - J
    hit = (tmax >= LO[top]) & (tmin < HI[top])
    up = float(np.sum(au[hit] * NN / np.maximum(tmin[hit], LO[top])))
    ins = (tmin >= LO[top]) & (tmax <= HI[top])
    lo = float(np.sum(al[ins] * NN / tmax[ins]))
    mult = 1
    for c in cnt:
        mult *= factorial(c)
    return lo / mult * (1 - PAD), up / mult * (1 + PAD)


sw_up = sw_lo = 0.0
by_rank = {}
for cnt, w in sorted(pos, key=lambda x: sum(x[0])):
    lo, up = mass_bounds(cnt)
    sw_up += 8 * float(w) * up
    sw_lo += 8 * float(w) * lo
    r = sum(cnt)
    by_rank[r] = by_rank.get(r, 0.0) + 8 * float(w) * up
sw_up *= (1 + PAD); sw_lo *= (1 - PAD)
say("switched term 8 sum mu_P [W_P]_+ in [%.7f, %.7f]   (cells 1/%d)" % (sw_lo, sw_up, NN))
say("   upper bound by rank: " + ", ".join("%d: %.4f" % (r, v) for r, v in sorted(by_rank.items())))

# ------------------------------------------------------------------ result
L_lo = root_lo - marks_up + pairs_lo - sw_up
L_up = root_up - marks_lo + pairs_up - sw_lo
# Printed end points are rounded OUTWARD to six decimals (floor for the lower end, ceil for the
# upper end); "%.6f" alone rounds to nearest and may print a lower end that is too large.
# Rounding budget (see the paper, Section 4.1): the relative rounding error of each of the four
# terms is below 3e-10 (delay recursion: 5 levels of cumulative sums of 1e5 terms; pattern masses:
# at most 11 nested convolutions of at most NN terms; cell sums of at most 1.44e6 terms), which is
# covered by the factor 1 +- PAD = 1 +- 1e-9 applied to each term; the three final additions
# contribute at most 1e-14 absolutely.  The outward rounding to six decimals is a further margin.
L_lo6 = math.floor(L_lo * 1e6) / 1e6
L_up6 = math.ceil(L_up * 1e6) / 1e6
say("")
say("Lambda_1(weight): program end points [%.10f, %.10f]" % (L_lo, L_up))
say("Lambda_1(weight) in [%.6f, %.6f]   (rounded outward)" % (L_lo6, L_up6))
say("guaranteed lower bound: Lambda_1 >= %.6f   (Wu 2008: 0.899; first engine, float: 0.9385)" % L_lo6)
if L_lo > 0:
    b = math.exp(-L_lo6 / 8)
    b6 = math.ceil(b * (1 + 1e-9) * 1e6) / 1e6
    say("since phi = 0 above N^0.3455, Lambda_b = Lambda_1 - 8 log(1/b) for b >= 0.53; positive for b >= %.6f, alpha >= %.6f"
        % (b6, 1 + b6))
    say("margin at b = 0.8897: Lambda_b >= %.6f" % (math.floor((L_lo6 - 8 * math.log(1 / 0.8897) * (1 + 1e-12)) * 1e6) / 1e6))
say("time %.1fs" % (time.time() - T0))
json.dump({"alpha0": str(A0), "edges_over_2000": EDGE, "phi": [str(x) for x in PHI],
           "psi": {"%d,%d" % k: str(v) for k, v in PSI.items()}, "cells": NN,
           "root": [root_lo, root_up], "marks": [marks_lo, marks_up], "pairs": [pairs_lo, pairs_up],
           "switched": [sw_lo, sw_up], "Lambda1": [L_lo, L_up], "Lambda1_outward_6dp": [L_lo6, L_up6],
           "n_patterns": len(pats), "n_positive_patterns": len(pos),
           "seconds": time.time() - T0},
          open(os.path.join(HERE, "verify_constant_enclosure_%d.json" % MULT), "w"), indent=1)
open(os.path.join(HERE, "verify_constant_enclosure_%d.log" % MULT), "w", encoding="utf-8").write("\n".join(LOG) + "\n")
