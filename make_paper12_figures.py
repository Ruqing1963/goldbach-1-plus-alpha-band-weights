# -*- coding: utf-8 -*-
"""Figures for Paper 12 (vector PDF). Reads goldbach_1_plus_alpha_opt.json. Single thread."""
import os, json, math
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "goldbach_1_plus_alpha_opt.json"), encoding="utf-8"))
P = D["profiles"]
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42})
INK, BLUE, RED, GREY = "#1a1a1a", "#2a5d9f", "#b5432e", "#8a8a8a"

# ------------------------------------------------------------------ fig 1
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True, gridspec_kw={"width_ratios": [1.45, 1.0]})
gb = [("Chen\n1966/73", 2.0, "o"), ("Li--Liu\n6/2026", 1.9, "o"), ("Chan\n11/2026", 1.74816865, "s"),
      ("Su--ChatGPT\n11/2026", 1.73808, "s"), ("Zhu\n2026", 1.70845, "s"),
      ("GLLSY\n12/2026", 1.699998, "o")]
tw = [("Chen\n1973", 2.0, "o"), ("Li--Liu\n6/2026", 1.75, "o"), ("Wei\n2026", 1.67440, "s"),
      ("Zhu\n2026", 1.67293, "s")]
for a, data, ttl, mine, lab in ((ax[0], gb, r"Proposition $(1+\alpha)$", 1 + P["GB-BV"]["lp"]["threshold_b"],
                                 "band-weight programme,\nlevel $1/2$ only (numerical)"),
                                (ax[1], tw, r"Proposition $(1-\alpha)$", 1 + P["TW-LL"]["lp"]["threshold_b"],
                                 "band-weight programme,\nLi--Liu levels (numerical)")):
    xs = np.arange(len(data))
    ys = [d[1] for d in data]
    a.step(xs, ys, where="post", color=GREY, lw=0.8)
    for x, (nm, y, mk) in zip(xs, data):
        a.plot(x, y, mk, color=INK if mk == "o" else "white", mec=INK, ms=5, zorder=3)
        a.annotate(("%.8f" % y).rstrip("0").rstrip("."), (x, y), textcoords="offset points", xytext=(-2, 6 if x % 2 == 0 else -11), fontsize=7, ha="right" if x == len(data) - 1 else "left")
    a.axhline(mine, color=BLUE, lw=0.9, ls="--")
    a.text(0.98, 0.97, "%s: %.4f" % (lab, mine), transform=a.transAxes, ha="right", va="top", fontsize=7.5, color=BLUE)
    a.set_xticks(xs)
    a.set_xticklabels([d[0] for d in data], fontsize=7)
    a.set_title(ttl, fontsize=9.5)
    a.set_ylim(1.6, 2.12); a.set_xlim(-0.4, len(data) - 0.4)
    a.axhline(1.0, color=GREY, lw=0.4)
ax[0].set_ylabel(r"exponent $\alpha$")
ax[0].plot([], [], "o", color=INK, ms=5, label="journal or arXiv")
ax[0].plot([], [], "s", color="white", mec=INK, ms=5, label="other preprint servers / notes")
ax[0].legend(loc="lower left", fontsize=7, frameon=False, bbox_to_anchor=(0.0, 0.0))
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig1_alpha_history.pdf"))
plt.close(fig)

# ------------------------------------------------------------------ fig 2
R = P["GB-BV"]
b = R["lp"]["threshold_b"]
tb = b / (1 + b)
e = R["edges"]
phi = R["lp"]["phi"]
fs = R["frac_switched"]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1.0, 1.15]})
a = ax[0]
a.add_patch(Polygon([[0, 0], [tb, 1 - tb], [0, 1]], closed=True, fc="#e6edf5", ec="none"))
a.add_patch(Polygon([[0, 0], [0.5, 0.5], [tb, 1 - tb]], closed=True, fc="#e9c8b8", ec="none"))
a.plot([0, 0.5], [0, 0.5], color=INK, lw=0.7)
a.plot([0, 0.5], [1, 0.5], color=INK, lw=0.7)
a.plot([0, tb], [0, 1 - tb], color=RED, lw=1.0)
a.plot([tb], [1 - tb], "+", color=INK, ms=8)
a.text(0.05, 0.62, r"$\beta_1<(\alpha-1)\beta_2$" + "\n(admissible)", fontsize=8)
a.text(0.335, 0.47, "excluded\nsector", fontsize=7.5, color=RED, ha="center")
a.text(0.30, 0.78, r"$\beta_1+\beta_2=1$", fontsize=8, rotation=-38)
a.text(0.27, 0.20, r"$\beta_1=\beta_2$", fontsize=8, rotation=38)
a.text(0.16, 0.36, r"$\beta_1=(\alpha-1)\beta_2$", fontsize=8, rotation=52, color=RED)
a.set_xlim(0, 0.62); a.set_ylim(0, 1.02)
a.set_xlabel(r"$\beta_1=\log r/\log N$"); a.set_ylabel(r"$\beta_2=\log q/\log N$")
a.set_title(r"oblique truncation at $\alpha=%.4f$" % (1 + b), fontsize=9)
a = ax[1]
for i in range(len(phi)):
    a.bar(e[i], 1 - phi[i], width=e[i + 1] - e[i], align="edge", fc="#c9d6e6" if fs[i] <= 0.5 else "#e9c8b8",
          ec=INK, lw=0.4)
a.bar(0.5, 1.0, width=0.1, align="edge", fc="white", ec=INK, lw=0.4, hatch="//")
a.axvline(tb, color=RED, lw=1.0)
a.text(tb + 0.006, 1.1, r"$\tau_b$", color=RED, fontsize=9)
a.set_xlim(e[0] - 0.01, 0.6); a.set_ylim(0, 1.2)
a.set_xlabel(r"$\beta_1$ (smaller prime factor of $rq$)")
a.set_ylabel(r"weight $1-\varphi(\beta_1)$")
a.bar([0], [0], fc="#c9d6e6", ec=INK, lw=0.4, label="marked sum: linear sieve cheaper")
a.bar([0], [0], fc="#e9c8b8", ec=INK, lw=0.4, label="marked sum: switching cheaper")
a.legend(loc="upper left", fontsize=7, frameon=False)
a.set_title("optimal weight on the face; cheaper bound per band", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig2_oblique_domain.pdf"))
plt.close(fig)

# ------------------------------------------------------------------ fig 3
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
bg = np.array(R["bgrid"])
bb = np.linspace(0.6, 1.0, 200)
a = ax[0]
a.axhline(0, color=INK, lw=0.5)
a.plot(1 + bg, P["GB-BV-classical"]["fixed_curve"], "-", color=GREY, lw=1.0,
       label=r"fixed weight $\frac{1}{2}$ below $N^{1/3}$, $\alpha_0=\frac{1}{10}$")
a.plot(1 + bg, R["lp"]["curve"], "-", color=BLUE, lw=1.3, label=r"programme optimum, level $\frac{1}{2}$")
a.plot(1 + bb, 0.84332 - 8 * np.log(1 / bb), ":", color=INK, lw=1.0, label="Li--Liu (5.51)")
m8 = (bb >= 2 / 3) & (bb <= 0.76)
a.plot(1 + bb[m8], 2.0598779 - 6.76099103 * np.log(1 / bb[m8]), "--", color=RED, lw=1.0,
       label="GLLSY, eight bands")
a.plot(1 + bb[m8], 2.30338140 - 6.66120 * np.log(1 / bb[m8]), "-.", color=RED, lw=1.0,
       label="GLLSY (8), twelve bands")
a.plot([1.699998], [0], "o", color=RED, ms=4)
a.set_ylim(-1.2, 1.2); a.set_xlim(1.6, 2.0)
a.set_xlabel(r"$\alpha$"); a.set_ylabel(r"$C(\alpha-1)$, units $C_NN/\log^2N$")
a.set_title("Goldbach", fontsize=9.5)
a.legend(fontsize=6.8, frameon=False, loc="upper left")
a = ax[1]
T = P["TW-LL"]
a.axhline(0, color=INK, lw=0.5)
a.plot(1 + bg, T["fixed_curve"], "-", color=GREY, lw=1.0, label=r"fixed weight $\frac{1}{2}$ below $x^{1/3}$")
a.plot(1 + bg, T["lp_nopairs"]["curve"], "--", color=BLUE, lw=0.9, label="programme, single marks")
a.plot(1 + bg, T["lp"]["curve"], "-", color=BLUE, lw=1.3, label="programme, single and pair marks")
a.plot(1 + bb, 1.11159 - 2 * (np.log(1 / bb) + 1 - bb), ":", color=INK, lw=1.0, label="Li--Liu (6.49)")
a.set_ylim(-0.6, 1.3); a.set_xlim(1.6, 2.0)
a.set_xlabel(r"$\alpha$"); a.set_ylabel(r"units $Cx/\log^2 x$")
a.set_title("twin primes, Li--Liu levels", fontsize=9.5)
a.legend(fontsize=6.8, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig3_variational_gain.pdf"))
plt.close(fig)
print("figures written")
