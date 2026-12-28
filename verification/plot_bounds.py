"""Figure 1: proved bounds on H_alpha, (a) on [1, 2] with earlier bounds, (b) on ]0, 2] in logarithmic scale."""
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import gamma, gammaln, ndtr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / "paper"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else PAPER / "figures" / "bounds.pdf"
BLUE, ORANGE, GREY = "#1f4e8c", "#c8590b", "#8a8a8a"
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def column(name):
    with (HERE / name).open() as f:
        return {float(r[0]): float(r[3]) for r in csv.reader(f)}


known, low_new, high_new = read("known-values.csv"), column("new-lower.csv"), column("new-upper.csv")
right = np.array([(a, max(float(r["lower"]), low_new.get(a, 0)), min(float(r["upper"]), high_new.get(a, 9)))
                  for r in known if (a := float(r["alpha"])) >= 1])
right[-1] = 2, math.pi ** -.5, math.pi ** -.5
sim = np.array([(float(r["alpha"]), float(r["estimate"])) for r in known
                if r["estimate"] and float(r["alpha"]) not in (1.0, 2.0)])


def wills_one(t):
    """Finite-horizon constant H_1(t)."""
    return (t + 2) * ndtr(np.sqrt(t / 2)) + np.sqrt(t / math.pi) * np.exp(-t / 4)


def earlier_bounds(a):
    """Michna's lower bound; smaller of the time-change and Debicki-Kisowski upper bounds."""
    t = np.logspace(-8, 8, 40001)
    time_change = np.min((wills_one(t) - 1) / t ** (1 / a))
    product = np.min(wills_one((2 - a) * t) * (1 + t * math.sqrt((a - 1) / math.pi)) / t)
    return a, a / (2 ** (2 + 2 / a) * gamma(1 / a)), min(time_change, product)


earlier = np.array([earlier_bounds(a) for a in np.r_[1, 1 + np.logspace(-5, -1.3, 40), np.linspace(1.055, 1.9, 150),
                                                    2 - np.logspace(-1, -7, 150), 2]])
# below 0.1: closed-form lower bound and (21.23 alpha)^(1/alpha); from 0.1 on: certified values
grid = np.linspace(0.02, 0.0995, 200)
low = np.exp(0.5 * math.log(math.pi) - math.log(4) - math.log(4) / grid - gammaln(1 / grid + 0.5))
left = np.vstack([np.column_stack([grid, low, (21.23 * grid) ** (1 / grid)]),
                  [[float(r[k]) for k in ("alpha", "lower", "upper")] for r in read("small-alpha-bounds.csv")]])


def band(ax, part, labels=True):
    ax.fill_between(part[:, 0], part[:, 1], part[:, 2], color=BLUE, alpha=.18, lw=0)
    ax.plot(part[:, 0], part[:, 2], color=ORANGE, lw=1.7, ls="--", label="upper bound" if labels else None)
    ax.plot(part[:, 0], part[:, 1], color=BLUE, lw=1.7, label="lower bound" if labels else None)


fig, (p, q) = plt.subplots(1, 2, figsize=(8.8, 4.0))
p.plot(earlier[:, 0], earlier[:, 2], color=GREY, lw=1.3, ls=(0, (1, 1.2)), label="earlier bounds")
p.plot(earlier[:, 0], earlier[:, 1], color=GREY, lw=1.3, ls=(0, (1, 1.2)))
band(p, right)
x = np.linspace(1, 2, 200)
p.plot(x, 1 / gamma(1 / x), color="#111111", lw=1, label=r"$1/\Gamma(1/\alpha)$")
p.set(xlim=(.98, 2.02), ylim=(0, 1.85), ylabel=r"$\mathcal{H}_\alpha$")
p.set_xticks([1, 1.25, 1.5, 1.75, 2])
band(q, left)
band(q, right, False)
q.set(yscale="log", xlim=(0, 2.04), ylim=(1e-24, 1e6))
q.set_yticks([10.0 ** k for k in range(-24, 7, 6)])
q.set_xticks([0, .5, 1, 1.5, 2])
q.minorticks_off()
for ax, title in ((p, r"(a) $1\leq\alpha\leq2$"), (q, r"(b) $0<\alpha\leq2$, logarithmic scale")):
    ax.plot(*sim[sim[:, 0] >= ax.get_xlim()[0]].T, "o", ms=2.6, color="#111111", label="simulated values")
    ax.plot([1, 2], [1, math.pi ** -.5], "D", ms=5.5, mfc="white", mec="#111111", label="exact values", clip_on=False)
    ax.set_title(title, fontsize=10.5)
    ax.set_xlabel(r"$\alpha$")
    ax.grid(alpha=.25, lw=.6)
fig.tight_layout(w_pad=2, rect=(0, .055, 1, 1))
fig.legend(*p.get_legend_handles_labels(), loc="lower center", ncols=6, frameon=False, fontsize=9, columnspacing=1.3)
fig.savefig(OUT, dpi=200)
