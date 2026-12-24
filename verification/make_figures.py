"""Figures of known values of the Pickands constant: exact, proved and simulated."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gamma

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, AQUA, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "mathtext.fontset": "cm", "font.family": "serif",
                     "font.serif": ["Latin Modern Roman", "cmr10", "DejaVu Serif"], "axes.formatter.use_mathtext": True,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
                     "axes.edgecolor": MUTED, "text.color": INK})
with (HERE / "known-values.csv").open(encoding="utf-8", newline="") as file:
    rows = list(csv.DictReader(file))
number = lambda key: np.array([float(r[key]) if r[key] else np.nan for r in rows])
alpha, lower, upper, dy, low, high = map(number, ("alpha", "lower", "upper", "estimate", "interval_low", "interval_high"))
ENDS = ([1, 2], [1, np.pi ** -.5])


def draw(ax, x, bounds=True, marks=4, ends=8):
    if bounds:
        for part in (alpha < 1, alpha >= 1):
            ax.fill_between(alpha[part], lower[part], upper[part], color=BLUE, alpha=.13, lw=0,
                            label="Proved bounds" if part[-1] else None)
            for y in (lower, upper):
                ax.plot(alpha[part], y[part], color=BLUE, lw=1.1)
    ax.plot(x, 1 / gamma(1 / x), color=ORANGE, lw=1.6, ls=(0, (4, 2)), label=r"$1/\Gamma(1/\alpha)$ (disproved)")
    inside = ~np.isnan(low)
    ax.errorbar(alpha[inside], dy[inside], [(dy - low)[inside], (high - dy)[inside]], fmt="o", color=INK,
                ms=marks - .6, elinewidth=.9, capsize=1.8, label="Simulation, with interval")
    ax.plot(alpha[alpha < 1], dy[alpha < 1], "o", mfc="white", mec=INK, ms=marks, label="Simulation, no interval")
    ax.plot(*ENDS, "D", color=AQUA, mec="white", ms=ends, zorder=2.5 if ends < 8 else 6, label="Exact value")
    ax.grid(axis="y", color="#e4e4e4", lw=.6)
    ax.set_axisbelow(True)
    ax.set_xlabel(r"$\alpha$")


def bounds_figure():
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(7.2, 6.1), layout="constrained")
    draw(a, np.linspace(1, 2, 300))
    a.set(ylim=(.45, 1.25), xlim=(.97, 2.03), ylabel=r"$\mathcal{H}_\alpha$", xticks=[1, 1.25, 1.5, 1.75, 2])
    a.set_title(r"(a) $1\leq\alpha\leq2$", loc="left", fontsize=10)
    draw(b, np.linspace(1.84, 2, 200), ends=5.5)
    b.set(xlim=(1.845, 2.005), ylim=(.555, .69), xticks=[1.85, 1.9, 1.95, 2])
    b.set_title(r"(b) Near $\alpha=2$", loc="left", fontsize=10)
    draw(c, np.linspace(.2, 2, 300), marks=3)
    c.set(yscale="log", ylim=(3e-6, 5e3), xlim=(.15, 2.05), ylabel=r"$\mathcal{H}_\alpha$ (log scale)",
          yticks=[1e-4, 1e-2, 1, 1e2], xticks=[.2, .7, 1, 1.5, 2])
    c.set_title(r"(c) $0.2\leq\alpha\leq2$", loc="left", fontsize=10)
    keep = alpha >= 1
    d.axhline(1, color="#b4b4b4", lw=.9)
    d.plot(alpha[keep], np.where((alpha == 1) | (alpha == 2), 1, upper / lower)[keep], "o-", color=BLUE, ms=3.6, lw=1.4)
    d.set(xlabel=r"$\alpha$", ylabel="upper / lower", ylim=(.9, 2.35), xticks=[1, 1.25, 1.5, 1.75, 2])
    d.grid(axis="y", color="#e4e4e4", lw=.6)
    d.set_title("(d) Ratio of the proved bounds", loc="left", fontsize=10)
    fig.legend(*c.get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False, fontsize=9)
    fig.savefig(HERE.parent / "paper" / "figures" / "known-values.pdf")
    fig.savefig(HERE.parent / "assets" / "known-values.png", dpi=200)


if __name__ == "__main__":
    bounds_figure()
