"""Tables and figures of the paper built from the certified bounds and from the simulations.

Reads known-values.csv, bounds.csv, new-lower.csv, new-upper.csv, interval-certificates.csv, bridge.csv, bridge-mesh.csv.
"""
import csv
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gamma, ndtr

HERE = Path(__file__).resolve().parent
PAPER = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "paper"
BLUE, ORANGE, AQUA, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "mathtext.fontset": "cm", "font.family": "serif",
                     "font.serif": ["Latin Modern Roman", "cmr10", "DejaVu Serif"], "axes.formatter.use_mathtext": True,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
                     "axes.edgecolor": MUTED, "text.color": INK})


def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f))


low = {f"{float(r[0]):.3f}": r[3] for r in read("new-lower.csv")}
upp = {f"{float(r[0]):.3f}": r[3] for r in read("new-upper.csv")}
floor4 = lambda s: f"{np.floor(float(s) * 1e4 + 1e-9) / 1e4:.4f}"
ceil4 = lambda s: f"{np.ceil(float(s) * 1e4 - 1e-9) / 1e4:.4f}"


def rows_known():
    path = PAPER / "tables" / "known-values-rows.tex"
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        c = [x.strip() for x in line.removesuffix(r"\\").split("&")]
        if len(c) == 7:
            key = f"{float(c[0].strip('$')):.3f}"
            if key in low:
                old = c[2].strip("$")
                c[2] = "$" + max(floor4(low[key]), old) + "$"
            if key in upp:
                old = c[3].strip("$")
                c[3] = "$" + min(ceil4(upp[key]), old) + "$"
            line = " & ".join(c) + r" \\"
        out.append(line)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def rows_bounds():
    old = read("bounds.csv")
    head = old[0]
    out = []
    for r in old[1:]:
        d = dict(zip(head, r))
        a = d["alpha"]
        L, U = max(d["lower"], low.get(a, "0")), min(d["upper"], upp.get(a, "9"))
        out.append(" & ".join(f"${x}$" for x in (a, d["michna"], L, U, d["timechange"], d["dk_product"],
                                                 f"{float(U) / float(L):.3f}")) + r" \\")
    (PAPER / "tables" / "bounds-rows.tex").write_text("\n".join(out) + "\n\\bottomrule\n", encoding="utf-8")


def rows_intervals():
    r = read("interval-certificates.csv")[1:]
    out = [" & ".join([f"$[{x[0]},{x[1]}]$"] + [f"${v}$" for v in x[2:]]) + r" \\" for x in r]
    (PAPER / "tables" / "gamma-rows.tex").write_text("\n".join(out) + "\n\\bottomrule\n", encoding="utf-8")


def rows_simulation():
    out = []
    for r in sorted(read("bridge.csv"), key=lambda r: float(r[0])):
        a = float(r[0])
        upper = f"${float(r[6]):.4f}$ & ${float(r[7]):.4f}$" if a >= 1 else "-- & --"
        out.append(f"${r[0]}$ & ${r[1]}$ & ${r[2]}$ & ${float(r[4]) - float(r[8]):.4f}$ & ${float(r[5]):.4f}$ & {upper}" + r" \\")
    (PAPER / "tables" / "simulation-rows.tex").write_text("\n".join(out) + "\n\\bottomrule\n", encoding="utf-8")


def figure_known():
    k = read("known-values.csv")
    val = lambda s: float(s) if s else np.nan
    alpha, lower, upper, dy, lo, hi = np.array([[val(x) for x in r] for r in k[1:]]).T
    for i, a in enumerate(alpha):
        key = f"{a:.3f}"
        lower[i] = max(lower[i], float(low.get(key, 0)))
        upper[i] = min(upper[i], float(upp.get(key, 1e9)))
    ends = ([1, 2], [1, np.pi ** -.5])

    def draw(ax, x, marks=4, ms=8):
        for part in (alpha < 1, alpha >= 1):
            ax.fill_between(alpha[part], lower[part], upper[part], color=BLUE, alpha=.13, lw=0,
                            label="Proved bounds" if part[-1] else None)
            for y in (lower, upper):
                ax.plot(alpha[part], y[part], color=BLUE, lw=1.1)
        ax.plot(x, 1 / gamma(1 / x), color=ORANGE, lw=1.6, ls=(0, (4, 2)), label=r"$1/\Gamma(1/\alpha)$")
        ok = ~np.isnan(lo)
        ax.errorbar(alpha[ok], dy[ok], [(dy - lo)[ok], (hi - dy)[ok]], fmt="o", color=INK, ms=marks - .6,
                    elinewidth=.9, capsize=1.8, label="Simulation, with interval")
        ax.plot(alpha[alpha < 1], dy[alpha < 1], "o", mfc="white", mec=INK, ms=marks, label="Simulation, no interval")
        ax.plot(*ends, "D", color=AQUA, mec="white", ms=ms, zorder=2.5 if ms < 8 else 6, label="Exact value")
        ax.grid(axis="y", color="#e4e4e4", lw=.6)
        ax.set_axisbelow(True)
        ax.set_xlabel(r"$\alpha$")

    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(7.2, 6.1), layout="constrained")
    draw(a, np.linspace(1, 2, 300))
    a.set(ylim=(.5, 1.1), xlim=(.97, 2.03), ylabel=r"$\mathcal{H}_\alpha$", xticks=[1, 1.25, 1.5, 1.75, 2])
    a.set_title(r"(a) $1\leq\alpha\leq2$", loc="left", fontsize=10)
    draw(b, np.linspace(1.74, 2, 200), ms=5.5)
    b.set(xlim=(1.745, 2.005), ylim=(.555, .75), xticks=[1.75, 1.8, 1.85, 1.9, 1.95, 2])
    b.set_title(r"(b) Near $\alpha=2$", loc="left", fontsize=10)
    draw(c, np.linspace(.2, 2, 300), marks=3)
    c.set(yscale="log", ylim=(3e-6, 5e3), xlim=(.15, 2.05), ylabel=r"$\mathcal{H}_\alpha$ (log scale)",
          yticks=[1e-4, 1e-2, 1, 1e2], xticks=[.2, .7, 1, 1.5, 2])
    c.set_title(r"(c) $0.2\leq\alpha\leq2$", loc="left", fontsize=10)
    keep = alpha >= 1
    ratio = np.where((alpha == 1) | (alpha == 2), 1, upper / lower)
    d.axhline(1, color="#b4b4b4", lw=.9)
    d.plot(alpha[keep], ratio[keep], "o-", color=BLUE, ms=3.6, lw=1.4)
    d.set(xlabel=r"$\alpha$", ylabel="upper / lower", ylim=(.96, 1.56), xticks=[1, 1.25, 1.5, 1.75, 2])
    d.grid(axis="y", color="#e4e4e4", lw=.6)
    d.set_title("(d) Ratio of the proved bounds", loc="left", fontsize=10)
    fig.legend(*c.get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False, fontsize=9)
    fig.savefig(PAPER / "figures" / "known-values.pdf")
    plt.close(fig)
    print("max ratio on [1,2]:", np.nanmax(ratio[keep]), "at", alpha[keep][np.nanargmax(ratio[keep])])


def closed_form(alpha, a):
    d = (2 * a * a) ** (1 / alpha)
    k = np.arange(1, 4000.)
    r = ((k + 1) ** alpha - k ** alpha - 1) / (2 * k ** (alpha / 2))
    s2 = 1 - r * r
    c = a * (k ** (alpha / 2) + r) / np.sqrt(s2)
    f = np.exp(-c * c / 2) / np.sqrt(2 * np.pi)
    psi = np.maximum(((1 + c * c) * ndtr(-c) - c * f) / 2, 0)
    return (2 * ndtr(a) - 1 - 2 * a * np.exp(-a * a / 2) / np.sqrt(2 * np.pi) * np.sum(s2 / r ** 2 * psi)) / d


def figure_margin():
    fig, ax = plt.subplots(figsize=(6.2, 2.9), layout="constrained")
    first = True
    for r in read("interval-certificates.csv")[1:]:
        a0, a1, d, l = float(r[0]), float(r[1]), float(r[2]), float(r[4])
        x = np.linspace(a0, a1, 40)
        y = 1e3 * (l * d ** (1 - a0 / x) - 1 / gamma(1 / x))
        ax.fill_between(x, 0, y, color=BLUE, alpha=.13, lw=0)
        ax.plot(x, y, color=BLUE, lw=1.3, label="Interval certificates" if first else None)
        first = False
    x = np.linspace(1.9705, 1.99999, 250)
    y = [1e3 * (max(closed_form(v, np.sqrt(t * (2 - v))) for t in (.4, .45, .5, .55)) - 1 / gamma(1 / v)) for v in x]
    ax.plot(x, y, color=ORANGE, lw=1.6, ls=(0, (4, 2)), label="Closed-form bound")
    ax.axhline(0, color=MUTED, lw=.9)
    ax.set(xlabel=r"$\alpha$", ylabel=r"margin ($\times 10^{-3}$)", xlim=(1.755, 2.003), ylim=(-.3, 15),
           xticks=[1.76, 1.8, 1.85, 1.9, 1.95, 2])
    ax.grid(axis="y", color="#e4e4e4", lw=.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    fig.savefig(PAPER / "figures" / "gamma-margin.pdf")
    plt.close(fig)


def figure_bridge():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
    rng = np.random.default_rng(7)
    al, dl, n, m = 1.5, 1.0, 5, 200
    k = np.arange(1, n + 1.)
    C = (k[:, None] ** al + k ** al - abs(k[:, None] - k) ** al) / 2
    X = np.r_[0, np.sqrt(2) * np.linalg.cholesky(C) @ rng.standard_normal(n) - k ** al]
    for i in range(n):
        r = np.linspace(0, 1, m + 1)
        w = np.r_[0, np.cumsum(rng.standard_normal(m))] / np.sqrt(m)
        w = w - r * w[-1]
        a.plot(i + r, (1 - r) * X[i] + r * X[i + 1] + np.sqrt(2) * w, color=BLUE, lw=1,
               label="Interpolation by bridges" if i == 0 else None)
    a.plot(np.arange(n + 1), X, "o", color=INK, ms=5, zorder=3, label="Lattice values")
    a.set(xlabel=r"$t/\delta$", ylabel="path", xticks=range(n + 1))
    a.set_title("(a) One path of the interpolated process", loc="left", fontsize=10)
    a.legend(frameon=False, fontsize=9, loc="lower left")
    for alpha, mark, color in ((1.5, "o", BLUE), (1.9, "s", ORANGE)):
        r = np.array([[float(x) for x in row] for row in read("bridge-mesh.csv") if float(row[0]) == alpha])
        r = r[np.argsort(r[:, 1])]
        b.fill_between(r[:, 1], r[:, 4], r[:, 6], color=color, alpha=.13, lw=0)
        b.plot(r[:, 1], r[:, 6], mark + "-", color=color, ms=4, lw=1.2, label=rf"$\alpha={alpha}$, interpolation")
        b.plot(r[:, 1], r[:, 4], mark + "--", color=color, mfc="white", ms=4, lw=1.2, label=rf"$\alpha={alpha}$, lattice")
    b.set(xscale="log", xlabel=r"$\delta$", ylabel="simulated bounds", ylim=(.5, 1.0))
    b.set_xticks([.005, .01, .02, .05, .1, .2], ["0.005", "0.01", "0.02", "0.05", "0.1", "0.2"])
    b.minorticks_off()
    b.set_title(r"(b) Both sides close as $\delta\to0$", loc="left", fontsize=10)
    b.legend(frameon=False, fontsize=8, loc="upper left")
    fig.savefig(PAPER / "figures" / "bridge.pdf")
    plt.close(fig)


if __name__ == "__main__":
    rows_known(); rows_bounds(); rows_intervals(); figure_known(); figure_margin()
    rows_simulation(); figure_bridge()
