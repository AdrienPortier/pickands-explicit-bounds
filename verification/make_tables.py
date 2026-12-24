"""Build the outward-rounded tables of the paper and the figure of certified margins."""

import csv
from math import exp, log, pi, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from flint import arb
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import erfc, ndtr

from certify import decimal_bound, evaluate, integral_real, normal_cdf


HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / "paper"
DY = {
    "1.000": "1.00000", "1.050": "0.96743", "1.100": "0.94244",
    "1.250": "0.87432", "1.500": "0.77273", "1.750": "0.67821",
    "1.850": "0.63843", "1.900": "0.61762", "1.950": "0.59442",
    "1.998": "0.56635", "2.000": "0.56419",
}
EXTRA_HW = [("1.250", "0.557", 47, 30), ("1.500", "0.42", 47, 30),
            ("1.750", "0.288", 47, 30), ("1.850", "0.23", 47, 34)]


def will_float(t):
    return (t + 2) * ndtr(sqrt(t / 2)) + sqrt(t / pi) * exp(-t / 4)


def will_arb(t):
    return (t + 2) * normal_cdf((t / 2).sqrt()) + (t / arb.pi()).sqrt() * (-t / 4).exp()


def tangent_parts(kappa):
    scale = 6 * kappa if kappa <= 0.25 else (54 * kappa ** 2) ** (1 / 3)
    c = 108 * kappa ** 2
    return scale, c


def tangent_float(kappa):
    scale, c = tangent_parts(kappa)

    def integrand(z):
        u = scale * z
        return scale * (1 + u) * (2 * exp(-u * u * (2 * u + 3) / c)
                                   - exp(-u * (4 * u * u + 15 * u + 18) / c)) / (6 * kappa ** 2)

    return 1 + quad(integrand, 0, 12, epsabs=1e-10)[0]


def tangent_upper(a):
    x = float(a)
    p = (2 - x) / x
    proposal = minimize_scalar(lambda t: exp(p * t) * tangent_float(exp(t)),
                               bounds=(-10, 14), method="bounded")
    kappa_text = f"{exp(proposal.x):.12g}"
    kappa = arb(kappa_text)
    scale = 6 * kappa if kappa <= arb("0.25") else (54 * kappa ** 2) ** (arb(1) / 3)
    c = 108 * kappa ** 2

    def integrand(z, analytic):
        u = scale * z
        return scale * (1 + u) * (2 * (-u * u * (2 * u + 3) / c).exp()
                                   - (-u * (4 * u * u + 15 * u + 18) / c).exp()) / (6 * kappa ** 2)

    endpoint = 12 * scale
    rate = 6 * scale * endpoint * (endpoint + 1) / c
    tail = scale * (-endpoint ** 2 * (2 * endpoint + 3) / c).exp() / (3 * kappa ** 2)
    tail *= (1 + endpoint) / rate + scale / rate ** 2
    integral = sum(integral_real(integrand, arb(j), arb(j + 1)) for j in range(12))
    result = ((a - 1) / arb.pi()).sqrt() * ((2 - a) * kappa / (a - 1).sqrt()) ** ((2 - a) / a)
    return (result * (1 + integral + tail)).upper(), kappa_text


def benchmark_uppers(a):
    x = float(a)
    tc = minimize_scalar(lambda t: (will_float(exp(t)) - 1) / exp(t / x),
                         bounds=(-24, 16), method="bounded")
    prod = minimize_scalar(lambda t: will_float((2 - x) * exp(t)) *
                           (1 + exp(t) * sqrt((x - 1) / pi)) / exp(t),
                           bounds=(-10, 14), method="bounded")
    s_text, t_text = (f"{exp(v.x):.12g}" for v in (tc, prod))
    s, t = arb(s_text), arb(t_text)
    return (will_arb(s) - 1) / s ** (1 / a), will_arb((2 - a) * t) * (1 + t * ((a - 1) / arb.pi()).sqrt()) / t, s_text, t_text


def lattice_lower(a):
    p = 1 - 1 / float(a)

    def objective(t):
        u = exp(t)
        k = np.arange(1, int(75 / u) + 2)
        return -exp((p - 1) * t - np.sum(erfc(np.sqrt(u * k) / 2) / k))

    proposal = minimize_scalar(objective, bounds=(-7, 3), method="bounded")
    u_text = f"{exp(proposal.x):.12g}"
    u = arb(u_text)
    n = int(75 / float(u)) + 1
    decay = (-u / 4).exp()
    cost = sum(((u * k).sqrt() / 2).erfc() / k for k in range(1, n + 1))
    tail = decay ** (n + 1) / ((n + 1) * (1 - decay))
    return (-(cost + tail)).exp() / u ** (1 / a), u_text, n


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def tex_rows(path, rows, keys):
    lines = [" & ".join(f"${row[k]}$" for k in keys) + r" \\" for row in rows]
    path.write_text("\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")


def bound_rows(certificates):
    extra = [evaluate(a, "HW2", delta, n, k) for a, delta, n, k in EXTRA_HW]
    chosen_hw = {row["alpha"]: row for row in certificates + extra if row["method"] == "HW2"}
    rows = []
    for alpha, dy in DY.items():
        a = arb(alpha)
        michna = a / (arb(2) ** (2 + 2 / a) * (1 / a).gamma())
        if a == 1:
            lower = upper = tc = dk = arb(1)
            u = kappa = s = t = ""
            n = ""
        elif a == 2:
            lower = upper = dk = 1 / arb.pi().sqrt()
            tc = 2 * dk
            u = kappa = s = t = ""
            n = ""
        else:
            lower, u, n = lattice_lower(a)
            upper, kappa = tangent_upper(a)
            tc, dk, s, t = benchmark_uppers(a)
            upper = min(upper.upper(), tc.upper(), dk.upper())
            if alpha in chosen_hw:
                lower = max(lower.lower(), arb(chosen_hw[alpha]["lower"]).lower())
        row = dict(alpha=alpha, michna=decimal_bound(michna, 5, "down"),
                   lower=decimal_bound(lower, 5, "down"), dy=dy,
                   upper=decimal_bound(upper, 5, "up"), timechange=decimal_bound(tc, 5, "up"),
                   dk_product=decimal_bound(dk, 5, "up"), kappa=kappa, lattice_time=u,
                   lattice_terms=n, timechange_time=s, dk_time=t)
        rows.append(row)
        print(row, flush=True)
    return rows


def plot_margins(certificates):
    matplotlib.rcParams.update({"font.size": 10, "mathtext.fontset": "cm", "font.family": "serif",
                                "font.serif": ["cmr10", "DejaVu Serif"], "axes.formatter.use_mathtext": True,
                                "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(6, 2.85), layout="constrained")
    for method, color, marker, label in [("HW1", "#eb6834", "o", "Order one"),
                                         ("HW2", "#2a78d6", "D", "Order two, then one")]:
        points = [row for row in certificates if row["method"] == method]
        ax.scatter([2 - float(row["alpha"]) for row in points],
                   [1000 * float(row["margin_lower"]) for row in points],
                   marker=marker, color=color, label=label, s=24, zorder=3)
    ax.axhline(0, color="#666666", lw=0.9)
    ax.set(xscale="log", xlabel=r"$2-\alpha$", ylabel=r"margin ($\times 10^{-3}$)")
    ax.set_xticks([0.1, 0.05, 0.02, 0.01, 0.005, 0.002], ["0.1", "0.05", "0.02", "0.01", "0.005", "0.002"])
    ax.minorticks_off()
    ax.invert_xaxis()
    ax.grid(axis="y", color="#e4e4e4", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower right", fontsize=9)
    fig.savefig(PAPER / "figures" / "gamma-margin.pdf")
    plt.close(fig)


def main():
    certificates = read_csv(HERE / "certificates.csv") + read_csv(HERE / "frontier.csv") + read_csv(HERE / "frontier-fine.csv")
    gamma = sorted([row for row in certificates if row["method"] == "HW2"], key=lambda row: float(row["alpha"]))
    assert all(float(row["margin_lower"]) > 0 for row in gamma)
    tex_rows(PAPER / "tables" / "gamma-rows.tex", gamma, ("alpha", "delta", "n", "hybrid", "lower", "gamma_upper", "margin_lower"))
    rows = bound_rows(certificates)
    write_csv(HERE / "bounds.csv", rows)
    tex_rows(PAPER / "tables" / "bounds-rows.tex", rows, ("alpha", "michna", "lower", "upper", "timechange", "dk_product"))
    plot_margins(certificates)


if __name__ == "__main__":
    main()
