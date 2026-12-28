"""Table of known values of H_alpha: certified bounds next to the published simulation.

Lower bounds come from the lattice comparison or from the Hunter-Worsley sums,
upper bounds from the tangent bound (alpha > 1) or from Proposition 1.10 (alpha < 1).
All decimal inputs are fixed. Bounds are rounded outwards.
"""

import csv
from multiprocessing import Pool
from pathlib import Path

from flint import arb

from certify import PickandsLattice, decimal_bound
from make_tables import benchmark_uppers, lattice_lower, tangent_upper


HERE = Path(__file__).resolve().parent
# alpha: (mesh, number of terms, last term of order two)
HUNTER_WORSLEY = {
    "0.200": ("44960", 120, 2), "0.250": ("1955", 120, 2), "0.300": ("552.9", 120, 2),
    "0.350": ("110.4", 120, 2), "0.400": ("32.96", 120, 2), "0.450": ("22.36", 120, 2),
    "0.500": ("9.974", 120, 2), "0.550": ("8.092", 120, 2), "0.600": ("4.495", 120, 2),
    "0.650": ("4.004", 120, 2),
    "0.700": ("2.106", 120, 30), "0.750": ("1.708", 120, 30), "0.800": ("1.386", 120, 30),
    "0.850": ("1.386", 120, 30), "0.900": ("1.124", 120, 30), "0.950": ("0.912", 120, 30),
    "1.200": ("0.566", 47, 30), "1.250": ("0.557", 47, 30), "1.300": ("0.543", 47, 30),
    "1.350": ("0.529", 47, 30), "1.400": ("0.48", 47, 30), "1.450": ("0.467", 47, 30),
    "1.500": ("0.42", 47, 30), "1.550": ("0.398", 47, 30), "1.600": ("0.376", 47, 30),
    "1.650": ("0.354", 47, 30), "1.700": ("0.309", 47, 30), "1.750": ("0.288", 47, 30),
    "1.800": ("0.251", 47, 34), "1.850": ("0.23", 47, 34), "1.900": ("0.1867", 48, 26),
    "1.950": ("0.1343", 63, 35), "1.998": ("0.0299", 269, 140),
}
# alpha: (number of cells, theta, x)
ROUGH_UPPER = {
    "0.450": (170, "3.873", "4.3893"), "0.500": (105, "3.768", "3.9207"),
    "0.550": (75, "3.705", "3.5298"), "0.600": (55, "3.645", "3.1971"),
    "0.650": (40, "3.573", "2.9092"),
    "0.700": (35, "3.574", "2.6566"), "0.750": (29, "3.547", "2.4325"),
    "0.800": (25, "3.536", "2.2316"), "0.850": (21, "3.506", "2.0501"),
    "0.900": (19, "3.512", "1.8847"), "0.950": (17, "3.51", "1.7332"),
}


def rough_upper(alpha):
    """Smaller of Proposition 1.10 and of (21.23 alpha)^(1/alpha) (Borovkov et al., 2018)."""
    a = arb(alpha)
    published = (arb("21.23") * a) ** (1 / a)
    if alpha not in ROUGH_UPPER:
        return published.upper()
    m, theta, x = ROUGH_UPPER[alpha]
    theta, x = arb(theta), arb(x)
    total = arb(0)
    for k in range(1, m + 1):
        distance = arb(max(abs(2 * k - 2 - m), abs(2 * k - m))) / (2 * m)
        total += (theta ** 2 * distance ** a / 2).exp()
    mean = total.log() / theta / (1 - arb(m) ** (-a / 2))
    bound = (arb(2).sqrt() * mean) ** (2 / a) * (x.exp() - 1) / x ** (2 / a)
    return min(bound.upper(), published.upper())


def bounds(alpha):
    a = arb(alpha)
    if a == 1:
        return alpha, "1", "1"
    if a == 2:
        value = 1 / arb.pi().sqrt()
        return alpha, decimal_bound(value, 4, "down"), decimal_bound(value, 4, "up")
    lowers = []
    if a > 1:
        lowers.append(lattice_lower(a)[0].lower())
        upper = min(v.upper() for v in (tangent_upper(a)[0], *benchmark_uppers(a)[:2]))
    else:
        upper = rough_upper(alpha)
    if alpha in HUNTER_WORSLEY:
        mesh, n, order_two = HUNTER_WORSLEY[alpha]
        lowers.append(PickandsLattice(alpha, mesh).hunters(n, order_two).lower())
    return alpha, decimal_bound(max(lowers), 4 if float(a) > 0.39 else 8, "down"), decimal_bound(upper, 4 if a > 1 else 1, "up")


def main():
    with (HERE / "dieker_yakir.csv").open(encoding="utf-8", newline="") as file:
        simulation = {row["alpha"]: row for row in csv.DictReader(file)}
    with Pool() as pool:
        proved = pool.map(bounds, [*sorted(set(HUNTER_WORSLEY) | set(simulation)), "2.000"], chunksize=1)
    with (HERE / "choi.csv").open(encoding="utf-8", newline="") as file:
        choi = {row["alpha"]: row["estimate"] for row in csv.DictReader(file)}
    rows, lines = [], []
    for alpha, lower, upper in proved:
        s = simulation.get(alpha, {})
        rows.append(dict(alpha=alpha, lower=lower, upper=upper, estimate=s.get("estimate", ""),
                         interval_low=s.get("lower", ""), interval_high=s.get("upper", "")))
        estimate = f"${float(s['estimate']):.4f}$" if s else "--"
        interval = f"$[{float(s['lower']):.4f},{float(s['upper']):.4f}]$" if s.get("lower") else "--"
        second = f"${choi[alpha]}$" if alpha in choi else "--"
        exact = {"1.000": "$1$", "2.000": r"$1/\sqrt{\pi}$"}.get(alpha, "--")
        shown = alpha.rstrip("0").rstrip(".")
        if float(alpha) < 0.7:
            continue
        proved_pair = "-- & --" if exact != "--" else f"${lower}$ & ${upper}$"
        lines.append(f"${shown}$ & {exact} & {proved_pair} & {estimate} & {interval} & {second} \\\\")
    with (HERE / "known-values.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    (HERE.parent / "paper" / "tables" / "known-values-rows.tex").write_text("\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")


if __name__ == "__main__":
    main()
