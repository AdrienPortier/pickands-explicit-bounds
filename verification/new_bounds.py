"""Certified two-sided bounds: Airy upper bound, random-slope and Hunter--Worsley lower bounds.

Usage: python new_bounds.py lower|upper   (writes new-lower.csv or new-upper.csv)
Parameters are fixed decimals found by a numerical search.
"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from math import ceil
from flint import arb
from airy_bound import upper
from certify import decimal_bound
from pair_bound import pair_bound
from slope_bound import bound, profile

# alpha: (delta, K, beta, last site, nodes in z) for one random slope
SLOPE = {
    "1.05": ("0.01", 7.17, 8.163, 500, 24), "1.1": ("0.0246", 6.25, 4.373, 204, 40),
    "1.15": ("0.0461", 4.78, 3.061, 109, 48), "1.2": ("0.0666", 4.37, 2.343, 76, 48),
    "1.25": ("0.0847", 4.18, 1.96, 60, 48), "1.3": ("0.1024", 4.29, 1.793, 49, 48),
    "1.35": ("0.1216", 3.28, 1.5, 42, 48), "1.4": ("0.1421", 2.99, 1.5, 36, 48),
}
# alpha: (delta, number of sites) for the predecessors 1 and m-1
PAIR = {
    "0.7": ("1.5", 260), "0.75": ("1.1", 260), "0.8": ("0.9", 220), "0.85": ("0.75", 180),
    "0.9": ("0.7", 160), "0.95": ("0.6", 140),
    "1.45": ("0.21", 90), "1.5": ("0.19", 95), "1.55": ("0.17", 95), "1.6": ("0.155", 95),
    "1.65": ("0.14", 97), "1.7": ("0.13", 103), "1.75": ("0.12", 103), "1.8": ("0.1", 112),
    "1.85": ("0.09", 118), "1.9": ("0.07", 150), "1.95": ("0.05", 200), "1.998": ("0.012", 700),
}
KAPPA = ["1.05", "1.1", "1.15", "1.2", "1.25", "1.3", "1.35", "1.4", "1.45", "1.5", "1.55", "1.6",
         "1.65", "1.7", "1.75", "1.8", "1.85", "1.9", "1.95", "1.998"]


def lower(alpha):
    if alpha in SLOPE:
        d, K, beta, M, nz = SLOPE[alpha]
        value = bound(alpha, d, profile(float(alpha), M, K, beta), h=0.02, N=600, nz=nz)
        return alpha, "slope", d, decimal_bound(value, 5, "down")
    d, n = PAIR[alpha]
    return alpha, "pair", d, decimal_bound(pair_bound(alpha, d, n), 5, "down")


def upper_float(x, kappa):
    """Floating-point value of the upper bound, used only to choose kappa."""
    import numpy as np
    from scipy.special import ai_zeros, airye
    w = kappa ** (2 / 3); m = 1 / (2 * w); sd = (w / 2) ** .5
    q = np.linspace(m - 9 * sd, m + 9 * sd, 20001); f = np.exp(-(q - m) ** 2 / (2 * sd * sd)); f /= f.sum()
    e = airye(q * q)
    v = (f * e[1] / e[0]).sum()
    A = -ai_zeros(200)[0]
    s = np.linspace(0, 1, 2001)[:, None] ** 2 * 40 / A
    g = np.exp(-A * s - s ** 3 / 3 + (-m * m * s - m * s * s + w * s ** 4 / 4) / (1 + w * s)) / np.sqrt(1 + w * s)
    J = (np.diff(s, axis=0) * (g[1:] + g[:-1]) / 2).sum(0)
    P = np.array([(f / (q * q + a)).sum() for a in A])
    F = np.pi ** .5 / kappa * (.5 - w * (v + (J - P).sum()))
    return ((x - 1) / np.pi) ** .5 * ((2 - x) * kappa / (x - 1) ** .5) ** ((2 - x) / x) * F


def upper_row(alpha):
    from math import exp, log
    from scipy.optimize import minimize_scalar
    x = float(alpha)
    guess = {1.05: .2, 1.1: .33, 1.998: 1.1e4}.get(x, (x - 1) ** .5 / (2 - x) ** 1.5 * 1.1)
    r = minimize_scalar(lambda t: upper_float(x, exp(t)), bounds=(log(guess / 5), log(guess * 5)), method="bounded",
                        options=dict(xatol=1e-3))
    kappa = "%.4g" % exp(r.x)
    if "e" in kappa:
        kappa = str(int(float(kappa)))
    return alpha, kappa, "%.5f" % r.fun, decimal_bound(upper(alpha, kappa, 1500), 5, "up")


if __name__ == "__main__":
    which = sys.argv[1]
    with ProcessPoolExecutor(10) as pool:
        if which == "lower":
            rows = list(pool.map(lower, sorted(SLOPE, key=float) + list(PAIR), chunksize=1))
        else:
            rows = list(pool.map(upper_row, KAPPA, chunksize=1))
    for r in rows:
        print(*r)
    with open(f"new-{which}.csv", "w", newline="") as f:
        csv.writer(f).writerows(rows)
