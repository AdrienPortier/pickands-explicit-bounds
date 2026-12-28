"""Certified bounds on H_alpha for alpha < 1, written to small-alpha-bounds.csv.

Lower: Hunter--Worsley sums with predecessors 1 and m-1 (pair_bound.py). Upper: the smaller of
Proposition 1.10 and (21.23 alpha)^(1/alpha) (known_values.py). Outward rounding to five digits.
"""
import csv
from multiprocessing import Pool
from pathlib import Path

import known_values as kv
from pair_bound import pair_bound

# alpha: (mesh, number of sites)
SITES = {
    "0.10": ("1.282e+12", 130),
    "0.105": ("2.278e+11", 130),
    "0.11": ("4.737e+10", 130),
    "0.115": ("1.137e+10", 130),
    "0.12": ("3.076e+09", 130),
    "0.125": ("9.742e+08", 130),
    "0.13": ("3.371e+08", 130),
    "0.135": ("1.25e+08", 130),
    "0.14": ("4.978e+07", 130),
    "0.145": ("2.112e+07", 130),
    "0.15": ("9.486e+06", 130),
    "0.16": ("2.385e+06", 130),
    "0.17": ("7.054e+05", 130),
    "0.18": ("2.496e+05", 130),
    "0.19": ("9.853e+04", 130),
    "0.20": ("4.268e+04", 130),
    "0.21": ("2.005e+04", 130),
    "0.22": ("1.009e+04", 130),
    "0.235": ("4163", 130),
    "0.25": ("1910", 130),
    "0.275": ("633.3", 130),
    "0.30": ("252.4", 130),
    "0.325": ("120.3", 130),
    "0.35": ("63.7", 130),
    "0.375": ("35.78", 130),
    "0.40": ("21.6", 200),
    "0.45": ("10.5", 200),
    "0.50": ("5.993", 200),
    "0.55": ("3.641", 200),
    "0.60": ("2.514", 200),
    "0.65": ("1.819", 200),
    "0.70": ("1.5", 260),
    "0.75": ("1.1", 260),
    "0.80": ("0.9", 220),
    "0.85": ("0.75", 180),
    "0.90": ("0.7", 160),
    "0.95": ("0.6", 140),
    "0.975": ("0.5391", 200),
    "0.999": ("0.5107", 200),
}
for a in ("0.975", "0.999"):  # any admissible parameters give a valid bound
    kv.ROUGH_UPPER[a] = kv.ROUGH_UPPER["0.950"]


def outward(x, sign):
    return f"{float(x) * (1 + sign * 1e-4):.4e}"


def row(a):
    d, n = SITES[a]
    return a, outward(pair_bound(a, d, n).lower(), -1), outward(kv.rough_upper(f"{float(a):.3f}"), 1)


if __name__ == "__main__":
    with Pool() as pool:
        rows = pool.map(row, SITES, chunksize=1)
    with (Path(__file__).resolve().parent / "small-alpha-bounds.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["alpha", "lower", "upper"])
        w.writerows(rows)
