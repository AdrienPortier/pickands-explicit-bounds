"""Deterministic Pickands bounds from low-dimensional normal probabilities.

Run with Python 3.10+ and python-flint 0.9.0. All decimal inputs are strings.
Published lower bounds are rounded down and upper bounds are rounded up.
"""

import argparse
import csv
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import perf_counter

from flint import acb, arb, ctx


ctx.prec = 100
SQRT_TWO = arb(2).sqrt()
TWO_PI = 2 * arb.pi()
TOL = arb("1e-15")
NORMAL_TAIL = (arb(12) / SQRT_TWO).erfc() / 2


def normal_cdf(x):
    return (-x / SQRT_TWO).erfc() / 2


def gaussian_cdf(h, r):
    """Integrate Plackett's formula from a conditionally independent normal law."""
    d = len(h)
    if d == 1:
        return normal_cdf(h[0])
    if d == 2:
        a = r[0, 1]

        def integrand(t, analytic):
            u = t.sin()
            # The angular change of variable cancels the square root in the density.
            exponent = -(h[0] ** 2 + h[1] ** 2 - 2 * u * h[0] * h[1]) / (2 * t.cos() ** 2)
            return exponent.exp() / TWO_PI

        return normal_cdf(h[0]) * normal_cdf(h[1]) + integral_real(integrand, arb(0), a.asin())

    candidates = []
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        b = r[min(i, k), max(i, k)]
        c = r[min(j, k), max(j, k)]
        s = ((1 - b * b) * (1 - c * c)).sqrt()
        q = (r[i, j] - b * c) / s
        candidates.append((float(abs(q)), i, j, k, b, c, s, q))
    _, i, j, k, b, c, s, q = min(candidates)
    base = conditional_independent(h[k], [(h[i], b), (h[j], c)])
    hi, hj, hk = map(acb, (h[i], h[j], h[k]))
    abc, b, c, s, q = map(acb, (b * c, b, c, s, q))

    def integrand(u, analytic):
        a = abc + s * q * u
        root = ((1 - a) * (1 + a)).sqrt(analytic=analytic)
        exponent = -((hi - a * hj) ** 2 / root ** 2 + hj ** 2) / 2
        shift = ((b - a * c) * hi + (c - a * b) * hj) / root
        conditional_z = (hk * root - shift) / (s * (1 - (q * u) ** 2).sqrt(analytic=analytic))
        return s * q * exponent.exp() * normal_cdf(conditional_z) / (TWO_PI * root)

    mesh = [arb(0), arb(1) / 4, arb(1) / 2, arb(3) / 4, arb(7) / 8, arb(1)]
    return base + sum(integral_real(integrand, a, b) for a, b in zip(mesh, mesh[1:]))


def integral_real(func, a, b):
    value = acb.integral(func, a, b, abs_tol=TOL, rel_tol=TOL, eval_limit=5000)
    if not value.is_finite() or not value.imag.contains(0):
        raise ArithmeticError(f"Integration on [{a}, {b}] failed: {value}")
    return value.real


def conditional_independent(limit, marginals):
    # Omit the integration tails and enclose at most two saturated CDF factors.
    if limit <= -12:
        return arb(0, NORMAL_TAIL.upper())
    lower = arb(-12)
    upper = min(limit, arb(12))
    cutpoints = [lower, upper]
    terms = [(h, r, (1 - r * r).sqrt()) for h, r in marginals]
    for h, r, sigma in terms:
        if not r.contains(0):
            cutpoints.extend(
                t for t in ((h - 12 * sigma) / r, (h + 12 * sigma) / r) if lower < t < upper
            )
    cutpoints.sort(key=float)
    result = arb(0, (4 * NORMAL_TAIL).upper())
    for a, b in zip(cutpoints, cutpoints[1:]):
        active = []
        negligible = False
        z_range = a.union(b)
        for h, r, sigma in terms:
            values = (h - r * z_range) / sigma
            if values < -12:
                negligible = True
                break
            if not values > 12:
                active.append(tuple(map(acb, (h, r, sigma))))
        if negligible:
            continue
        if not active:
            result += normal_cdf(b) - normal_cdf(a)
            continue

        def integrand(z, analytic):
            value = (-z * z / 2).exp() / TWO_PI.sqrt()
            for h, r, sigma in active:
                value *= normal_cdf((h - r * z) / sigma)
            return value

        # A local rule avoids unnecessarily wide complex disks for steep factors.
        pieces = max(1, int(2 * float(b - a)) + 1)
        mesh = [a + (b - a) * k / pieces for k in range(pieces)] + [b]
        result += sum(integral_real(integrand, x, y) for x, y in zip(mesh, mesh[1:]))
    return result


class PickandsLattice:
    def __init__(self, alpha, delta):
        self.alpha = arb(alpha)
        self.delta = arb(delta)
        self.scale = self.delta ** (self.alpha / 2) / SQRT_TWO

    @lru_cache(maxsize=None)
    def distance(self, m):
        return arb(abs(m)) ** self.alpha

    def orthant(self, indices, signs):
        # Sign + means X <= 0, and - means X >= 0. Reflection preserves the law.
        original = tuple(sorted(zip(indices, signs)))
        reflected = tuple(sorted((-i, sign) for i, sign in original))
        return self._orthant(min(original, reflected))

    @lru_cache(maxsize=None)
    def _orthant(self, signed_indices):
        indices, signs = zip(*signed_indices)
        variances = [self.distance(i) for i in indices]
        deviations = [v.sqrt() for v in variances]
        h = [s * self.scale * sd for s, sd in zip(signs, deviations)]
        r = {
            (i, j): signs[i] * signs[j]
            * (variances[i] + variances[j] - self.distance(indices[i] - indices[j]))
            / (2 * deviations[i] * deviations[j])
            for i, j in combinations(range(len(indices)), 2)
        }
        return gaussian_cdf(h, r)

    def spectral_minimum(self, indices):
        # A translated or reflected index set has the same expected spectral minimum.
        ordered = tuple(sorted(indices))
        direct = tuple(i - ordered[0] for i in ordered)
        reverse = tuple(ordered[-1] - i for i in reversed(ordered))
        return self._spectral_minimum(min(direct, reverse))

    @lru_cache(maxsize=None)
    def _spectral_minimum(self, indices):
        return sum(
            self.orthant([i - anchor for i in indices if i != anchor], [-1] * (len(indices) - 1))
            for anchor in indices
        )

    def remainder(self, n):
        a = n * self.delta
        z = a ** self.alpha / 4
        p = 1 / self.alpha
        integral = (4 ** p * z.gamma_upper(p + arb(1) / 2) / arb.pi().sqrt() - a * z.sqrt().erfc()) / 2
        return 2 * integral / self.delta ** 2

    def hunters(self, n, hybrid=2):
        cost = self.spectral_minimum((0, 1))
        for m in range(2, n + 1):
            first = self.spectral_minimum((0, m, m - 1))
            increment = self.spectral_minimum((0, m)) - first
            if 3 <= m <= hybrid:
                increment -= self.spectral_minimum((0, m, m - 2))
                increment += self.spectral_minimum((0, m, m - 2, m - 1))
            cost += increment
        return (1 - cost) / self.delta - self.remainder(n)

    def clear_cache(self):
        self.distance.cache_clear()
        self._orthant.cache_clear()
        self._spectral_minimum.cache_clear()


def decimal_bound(x, digits, direction):
    scaled = x * 10 ** digits
    integer = scaled.lower().floor() if direction == "down" else scaled.upper().ceil()
    numerator = int(integer.unique_fmpz())
    whole, fraction = divmod(abs(numerator), 10 ** digits)
    sign = "-" if numerator < 0 else ""
    return f"{sign}{whole}.{fraction:0{digits}d}"


ORIGINAL = [
    ("1.890", "0.2591", 40, "0.1953", 47, 25),
    ("1.895", "0.2534", 40, "0.1909", 48, 26),
    ("1.900", "0.2476", 40, "0.1867", 48, 26),
    ("1.920", "0.2227", 40, "0.1679", 52, 29),
    ("1.940", "0.1942", 44, "0.1465", 59, 32),
    ("1.950", "0.1780", 48, "0.1343", 63, 35),
    ("1.980", "0.1144", 72, "0.0866", 95, 53),
    ("1.990", "0.0815", 100, "0.0622", 131, 73),
    ("1.998", "0.0369", 218, "0.0299", 269, 140),
]


def evaluate(alpha, method, delta, n, hybrid=2):
    started = perf_counter()
    lattice = PickandsLattice(alpha, delta)
    if not (0 < lattice.alpha < 2 and lattice.delta > 0 and n >= 2 and 2 <= hybrid <= n):
        raise ValueError("Require 0 < alpha < 2, delta > 0 and 2 <= hybrid <= n")
    bound = lattice.hunters(n, hybrid if method == "HW2" else 2)
    gamma = 1 / (1 / lattice.alpha).gamma()
    if not bound.is_finite() or bound.rad() > arb("1e-8"):
        raise ArithmeticError(f"Poor enclosure for {alpha}, {delta}, {n}: {bound}")
    lattice.clear_cache()
    row = {
        "alpha": alpha,
        "method": method,
        "delta": delta,
        "n": n,
        "hybrid": hybrid if method == "HW2" else "",
        "lower": decimal_bound(bound, 8, "down"),
        "gamma_upper": decimal_bound(gamma, 8, "up"),
        "margin_lower": decimal_bound(bound - gamma, 8, "down"),
    }
    print(row, f"({perf_counter() - started:.2f} s)", flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", action="store_true", help="Recompute the nine original witnesses.")
    parser.add_argument("--output", type=Path, help="Write the same bounds to CSV.")
    parser.add_argument("--alpha")
    parser.add_argument("--delta")
    parser.add_argument("--n", type=int, default=60)
    parser.add_argument("--hybrid", type=int, default=2)
    parser.add_argument("--method", choices=("HW1", "HW2"), default="HW2")
    args = parser.parse_args()
    if args.original:
        rows = []
        for alpha, delta1, n1, delta2, n2, hybrid in ORIGINAL:
            rows.append(evaluate(alpha, "HW1", delta1, n1))
            rows.append(evaluate(alpha, "HW2", delta2, n2, hybrid))
    else:
        if args.alpha is None or args.delta is None:
            parser.error("pass --original, or specify both --alpha and --delta")
        rows = [evaluate(args.alpha, args.method, args.delta, args.n, args.hybrid)]
    if args.output:
        with args.output.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
