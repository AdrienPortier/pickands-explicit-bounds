"""Certificates for H_alpha > 1/Gamma(1/alpha) on the whole interval [1.76, 1.9749].

At a node alpha_i the Hunter--Worsley bound with predecessors 1 and m-1 gives l_i <= H^{delta_i}_{alpha_i}.
By monotonicity of alpha -> delta H^delta_alpha at fixed delta^alpha,
H_alpha >= l_i delta_i^(1-alpha_i/alpha) for alpha_i <= alpha < 2.
If alpha_i log(delta_i) < psi(1/2), then l_i delta_i^(1-alpha_i/alpha) Gamma(1/alpha) is decreasing
in alpha. It is thus enough to check that it exceeds 1 at the next node.
"""
import csv
from math import ceil
from flint import arb
from certify import decimal_bound
from pair_bound import pair_bound

START, END = 17600, 19749            # exponents in units of 1e-4
MESH = [(1.76, .115), (1.8, .10), (1.85, .08), (1.9, .065), (1.95, .05), (1.98, .035)]


def mesh(x):
    for (a, p), (b, q) in zip(MESH, MESH[1:]):
        if a <= x <= b:
            return f"{p + (q - p) * (x - a) / (b - a):.4f}"


def margin(low, a, d, b):
    """Lower enclosure of l d^(1-a/b) - 1/Gamma(1/b), with the transported bound."""
    b = arb(b)
    value = low * d ** (1 - a / b)
    gamma = 1 / (1 / b).gamma()
    return value, gamma, value - gamma


def main():
    rows, node = [], START
    while node < END:
        alpha = f"{node / 1e4:.4f}"
        delta = mesh(node / 1e4)
        a, d = arb(alpha), arb(delta)
        n = ceil(11 / float(delta))
        low = pair_bound(alpha, delta, n)
        assert a * d.log() < (arb(1) / 2).digamma()
        step = 1
        while node + 2 * step <= END and margin(low, a, d, f"{(node + 2 * step) / 1e4:.4f}")[2] > 0:
            step *= 2
        for s in (step // 2, step // 4, step // 8, step // 16):
            if s and node + step + s <= END and margin(low, a, d, f"{(node + step + s) / 1e4:.4f}")[2] > 0:
                step += s
        new = min(node + step, END)
        nxt = f"{new / 1e4:.4f}"
        value, gamma, m = margin(low, a, d, nxt)
        assert m > 0
        rows.append(dict(alpha=alpha, next=nxt, delta=delta, n=n, lower=decimal_bound(low, 6, "down"),
                         transported=decimal_bound(value, 6, "down"), gamma_upper=decimal_bound(gamma, 6, "up")))
        print(*rows[-1].values(), flush=True)
        node = new
    with open("interval-certificates.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print("covered", rows[0]["alpha"], "to", rows[-1]["next"])


if __name__ == "__main__":
    main()
