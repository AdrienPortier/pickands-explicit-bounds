"""Hunter--Worsley bound of order two with predecessors 1 and m-1. Trivariate normal probabilities only."""
import sys
from time import perf_counter
from flint import arb
from certify import PickandsLattice, decimal_bound


def pair_bound(alpha, delta, n):
    L = PickandsLattice(alpha, delta)
    S = L.spectral_minimum
    cost = S((0, 1)) + S((0, 2)) - S((0, 1, 2))
    for m in range(3, n + 1):
        cost += S((0, m)) - S((0, 1, m)) - S((0, m - 1, m)) + S((0, 1, m - 1, m))
    value = (1 - cost) / L.delta - L.remainder(n)
    L.clear_cache()
    return value


if __name__ == "__main__":
    for a in sys.argv[1:]:
        t = perf_counter()
        al, d, n = a.split(",")
        b = pair_bound(al, d, int(n)); g = 1 / (1 / arb(al)).gamma()
        print(al, d, n, "lower", decimal_bound(b, 6, "down"), "margin", decimal_bound(b - g, 6, "down"),
              "rem %.1e" % float(PickandsLattice(al, d).remainder(int(n))), "%.1f s" % (perf_counter() - t), flush=True)
