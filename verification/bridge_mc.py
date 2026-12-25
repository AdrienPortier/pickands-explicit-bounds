"""Two-sided enclosure of the Pickands constant by simulation, without truncation or discretization bias.

For a window of n cells of length delta, A_n = E[max over the window of exp(X)], with X on the lattice only,
and Abar_n is the same quantity when X is interpolated by independent Brownian bridges. For alpha >= 1,
    (A_{2n}-A_n)/(n delta) - R_{n,delta} <= H_alpha <= (Abar_{2n}-Abar_n)/(n delta).
Both expectations are sums over the starting site k after the change of measure at site k. The n sites in the
middle of the large window and the pairs of sites near its ends are simulated separately (stratification).
Usage: python bridge_mc.py alpha delta paths processes
"""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import erfc, gamma, gammaincc

SITES = 4                                    # starting sites used on each path


def eigenvalues(alpha, N):
    k = np.arange(N + 1.0)
    r = (abs(k + 1) ** alpha + abs(k - 1) ** alpha - 2 * k ** alpha) / 2
    lam = np.fft.rfft(np.concatenate([r, r[-2:0:-1]])).real
    lam = np.concatenate([lam, lam[-2:0:-1]])
    assert lam.min() > -1e-8
    return np.sqrt(np.maximum(lam, 0) / len(lam))


def remainder(alpha, T, delta):
    z, p = T ** alpha / 4, 1 / alpha
    return (4 ** p * gammaincc(p + .5, z) * gamma(p + .5) / np.sqrt(np.pi) - T * erfc(np.sqrt(z))) / delta ** 2


def horizon(alpha, delta, tol=1e-4):
    T = 4.0
    while remainder(alpha, T, delta) > tol:
        T *= 1.03
    return int(np.ceil(T / delta / 4)) * 4


def run(args):
    alpha, delta, n, paths, seed = args
    rng = np.random.default_rng(seed)
    N, u = 2 * n, delta ** alpha
    root = eigenvalues(alpha, N)
    j = np.arange(N + 1.0)
    mid, edge = [], []
    for it in range(paths // 2):
        Y = np.fft.fft(root * (rng.standard_normal(2 * N) + 1j * rng.standard_normal(2 * N)))[:N]
        for inc in (Y.real, Y.imag):
            B = np.concatenate([[0.0], np.cumsum(inc)])
            E = rng.exponential(size=N)

            def ratios(k, lo, hi):
                X = np.sqrt(2 * u) * (B[lo:hi + 1] - B[k]) - u * abs(j[lo:hi + 1] - k) ** alpha
                a, b = X[:-1], X[1:]
                s = np.exp(a).sum()
                m = (a + b + np.sqrt((a - b) ** 2 + 4 * u * E[lo:hi])) / 2
                return np.array([np.exp(a.max()) / s, np.exp(m.max()) / s])

            shift = rng.integers(0, n // SITES)
            mid.append(np.mean([ratios(n // 2 + shift + i * (n // SITES), 0, N) for i in range(SITES)], axis=0))
            if it % 10 == 0:
                k = rng.integers(0, n)                      # left end if k < n/2, right end otherwise
                if k < n // 2:
                    edge.append(ratios(k, 0, N) - ratios(k, 0, n))
                else:
                    edge.append(ratios(k + n, 0, N) - ratios(k + n, n, N))
    return np.array(mid) / delta, np.array(edge) / delta


if __name__ == "__main__":
    alpha, delta, paths, procs = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    n = horizon(alpha, delta)
    with ProcessPoolExecutor(procs) as pool:
        parts = list(pool.map(run, [(alpha, delta, n, paths // procs, 1000 * int(alpha * 100) + s) for s in range(procs)]))
    mid, edge = (np.concatenate([p[i] for p in parts]) for i in (0, 1))
    value = mid.mean(0) + edge.mean(0)
    se = np.sqrt(mid.var(0, ddof=1) / len(mid) + edge.var(0, ddof=1) / len(edge))
    R = remainder(alpha, n * delta, delta)
    print(f"{alpha},{delta},{n},{len(mid)},{value[0]:.5f},{se[0]:.5f},{value[1]:.5f},{se[1]:.5f},{R:.1e},{abs(edge.mean(0)).max():.1e}", flush=True)
