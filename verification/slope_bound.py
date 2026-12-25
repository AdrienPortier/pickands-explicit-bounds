"""Certified evaluation of the lattice lower bound with one random slope.

For alpha in [1,2], a mesh delta and numbers 0 = c_0 <= c_1 <= ... <= c_M such that
  c_j (c_k - c_j) <= (k^alpha - j^alpha - (k-j)^alpha)/2  for 1 <= j < k <= M,
  v_m = m^alpha - c_m^2 is nondecreasing,
the Pickands constant is at least (1/delta) * int phi(z) P(z) dz, where P(z) is computed by the
backward recursion of the paper. The value functions are log-concave, so that the geometric
interpolation of lower bounds at the nodes is a lower bound between the nodes.
The Gaussian weights are enclosed with Arb and rounded down. The sums have nonnegative terms.
"""
import numpy as np
from flint import arb, ctx

ctx.prec = 64
R2 = arb(2).sqrt()
R2PI = (2 * arb.pi()).sqrt()


def Phi(x):
    return (-x / R2).erfc() / 2


def phi(x):
    return (-x * x / 2).exp() / R2PI


def down(x):
    """A double that is at most x."""
    y = float(x.lower())
    return max(y - 1e-15 * abs(y) - 1e-300, 0.0)


def check(alpha, c):
    """Verify the two hypotheses with interval arithmetic."""
    M = len(c)
    p = [arb(k) ** alpha for k in range(M + 1)]
    cc = [arb(0)] + c
    for j in range(1, M + 1):
        if not cc[j] >= cc[j - 1]:
            return False
        if not (p[j] - cc[j] ** 2 - p[j - 1] + cc[j - 1] ** 2 > 0):
            return False
        for k in range(j + 1, M + 1):
            if not (cc[j] * (cc[k] - cc[j]) < (p[k] - p[j] - p[k - j]) / 2):
                return False
    return True


def weights(mu, s, h, N):
    """Lower bounds of A_d = P(d h <= xi < (d+1) h) and B_d = E[(xi - d h); same event]/h, xi ~ N(mu, s^2)."""
    mf, sf = float(mu), float(s)
    lo = max(int(np.floor((mf - 8 * sf) / h)), -N)
    hi = min(int(np.ceil((mf + 8 * sf) / h)), 2 * N)
    A, B = np.zeros(hi - lo), np.zeros(hi - lo)
    ha = arb(h)
    x = (lo * ha - mu) / s
    P0, f0 = Phi(x), phi(x)
    for i, d in enumerate(range(lo, hi)):
        x = ((d + 1) * ha - mu) / s
        P1, f1 = Phi(x), phi(x)
        a = P1 - P0
        A[i] = down(a)
        B[i] = down(((mu - d * ha) * a + s * (f0 - f1)) / ha)
        P0, f0 = P1, f1
    return lo, A, B


def survival(alpha, u, c, z, h, N, exact=True):
    """Lower bound of P(z)."""
    M = len(c)
    cc = [arb(0)] + c
    p = [arb(k) ** alpha for k in range(M + 1)]
    r = (2 * u).sqrt()
    y = np.arange(N + 1) * h
    V = -np.expm1(-y) * (1 - 1e-14)         # E_1 <= y
    slope = np.diff(V)                       # concave: chords are lower bounds
    for k in range(M, 0, -1):
        mu = u * (p[k] - p[k - 1]) - r * z * (cc[k] - cc[k - 1])
        s = r * (p[k] - cc[k] ** 2 - p[k - 1] + cc[k - 1] ** 2).sqrt()
        lo, A, B = weights(mu, s, h, N)
        first = k == 1
        # nodes y_i = i h (i = 0..N), or y_i = -i h (i = 0..N) for the first step
        W = np.zeros(N + 1)
        a = np.concatenate([V[:-1]]); b = slope
        # sum_j V_j A_{j-i} + slope_j B_{j-i}, 0 <= j < N
        full = np.correlate(a, A, "full") + np.correlate(b, B, "full")
        # entry t of full: sum_j a_j A_{j-t+len(A)-1}; j - i = lo + index -> i = t-(len(A)-1)-lo
        idx = np.arange(N + 1) * (-1 if first else 1) + (len(A) - 1) + lo
        ok = (idx >= 0) & (idx < len(full))
        W[ok] = full[idx[ok]]
        # the last cell [N h, oo)
        mf, sf = float(mu), float(s)
        for i in range(N + 1):
            t = (N + i if first else N - i) * h
            if t < mf + 8 * sf:
                W[i] += V[-1] * (down(1 - Phi((arb(t) - mu) / s)) if t > mf - 9 * sf else 1 - 1e-15)
        V = W * (1 - 1e-12)
        if not first:
            slope = V[:-1] * np.log(V[1:] / V[:-1]) * (1 - 1e-9)
            slope = np.maximum(slope, 0)
    # int_0^oo e^{-t} V_0(-t) dt
    pos = V > 1e-200
    n = int(np.argmin(pos)) if not pos.all() else N + 1
    sig = np.log(V[:n - 1] / V[1:n]) / h * (1 + 1e-12) + 1e-12
    total = np.sum(V[:n - 1] * np.exp(-y[:n - 1]) * -np.expm1(-(1 + sig) * h) / (1 + sig))
    return total * (1 - 1e-10)


def bound(alpha, delta, c, h=0.02, N=600, zlo=-4.5, zhi=4.5, nz=30, verify=True):
    alpha, delta = arb(alpha), arb(delta)
    c = [arb(x) for x in c]
    if verify and not check(alpha, c):
        raise ArithmeticError("the hypotheses on c are not verified")
    u = delta ** alpha
    zs = [arb(zlo) + (arb(zhi) - arb(zlo)) * i / nz for i in range(nz + 1)]
    P = [survival(alpha, u, c, z, h, N) for z in zs]
    total = Phi(zs[0]) * arb(P[0])
    for i in range(nz):
        if P[i + 1] <= 0:
            break
        s = (arb(P[i + 1]) / arb(P[i])).log() / (zs[i + 1] - zs[i])
        total += arb(P[i]) * (-s * zs[i] + s * s / 2).exp() * (Phi(zs[i + 1] - s) - Phi(zs[i] - s))
    return total / delta


def profile(alpha, M, K, beta):
    """Profile used in the tables: linear up to K, then of order m^(alpha-1). Floating point."""
    m = np.arange(1, M + 1.0)
    x = m / K
    psi = np.where(x < 1, x, 1 + beta * (np.maximum(x, 1) ** (alpha - 1) - 1))
    r = 1 / psi[0] ** 2
    for j in range(M - 1):
        k = np.arange(j + 1, M)
        g = (m[k] ** alpha - m[j] ** alpha - (m[k] - m[j]) ** alpha) / 2
        d = psi[j] * (psi[k] - psi[j])
        q = d > 1e-14
        if q.any():
            r = min(r, (g[q] / d[q]).min())
    while np.diff(np.r_[0, m ** alpha - r * psi ** 2]).min() <= 1e-6:
        r *= 0.995
    c = np.sqrt(r) * psi * (1 - 1e-5)
    return ["%.6f" % x for x in c]


if __name__ == "__main__":
    from time import perf_counter
    t = perf_counter()
    c = profile(1.5, 18, 2.0, 1.5)
    print("0.6241 expected near:", bound("1.5", "0.28", c, h=0.04, N=300, nz=16).str(8), perf_counter() - t)
    t = perf_counter()
    print(bound("1.5", "0.28", c, h=0.02, N=600, nz=16).str(8), perf_counter() - t)
    t = perf_counter()
    print(bound("1.5", "0.28", c, h=0.02, N=600, nz=32).str(8), perf_counter() - t)
