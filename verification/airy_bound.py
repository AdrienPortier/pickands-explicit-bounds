"""Certified evaluation of the Airy upper bound for the Pickands constant.

F(kappa) = sqrt(pi)/kappa * {1/2 - kappa^(2/3) * (E[Ai'(Q^2)/Ai(Q^2)] + sum_k E[R(a_k; Q)])},
Q normal with mean kappa^(-2/3)/2 and variance kappa^(2/3)/2, a_k the zeros of Ai, and
R(z; q) = int_0^oo exp((z-q^2)s - q s^2 - s^3/3) ds - 1/(q^2-z).
All integrals are enclosed with Arb. The omitted part of each integral and of the series is added
as a ball.
"""
import sys
from time import perf_counter
from flint import acb, arb, ctx

ctx.prec = 80
TOL = arb("1e-13")


def integral(f, a, b, pieces):
    a, b = arb(a), arb(b)
    total = arb(0)
    for i in range(pieces):
        x, y = a + (b - a) * i / pieces, a + (b - a) * (i + 1) / pieces
        value = acb.integral(f, x, y, abs_tol=TOL, rel_tol=TOL, eval_limit=20000)
        if not value.is_finite():
            raise ArithmeticError("integration failed")
        total += value.real
    return total


def F(kappa, terms=300):
    """Ball containing F(kappa)."""
    k13 = kappa ** (arb(1) / 3)
    k23 = k13 * k13
    m = 1 / (2 * k23)            # mean of Q
    var = k23 / 2                # variance of Q
    sd = var.sqrt()
    norm = 1 / (2 * arb.pi() * var).sqrt()
    # E[Ai'(Q^2)/Ai(Q^2)]. On the real line 0 <= -Ai'(x)/Ai(x) <= sqrt(x) + 1 for x >= 0.
    r = 9 * sd
    cm, cvar = acb(m), acb(var)

    def first(q, analytic):
        z = q * q
        return z.airy_ai(derivative=1) / z.airy_ai() * (-(q - cm) ** 2 / (2 * cvar)).exp()

    # On |q| <= 6 the integrand is evaluated. For x >= 1 the Riccati equation w' = w^2 - x of w = -Ai'/Ai gives
    # sqrt(x) + 1/(4x) - 5/(32 x^{5/2}) <= w(x) <= sqrt(x) + 1/(4x), which is used on |q| > 6.
    lo, hi, cut = m - r, m + r, arb(6)
    a, b = (lo if lo > -cut else -cut), (hi if hi < cut else cut)
    value = norm * integral(first, a, b, 24)

    def outer(q, analytic):
        return -(q + 1 / (4 * q * q)) * (-(q - cm) ** 2 / (2 * cvar)).exp()

    def outer_left(q, analytic):
        return (q - 1 / (4 * q * q)) * (-(q - cm) ** 2 / (2 * cvar)).exp()

    gap = arb(0)
    if hi > cut:
        value += norm * integral(outer, cut, hi, max(8, int(float(hi))))
        gap += 5 / (32 * cut ** 5)
    if lo < -cut:
        value += norm * integral(outer_left, lo, -cut, max(8, int(float(-lo))))
        gap += 5 / (32 * cut ** 5)
    value += arb(0, gap.upper())
    # tail: E[(|Q|+1); |Q-m| > 9 sd] <= ((m+1) + sd) * 2 * exp(-81/2)
    value += arb(0, ((m + 1 + sd) * 2 * (arb(-81) / 2).exp()).upper())
    # sum of E[R(a_k; Q)]: E exp(-Q^2 s - Q s^2) is a Gaussian integral.
    ck23, cm2 = acb(k23), acb(m)
    series = arb(0)
    last = None
    for k in range(1, terms + 1):
        a = arb.airy_ai_zero(k)
        A = acb(-a)

        def laplace(s, analytic):
            # E exp(-Q^2 s - Q s^2) with Q ~ N(m, var), 2 var = k23
            d = 1 + ck23 * s
            e = (-cm2 * cm2 * s - cm2 * s * s + ck23 * s ** 4 / 4) / d
            return ((-A * s - s ** 3 / 3 + e).exp()) / d.sqrt(analytic=analytic)

        def pole(q, analytic):
            return 1 / (q * q + A) * (-(q - cm) ** 2 / (2 * cvar)).exp()

        # exp(-Q^2 s - Q s^2 - s^3/3) <= 1 for s >= 0 and every real Q, so the tail is <= e^{-|a|S}/|a|
        S = 40 / (-a)
        term = integral(laplace, 0, S, 3) + arb(0, ((a * S).exp() / (-a)).upper())
        term -= norm * integral(pole, m - r, m + r, max(8, int(float(r)))) + arb(0, (2 * (arb(-81) / 2).exp() / (-a)).upper())
        series += term
        last = -a
    # Tail of the series: |E R(a_k;Q)| <= 2 E|Q|/|a_k|^3 + 2/|a_k|^4, and for k > K (Sturm comparison)
    # |a_k|^{3/2} >= |a_K|^{3/2} + c (k-K), c = (3/2) pi sqrt(|a_K|/(|a_K| + pi/sqrt|a_K|)).
    x = last ** (arb(3) / 2)
    c = arb(3) / 2 * arb.pi() * (last / (last + arb.pi() / last.sqrt())).sqrt()
    eq = m + sd
    tail = 2 * eq / (c * x) + 2 / (last * c * x)
    series += arb(0, tail.upper())
    return arb.pi().sqrt() / kappa * (arb(1) / 2 - k23 * (value + series))


def upper(alpha, kappa, terms=300):
    alpha, kappa = arb(alpha), arb(kappa)
    pre = ((alpha - 1) / arb.pi()).sqrt() * ((2 - alpha) * kappa / (alpha - 1).sqrt()) ** ((2 - alpha) / alpha)
    return pre * F(kappa, terms)


if __name__ == "__main__":
    t = perf_counter()
    for kappa in sys.argv[1:]:
        print(kappa, F(arb(kappa)).str(12), "%.1f s" % (perf_counter() - t), flush=True)
