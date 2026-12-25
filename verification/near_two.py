"""Certified constants of the explicit two-sided bound for epsilon = 2 - alpha <= 0.03.

Lower constant c1: a^2 = eps/2 in the closed-form bound. Upper constant c2: contact length gamma = C sqrt(eps), C^(2/3) = 0.6.
"""
from flint import arb, ctx

ctx.prec = 120
E0, Y, SQ = arb("0.03"), arb("0.5"), (2 * arb.pi()).sqrt()


def Psi(c):
    tail = (c / arb(2).sqrt()).erfc() / 2
    return ((1 + c * c) * tail - c * (-c * c / 2).exp() / SQ) / 2


total = arb(0)
for k in range(1, 100):
    k = arb(k)
    h = (k + 1) * (k + 1).log() - k * k.log()
    r = h * (1 + (1 + k ** (E0 / 2)) / (2 * k)) / 2
    total += 2 * r / (1 - E0 * r) ** 2 * Psi((Y / (2 * r)).sqrt() * (k ** (1 - E0 / 2) + 1 - E0 * r))
S = total + arb("1e-20")
L0 = (1 / E0).log()
c1 = (S + Y / 6) * (E0 * L0 / 4).exp()
print("S =", S.str(8), " c1 <=", c1.str(8))

A = arb(2) ** (arb(1) / 3) * arb("0.996193019928363")          # Janson, Louchard, Martin-Loef, Eq. (2.5)
C23 = arb("0.6"); logC = C23.log() * 3 / 2
theta = (-(1 - E0).log() / 3 + E0 * L0 / 6 - E0 * logC / 3).exp()
s0 = E0 * C23 * theta
# E[Z^2 e^{sZ}]/2 <= integral of (x + s x^2/2) e^{sx} min(1, 2 exp(-4 x^{3/2}/(3 sqrt 3))) dx, by upper Riemann sums
b = 4 / (3 * arb(3).sqrt()); n = 4000; h = arb(20) / n
m2 = arb(0)
for i in range(n):
    x0, x1 = h * i, h * (i + 1)
    m2 += h * (x1 + s0 * x1 * x1 / 2) * (s0 * x1).exp() * min(arb(1), 2 * (-b * x0 * x0.sqrt()).exp(), key=lambda v: float(v))
m2 += arb("1e-20")
a1 = C23 * theta * A + E0 * C23 ** 2 * theta ** 2 * m2
d = a1 - arb("0.5") - logC / 2
w = E0 * (L0 / 4 + d)
c2 = d + E0 * (L0 / 4 + d) ** 2 * w.exp() / 2
print("m2 =", m2.str(6), " c2 <=", c2.str(8))
q = -arb("0.5").digamma()
print("Gamma: slope", (((q * E0 / (2 * (2 - E0))).exp() - 1) / E0).str(8), " threshold", (-4 * (arb("0.506") + arb("0.38"))).exp().str(6))
