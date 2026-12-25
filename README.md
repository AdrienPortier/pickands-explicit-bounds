# Explicit Non-Asymptotic Two-Sided Bounds for Pickands' Constants via Gaussian Comparison, Parabolic Airy Suprema, and Hunter–Worsley Inequalities

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/pickands-explicit-bounds.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The Pickands constant

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-pickands-def-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-pickands-def-light.svg">
    <img alt="Definition of the Pickands constant" src="assets/eq-pickands-def-light.svg">
  </picture>
</p>

is the leading coefficient in the tail of the maximum of a stationary Gaussian process, where $B_\alpha$ is a fractional Brownian motion with variance $|t|^\alpha$. Its exact value is known only at $\alpha=1$ ($\mathcal{H}_1=1$) and $\alpha=2$ ($\mathcal{H}_2=1/\sqrt{\pi}$). The [manuscript](paper/pickands-explicit-bounds.pdf) proves explicit, non-asymptotic lower and upper bounds at fixed $\alpha$, evaluated in outward-rounded interval arithmetic. This repository contains the [LaTeX source](paper/pickands-explicit-bounds.tex), the interval-arithmetic verification programs, and the scripts behind the tables and figures.

## Results

| <i>α</i> | Proved lower bound | Proved upper bound | Simulation (Dieker–Yakir) |
| :--- | :--- | :--- | :--- |
| 1.1 | 0.7564 | 1.0358 | 0.9424 |
| 1.3 | 0.6668 | 0.9926 | 0.8533 |
| 1.5 | 0.6532 | 0.8874 | 0.7727 |
| 1.8 | 0.6316 | 0.7035 | 0.6585 |
| 1.9 | 0.6072 | 0.6395 | 0.6176 |
| 1.95 | 0.5902 | 0.6055 | 0.5944 |
| 1.998 | 0.5660 | 0.5668 | 0.5663 |

**How exact are these numbers.**

- *The two proved columns are rigorous.* Each bound is a theorem of the manuscript evaluated in ball arithmetic ([python-flint](https://github.com/flintlib/python-flint)), and the result is rounded outwards: the lower bound downwards, the upper bound upwards. The exact value of $\mathcal{H}_\alpha$ therefore lies between them, with no statistical error. A floating-point search only chooses the free parameters of each bound; since the bounds hold for every choice of these parameters, this step needs no certification. The programs are in [`verification/`](verification/README.md).
- *The simulated column is not certified.* It is the Monte Carlo estimate of Dieker and Yakir (2014), on a grid of mesh $2^{-18}$ and a finite horizon, and it enters no proof. The error bars that these authors give are not confidence intervals either: they are bounds on the discretization error evaluated at the estimate, so they do not guarantee that the exact value lies inside. At every value of $\alpha$ in the table, the estimate lies between the proved bounds, which is a consistency check.
- *The width of the proved interval varies.* The ratio of the upper to the lower bound is at most $1.49$ at the twenty exponents between $1$ and $2$ in the manuscript. It is $1.36$ at $\alpha=1.5$, $1.06$ at $\alpha=1.9$, and $1.002$ at $\alpha=1.998$; the bounds are sharpest near $\alpha=2$, where both are exact.

- **The former conjecture fails on a whole interval (Theorem 1.7).** For every $`\alpha\in[1.76,2[`$, $`\mathcal{H}_\alpha>1/\Gamma(1/\alpha)`$. The proof combines seventeen interval-arithmetic certificates, a monotonicity property that extends each certificate to the right (Proposition 1.4), and an explicit bound near $2$.
- **Explicit bounds near $2$ (Corollary 1.6).** For $`0<\varepsilon\le0.03`$,

```math
1+\frac{\varepsilon}{4}\log\frac{1}{\varepsilon}-0.38\,\varepsilon\ \le\ \sqrt{\pi}\,\mathcal{H}_{2-\varepsilon}\ \le\ 1+\frac{\varepsilon}{4}\log\frac{1}{\varepsilon}+0.72\,\varepsilon .
```

- **Upper bounds (Theorems 1.1 and 1.2).** Gaussian comparison with a Brownian motion plus an independent random slope yields an upper bound in terms of a Brownian motion with parabolic drift. A one-dimensional formula with the Airy function evaluates it, and two further bounds are elementary.
- **Lower bounds (Theorems 1.3 and 1.5).** Hunter–Worsley inequalities on a grid, with arbitrary sets of predecessors, yield finite sums of Gaussian probabilities in dimension at most three with an explicit tail remainder. With one well-chosen predecessor, the bound has a closed form in terms of the normal distribution function.
- **Lower bounds exact at both ends (Theorems 1.8 and 1.9).** A comparison with a random walk plus a random slope is exact at $\alpha=1$ and at $\alpha=2$. Proposition 1.10 treats $\alpha\le1$.
- **Simulation without discretization bias (Theorem 1.11).** If the values on a grid are joined by independent Brownian bridges, the resulting constant is an upper bound for $\alpha\ge1$ and a lower bound for $\alpha\le1$. A simulation therefore gives a value on each side of $`\mathcal{H}_\alpha`$, and the only errors left are the statistical one and an explicit remainder of at most $10^{-4}$.

![Structure of the proofs (Figure 2 of the manuscript)](assets/proof-structure.png)

## Illustration

![Exact values, proved bounds and simulated values](assets/known-values.png)

> Figure 1 of the manuscript. Exact values at $\alpha=1$ and $\alpha=2$, proved two-sided bounds from this paper, and published simulated values (Dieker–Yakir and Choi), with the bounds known before. The exact value lies between the two proved curves at the points where they are evaluated; the lines between these points only guide the eye. The simulations enter no proof.

![Lower bounds of the difference between the Pickands constant and the former conjecture](assets/gamma-margin.png)

> Figure 3 of the manuscript. Lower bounds of $`\mathcal{H}_\alpha-1/\Gamma(1/\alpha)`$. Solid: the seventeen certificates, each one extended to the right until the next one. Dashed: the closed-form bound near $2$.

![One path of the interpolated process, and the simulated values on both sides](assets/bridge.png)

> Figure 4 of the manuscript. (a) One path of the process interpolated by Brownian bridges between the grid values (dots). (b) Simulated values of the lower side (grid) and of the upper side (interpolation) as functions of the mesh, for $\alpha=1.5$ and $\alpha=1.9$. The shaded regions contain the constant up to the simulation error.

## Reproduce the checks

See the [verification guide](verification/README.md) for the full list of scripts and data files.

```sh
cd verification
python -m pip install -r requirements.txt
python interval_certificates.py   # Theorem 1.7
python near_two.py                # constants of Corollary 1.6
python new_bounds.py upper        # upper bounds
python new_bounds.py lower        # lower bounds
bash run_bridge.sh                # simulations of Theorem 1.11
bash run_mesh.sh
python new_tables.py              # tables and figures
```

## Build the manuscript

```sh
cd paper
latexmk -pdf pickands-explicit-bounds.tex
```

## Citation

```bibtex
@misc{portier2026pickandsbounds,
  title  = {Explicit Non-Asymptotic Two-Sided Bounds for {P}ickands' Constants via {G}aussian Comparison, Parabolic {A}iry Suprema, and {H}unter--{W}orsley Inequalities},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint}
}
```
