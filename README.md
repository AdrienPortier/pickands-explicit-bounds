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
| 1.5 | 0.5898 | 0.9533 | 0.7727 |
| 1.8 | 0.6062 | 0.7218 | 0.6585 |
| 1.9 | 0.5950 | 0.6475 | 0.6176 |
| 1.95 | 0.5843 | 0.6091 | 0.5944 |
| 1.998 | 0.5658 | 0.5669 | 0.5663 |

**How exact are these numbers.**

- *The two proved columns are rigorous.* Each bound is a theorem of the manuscript evaluated in ball arithmetic ([python-flint](https://github.com/flintlib/python-flint)), and the result is rounded outwards: the lower bound downwards, the upper bound upwards. The exact value of $\mathcal{H}_\alpha$ therefore lies between them, with no statistical error. A floating-point search only chooses the free parameters of each bound; since the bounds hold for every choice of these parameters, this step needs no certification. The programs are in [`verification/`](verification/README.md).
- *The simulated column is not certified.* It is the Monte Carlo estimate of Dieker and Yakir (2014), on a grid of mesh $2^{-18}$ and a finite horizon, and it enters no proof. The error bars that these authors give are not confidence intervals either: they are bounds on the discretization error evaluated at the estimate, so they do not guarantee that the exact value lies inside. At every value of $\alpha$ in the table, the estimate lies between the proved bounds, which is a consistency check.
- *The width of the proved interval varies.* The ratio of the upper to the lower bound is $1.62$ at $\alpha=1.5$, $1.09$ at $\alpha=1.9$, and $1.002$ at $\alpha=1.998$; the bounds are sharpest near $\alpha=2$, where both are exact.

- **Upper bounds (Theorem 1.1).** Slepian comparison with a Brownian motion plus an independent random slope yields an exact parabolic Airy formula and two elementary upper bounds; as $\alpha\uparrow2$ the upper bound matches the exact logarithmic correction.
- **Lower bounds and disproof near $2$ (Theorem 1.2, Corollary 1.3).** Hunter–Worsley inequalities on a grid yield finite sums of Gaussian probabilities in dimension at most three with an explicit tail remainder, certifying $\mathcal{H}_\alpha\gt 1/\Gamma(1/\alpha)$ at eleven values of $\alpha$ from $1.8865$ to $1.998$.
- **Exact-endpoint lower bound and $\alpha\le1$ (Theorem 1.4, Proposition 1.5).** A second lower bound via a Brownian time change with random slope is exact at both $\alpha=1$ and $\alpha=2$; Proposition 1.5 treats $\alpha\le1$.

![Structure of the proofs (Figure 2 of the manuscript)](assets/proof-structure.png)

## Illustration

![Exact values, proved bounds and simulated values](assets/known-values.png)

> Figure 1 of the manuscript. Exact values at $\alpha=1$ and $\alpha=2$, proved two-sided bounds from this paper, and published simulated values (Dieker–Yakir and Choi). The exact value lies between the two proved curves at the points where they are evaluated; the lines between these points only guide the eye. The simulations enter no proof.

## Reproduce the checks

See the [verification guide](verification/README.md) for the full list of scripts and data files.

```sh
cd verification
python -m pip install -r requirements.txt
python certify.py --original      # lower bounds behind Corollary 1.3
python make_tables.py             # Tables 3 and 4, Figure 3
python known_values.py            # Table 1
python make_figures.py            # Figure 1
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
