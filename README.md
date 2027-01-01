# Explicit Non-Asymptotic Two-Sided Bounds for Pickands' Constants via Gaussian Comparison, Parabolic Airy Suprema, and Hunter–Worsley Inequalities

**Adrien Portier** · Master's student in Actuarial Science, UCLouvain, Belgium

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/pickands-explicit-bounds.pdf)
[![Hexagon](https://img.shields.io/badge/Hexagon-2612.09837v1-0d7a72.svg)](https://hexagonmath.org/2612.09837v1)
[![Zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.25869507.svg)](https://doi.org/10.5281/zenodo.25869507)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0008--5975--0419-A6CE39.svg)](https://orcid.org/0009-0008-5975-0419)
[![Code license: Apache-2.0](https://img.shields.io/badge/Code-Apache--2.0-blue.svg)](LICENSE)
[![Paper license: CC BY 4.0](https://img.shields.io/badge/Paper_license-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

The Pickands constant

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-pickands-def-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-pickands-def-light.svg">
    <img alt="Definition of the Pickands constant" src="assets/eq-pickands-def-light.svg">
  </picture>
</p>

is the exact leading coefficient in the high-level excursion probability $`\mathrm{P}(\sup_{t\in[0,T]} G(t)\gt u) \sim \mathcal{H}_\alpha T u^{2/\alpha}\bar\Phi(u)`$ of a stationary Gaussian process (and in Gaussian fluid-queue overflow asymptotics), where $`B_\alpha`$ is a fractional Brownian motion with variance $`|t|^\alpha`$. Its exact value is known only at $`\alpha=1`$ ($`\mathcal{H}_1=1`$) and $`\alpha=2`$ ($`\mathcal{H}_2=1/\sqrt{\pi}`$). The [manuscript](paper/pickands-explicit-bounds.pdf) proves explicit, non-asymptotic lower and upper bounds at fixed $`\alpha`$, evaluates them in outward-rounded ball arithmetic (with a ratio of the upper to the lower bound of at most 1.49 at the twenty exponents evaluated in $`(1,2)`$), and transfers them to finite-horizon Wills functionals and Piterbarg constants. This repository contains the [LaTeX source](paper/pickands-explicit-bounds.tex), the interval-arithmetic verification programs, and the scripts behind the tables and figures.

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

- *The two proved columns are rigorous.* Each bound is a theorem of the manuscript evaluated in ball arithmetic ([python-flint](https://github.com/flintlib/python-flint)), and the result is rounded outwards: the lower bound downwards, the upper bound upwards. There is one exception. For $`1.05\le\alpha\le1.40`$, the lower bound uses a recursion in double precision with safety factors that cover the rounding errors, under a stated assumption on the accuracy of the library functions. Theorems 1.1 and 1.2 do not use it. The exact value of $`\mathcal{H}_\alpha`$ therefore lies between them, with no statistical error. A floating-point search only chooses the free parameters of each bound; since the bounds hold for every choice of these parameters, this step needs no certification. The programs are in [`verification/`](verification/README.md).
- *The simulated column is not certified.* It is the Monte Carlo estimate of Dieker and Yakir (2014), on a grid of mesh $`2^{-18}`$ and a finite horizon, and it enters no proof. The error bars that these authors give are not confidence intervals either: they are bounds on the discretization error evaluated at the estimate, so they do not guarantee that the exact value lies inside. At every value of $`\alpha`$ in the table, the estimate lies between the proved bounds, which is a consistency check.
- *The width of the proved interval varies.* The ratio of the upper to the lower bound is at most $`1.49`$ at the twenty exponents between $`1`$ and $`2`$ in the manuscript. It is $`1.36`$ at $`\alpha=1.5`$, $`1.054`$ at $`\alpha=1.9`$, and $`1.002`$ at $`\alpha=1.998`$; the bounds are sharpest near $`\alpha=2`$, where both are exact.

- **The former conjecture fails on a whole interval (Theorem 1.1).** For every $`\alpha\in[1.76,2[`$, $`\mathcal{H}_\alpha\gt 1/\Gamma(1/\alpha)`$. The proof combines seventeen interval-arithmetic certificates, a monotonicity property that extends each certificate to the right (Proposition 1.6), and an explicit bound near $`2`$.
- **Explicit bounds near $`2`$ (Theorem 1.2).** For $`0\lt \varepsilon\le0.03`$,

```math
1+\frac{\varepsilon}{4}\log\frac{1}{\varepsilon}-0.38\,\varepsilon\ \le\ \sqrt{\pi}\,\mathcal{H}_{2-\varepsilon}\ \le\ 1+\frac{\varepsilon}{4}\log\frac{1}{\varepsilon}+0.72\,\varepsilon .
```

- **Upper bounds (Theorems 1.3 and 1.4).** Gaussian comparison with a Brownian motion plus an independent random slope yields an upper bound in terms of a Brownian motion with parabolic drift. A one-dimensional formula with the Airy function evaluates it, and two further bounds are elementary.
- **Lower bounds (Theorems 1.5 and 1.7).** Hunter–Worsley inequalities on a grid, with arbitrary sets of predecessors, yield finite sums of Gaussian probabilities in dimension at most three with an explicit tail remainder. With one well-chosen predecessor, the bound has a closed form in terms of the normal distribution function.
- **Lower bounds exact at both ends (Theorems 1.8 and 1.9).** A comparison with a random walk plus a random slope is exact at $`\alpha=1`$ and at $`\alpha=2`$. Proposition 1.10 gives upper bounds for $`\alpha\le1`$, and Proposition 1.11 an explicit lower bound for every $`\alpha\in\,]0,2]`$.
- **Simulation with a discretization error of known sign (Theorem 1.12).** If the values on a grid are joined by independent Brownian bridges, the resulting constant is an upper bound for $`\alpha\ge1`$ and a lower bound for $`\alpha\le1`$. For $`1\le\alpha\le2`$, a simulation therefore gives a value on each side of $`\mathcal{H}_\alpha`$, up to the statistical error and an explicit remainder of at most $`10^{-4}`$.

![Structure of the proofs](assets/proof-structure.png)

## Figures

![Proved bounds, earlier bounds, and simulated values](assets/bounds.png)

> Figure 1 of the manuscript. Proved bounds on $`\mathcal{H}_\alpha`$ (shaded), published simulated values (dots), and the two exact values (diamonds). (a) $`1\le\alpha\le2`$, with the earlier bounds (dotted) and the former conjecture $`1/\Gamma(1/\alpha)`$, which lies below the proved lower bound for $`\alpha\ge1.76`$ (Theorem 1.1). (b) $`0\lt\alpha\le2`$, on a logarithmic scale. For $`\alpha\lt0.45`$ the upper bound is that of Borovkov, Mishura, Novikov, and Zhitlukhin (2018); for $`\alpha\lt0.1`$ the lower bound is Proposition 1.11. The bounds for $`\alpha\lt1`$ do not become exact as $`\alpha\uparrow1`$, hence the jump at $`\alpha=1`$. The simulations enter no proof.

![Record increments on the grid](assets/record-increments.png)

> The idea of the lower bounds. A new record is compared with the running maximum. If only two earlier points are kept (circles), the increment can only become larger, and its expectation is an explicit Gaussian integral.

![Lower bounds of the difference between the Pickands constant and the former conjecture](assets/gamma-margin.png)

> Figure 2 of the manuscript. Lower bounds of $`\mathcal{H}_\alpha-1/\Gamma(1/\alpha)`$. Solid: the seventeen certificates, each one extended to the right until the next one. Dashed: the closed-form bound near $`2`$.

![One path of the interpolated process, and the simulated values on both sides](assets/bridge.png)

> Figure 3 of the manuscript. (a) One path of the process interpolated by Brownian bridges between the grid values (dots). (b) Simulated values of the lower side (grid) and of the upper side (interpolation) as functions of the mesh, for $`\alpha=1.5`$ and $`\alpha=1.9`$. The shaded regions contain the constant up to the simulation error.

## Reproduce the results

See the [verification guide](verification/README.md) for the full list of scripts and data files.

```sh
cd verification
python -m pip install -r requirements.txt
python interval_certificates.py   # Theorem 1.1
python near_two.py                # constants of Theorem 1.2
python new_bounds.py upper        # upper bounds
python new_bounds.py lower        # lower bounds
bash run_bridge.sh                # simulations of Theorem 1.12
bash run_mesh.sh
python cert_small.py              # bounds for alpha < 1
python new_tables.py              # tables and Figures 2 and 3
python plot_bounds.py             # Figure 1
```

## Build the paper

```sh
cd paper
latexmk -pdf pickands-explicit-bounds.tex
```

## Related papers

- [pickands-logarithmic-asymptotics](https://github.com/AdrienPortier/pickands-logarithmic-asymptotics): exact logarithmic asymptotics as $`\alpha\uparrow 2`$ ([Hexagon](https://hexagonmath.org/2612.09830v1)).
- [pickands-small-alpha-asymptotics](https://github.com/AdrienPortier/pickands-small-alpha-asymptotics): exact logarithmic asymptotics as $`\alpha\downarrow0`$ ([Hexagon](https://hexagonmath.org/2612.09840v1)).
- [pickands-nonexistence](https://github.com/AdrienPortier/pickands-nonexistence): nonexistence of closed-form formulas ([Hexagon](https://hexagonmath.org/2612.09844v1)).

## Use of AI

This paper was written with extensive help from Claude Opus (Anthropic), an AI tool. It assisted with the proofs, the programs and the text. The author directed the work and is responsible for its content. The author has checked and understood all parts of the paper. The paper has not been peer reviewed, and corrections are welcome as issues in this repository.

## Citation

```bibtex
@misc{portier2026pickandsbounds,
  title  = {Explicit Non-Asymptotic Two-Sided Bounds for {P}ickands' Constants via {G}aussian Comparison, Parabolic {A}iry Suprema, and {H}unter--{W}orsley Inequalities},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint, Hexagon 2612.09837v1},
  doi    = {10.5281/zenodo.25869507},
  url    = {https://hexagonmath.org/2612.09837v1}
}
```

## License

The paper is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the code under the [Apache License 2.0](LICENSE).
