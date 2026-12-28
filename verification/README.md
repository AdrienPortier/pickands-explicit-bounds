# Verification

Python 3.10 or later.

```sh
python -m pip install -r requirements.txt
python interval_certificates.py   # Theorem 1.1, writes interval-certificates.csv
python near_two.py                # constants of Theorem 1.2
python new_bounds.py upper        # writes new-upper.csv
python new_bounds.py lower        # writes new-lower.csv
bash run_bridge.sh                # writes bridge.csv
bash run_mesh.sh                  # writes bridge-mesh.csv
python cert_small.py              # writes small-alpha-bounds.csv
python new_tables.py              # tables and Figures 2 and 3, from the files above
python plot_bounds.py             # Figure 1
```

The two simulation scripts use up to nine processes and take the longest.

| File | Content |
| :--- | :--- |
| `certify.py` | Normal probabilities and Hunter–Worsley lower bounds with immediate predecessors (Theorem 1.5) in ball arithmetic. |
| `pair_bound.py` | Theorem 1.5 with the predecessors 1 and <i>m</i> − 1. |
| `interval_certificates.py` | The seventeen certificates of Theorem 1.1. |
| `slope_bound.py` | Random slope on the lattice (Theorem 1.8), in double precision with safety factors. |
| `airy_bound.py` | One-dimensional Airy formula (Theorem 1.4). |
| `near_two.py` | Constants of Theorem 1.2. |
| `new_bounds.py` | Best lower and upper bounds at each exponent. |
| `bridge_mc.py`, `run_bridge.sh`, `run_mesh.sh` | Simulation of both sides of Theorem 1.12. |
| `cert_small.py`, `small-alpha-bounds.csv` | Lower and upper bounds for <i>α</i> < 1 (Theorem 1.5, Proposition 1.10). |
| `new_tables.py` | Tables and Figures 2 and 3 of the paper. |
| `plot_bounds.py` | Figure 1 of the paper. |
| `make_tables.py`, `known_values.py` | Bounds of Theorem 1.3 and earlier bounds, used for comparison. Run them before `new_tables.py`, which writes the final tables. |
| `certificates.csv`, `frontier.csv`, `frontier-fine.csv`, `bounds.csv`, `known-values.csv` | Inputs and values of these comparisons. |
| `dieker_yakir.csv`, `choi.csv` | Published simulated values, for comparison only. |

A numerical search proposes the parameters. Each bound is then evaluated at fixed decimal inputs with [python-flint](https://github.com/flintlib/python-flint) and rounded outwards. No simulated value enters a proof.
