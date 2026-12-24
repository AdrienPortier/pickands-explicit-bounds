# Verification

Python 3.10 or later.

```sh
python -m pip install -r requirements.txt
python certify.py --original      # lower bounds behind Corollary 1.3
python make_tables.py             # Tables 3 and 4, Figure 3
python known_values.py            # Table 1
python make_figures.py            # Figure 1
```

| File | Content |
| :--- | :--- |
| `certify.py` | Hunter–Worsley lower bounds (Theorem 1.2) in ball arithmetic. |
| `make_tables.py` | Upper bounds of Theorem 1.1, lattice bound (7.1), earlier bounds. |
| `known_values.py` | Lower and upper bounds next to the published simulated values. |
| `certificates.csv`, `frontier.csv`, `frontier-fine.csv` | Fixed inputs and certified values used in Table 4. |
| `dieker_yakir.csv`, `choi.csv` | Published simulated values, for comparison only. |

A numerical search proposes the parameters. Each bound is then evaluated at fixed decimal inputs with [python-flint](https://github.com/flintlib/python-flint) and rounded outwards. The simulated values enter no proof.
