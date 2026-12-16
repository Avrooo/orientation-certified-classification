# Certified counts of stable and admissible equilibria

Code and results for the manuscript "Certified counts of stable and admissible
equilibria through degenerate bifurcations and coefficient uncertainty".

## Run

`python run_all.py` runs the quick checks and `python run_all.py full` recomputes all
results, both in a separate copy. The scripts can also be run one by one. Scripts that
write `out_*.json` then overwrite the archived file in this folder.

Needs g++, MPFR and GMP (Debian/Ubuntu: `apt install g++ libmpfr-dev libgmp-dev`). The
engine is compiled automatically for each number of states.

| Command | Purpose | Time |
| --- | --- | --- |
| `python audit_sound.py` | Slab degree identity on 660 random slabs | about 15 min |
| `python degtest.py` | Degree routine on maps with known degree | 1 min |
| `python exact.py` | 25 polynomial systems against exact counts | 1 min |
| `python evcheck.py` | 26 systems, every count-changing event enclosed | 1 min |
| `python r5part.py` | Rabi n = 5, certified part of the range | 3 min |
| `python degen.py` | Degenerate events and number of states | 1 min |
| `python final.py` | Arch and reactor, random checks | 8 min |
| `python fullcost.py`, `python fullcost1.py` | Full-cost comparison, with and without splitting | 15 min |
| `python gapfair.py` | Splitting needed by the root search | 2 min |
| `python negative_tests.py` | Inputs that must be refused | 1 min |
| `python export_reference.py` | Exact reference counts from `research/`, rewrites `reference.json` | 1 min |
| `python figs.py`, `python tables.py` | Figures and tables | 1 min |
| `python audit_numbers.py` | Headline numbers of the paper from the result files | seconds |

Install the Python packages with `pip install -r requirements.txt`. Do not add
`-ffast-math`: the intervals rely on directed rounding.

## Use on your own model

```python
from slabpy import *
x,y,l = S.symbols('x y l')
m = Model([x**3 - l*x, y - x], [x, y], l, g=[x + 2], groups={'x>-2': [1]})
z = solve(m, -1.3, 1.7)
for c in z['cells']: print(c['lo'], c['hi'], dict(zip(z['names'], c['n'])))
```

A group lists conditions that must all hold. `'+J'` and `'-J'` stand for the sign
of the Jacobian determinant. Give `box=` for non-polynomial models.

## Limits

- One parameter; tested with up to four states.
- No count is given inside an event slab, and event types are not identified.
- Stable means linearly stable. Periodic orbits are not detected.
- Rabi n = 5 is certified only on [-1, 28.2].
