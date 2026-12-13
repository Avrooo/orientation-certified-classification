# Packaging verification

Executed from a clean extracted copy of the research tree using the preinstalled Python environment, not a fresh network installation.

- `smoke`: passed (fresh R2 atlas, 22 forced fallback events, exact sample comparison, 96 orientation identities, analytical nonregular examples).
- `audit`: passed (137 archived regular certificates and 95 newer certificates rechecked using the expanded evaluator; exact fallback and Duffing checks).
- `figures`: passed (all five plots regenerated; degree-seven count plot recreated with different styling).

The full and timing suites were not rerun for this packaging step. Logs here are new packaging verification logs, not replacement manuscript timing evidence. These checks do not constitute independent peer review or a full proof audit.

Environment: Python 3.13.5; SymPy 1.14.0; NumPy 2.3.5; pandas 2.2.3; mpmath 1.3.0; matplotlib 3.10.8.
