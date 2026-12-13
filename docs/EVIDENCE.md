# Evidence map
All paths below are relative to `research/`. Original results are preserved and fresh runs are separate.

| Experiment | Evidence | Script |
| --- | --- | --- |
| 137 regular-event replays | `jet_replay.csv`, `jet_replay_events.csv`, `reference_atlas/` | `replay.py` |
| Expanded evaluator audits | `certificate_audit.csv`, `new_certificate_audit.csv` | `audit_saved.py`, `audit_new.py` |
| Randomized polynomial families | `random_summary.csv`, `random_cells.csv`, `random_events.csv` | `v4.py random random` |
| Duffing adaptation | `duffing_summary.csv`, `duffing_cells.csv`, `duffing_events.csv`, `duffing_independent_audit.csv` | `v4.py duffing duffing`, `duffing_audit.py` |
| Forced fallback | `forced_summary.csv`, `forced_cells.csv`, `forced_events.csv` | `v4.py forced forced`, `audit_v4.py` |
| Orientation identities and nonregular audit | `orientation_algebra_audit.csv`, `nonregular_audit.csv` | `audit_v4.py` |
| Seed sensitivity | `seed_sensitivity.csv` | `stress_seed.py` |
| Degree-seven reference | `reference_atlas/physical7_cells.csv`, `reference_atlas/audit7_verified_samples.csv` | `replay.py R7 fresh` |
| Matched V3 timing | `matched_jet_all.csv`, `matched_medians.csv` | `benchmark_v3.py` |
| Matched V4 timing | `bench.log`, `benchmark_v4_recovered.csv`, `benchmark_v4_medians.csv` | `bench_v4.py`; `recover_bench.py` for historical log recovery |
| Leading-form audit | `leading_audit.csv` | `leading_audit_v4.py` |
| Conditioning estimates | `conditioning_v2.csv`, `conditioning_V1_archived.csv` | archived calculations (not recomputed by runner) |
| Plots | five figure PDFs | `figures_v4.py` regenerates four; `figure_rabi.py` plots the same archived Rabi counts (styling may differ) |

The older exploratory timing files are retained but are not final timing statistics. The original empty `r8.log` is retained because the degree-eight attempt exceeded the time cap without a completed result. Historical README files document additional limitations. Independent computational checks are not independent peer review.
