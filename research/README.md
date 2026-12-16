# Version 1: orientation-based classification

Exact intrinsic event isolation with certified local verification. Archived at
[doi:10.5281/zenodo.25163696](https://doi.org/10.5281/zenodo.25163696). In version 2
it provides the exact reference counts. Run the commands below from the top folder
of the repository; paths are relative to it.

## Method
The approach combines exact intrinsic event isolation, numerical event localization in the original equations, rigorous interval verification, orientation-based count propagation, and exact fallback. At a regular fold the sign of the verified approximate inverse C gives the real-root-count jump 2 sign(det C). At a transverse admissibility boundary it is combined with the original Jacobian orientation. The implementation supports the bivariate polynomial families and strict coordinate positivity studied in the manuscript, not every system covered by the general theory.

## Installation and reproduction
Use Python 3.13.5, the original experiment environment. Install the pinned dependencies. Run without Python optimization (assertions are used for verification).

Windows PowerShell:
```powershell
py -3.13 -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe reproduce.py smoke
```
Linux/macOS:
```bash
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py smoke
```

Use the same environment's Python for the following commands:

| Command | Purpose |
| --- | --- |
| `python reproduce.py smoke` | Small fresh atlas and exact count comparison; forced fallback tests |
| `python reproduce.py audit` | Audit all 232 saved local certificates, exact orientation identities, nonregular and Duffing checks |
| `python reproduce.py full` | Randomized systems, Duffing, forced fallback, archived event replay, exact checks, leading forms and seed sensitivity |
| `python reproduce.py timing` | Matched Rabi and pencil timings, including shared-partition Gröbner comparison |
| `python reproduce.py figures` | Recreate five plots from archived data (Rabi styling may differ) |

Each run copies the research tree into a separate directory under `runs/`, preserving the archived evidence. Full and timing runs may be expensive. Actual timings depend on hardware. No full degree-eight through degree-ten atlas is claimed.

## Repository layout
- `reproduce.py`: isolated reproduction runner
- `requirements.txt`: pinned dependencies
- `research/v4.py`: integrated atlas and exact fallback
- `research/replay.py`, `direct_seed.py`, `jet_seed.py`: local event verification and proposals
- `research/deps/`: exact algebra, interval arithmetic and comparator routines
- `research/reference_atlas/`: earlier event partitions and exact reference counts
- `research/*.csv`, `*.log`: original numerical records and benchmark results
- `research/*.pdf`: five scientific figures
- `research/README_V3.md`, `README_V4.md`: historical provenance and limitations
- `docs/EVIDENCE.md`: map from scientific claims to files and commands
- `docs/RELEASE.md`: GitHub/Zenodo release checklist
- `CITATION.cff`, `.zenodo.json`: citation and release metadata

Original research filenames and data are retained for provenance. Use the new runner, rather than historical instructions, for current reproduction. The unpublished manuscript PDF and TeX are deliberately omitted from this repository.

## Scope of reported evidence
29 configurations, 242 events (232 local certificates, 10 exact nonregular events), and 271 matched open-interval counts. The first 137 regular-event replays use pre-existing partitions; 105 events are from new randomized and Duffing studies. Repeated seed trials and forced failures are separate. Exact interval sample comparisons do not independently verify every algebraic event value. The SymPy lexicographic comparator uses a shared event partition, not an independent optimized end-to-end classifier. There is no universal speedup or complete bit-complexity claim. Completed Rabi atlas coverage is through degree seven. See the historical README files for further limitations.

