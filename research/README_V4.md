# AMC-V4: orientation-based certified classification

Submission candidate and reproducibility archive. The manuscript is AMC_V4_manuscript.tex / .pdf. The software is a research prototype, not a public repository release. Author verification, declarations, bibliographic checks and a permanent public deposit remain necessary. The mathematical theory covers finite-free polynomial families under the stated hypotheses; implemented localization is bivariate with strict coordinate positivity.

## Environment and commands
Python 3.13.5, package versions in requirements.txt. From this directory (Linux shell):
```
python -m pip install -r requirements.txt
export PYTHONPATH="$PWD/deps:$PWD"
export OPENBLAS_NUM_THREADS=1
export USE_JET=1
python v4.py random random
python v4.py duffing duffing
python v4.py forced forced
python audit_v4.py
python duffing_audit.py
python audit_new.py
python leading_audit_v4.py
python replay.py R1,R2,R3,R4,R5,R6,R7,P22,P23,P33,FHN fresh
python audit_saved.py fresh_events.csv fresh_audit.csv
python stress_seed.py
python bench_v4.py R5,P33
python figures_v4.py
pdflatex -interaction=nonstopmode AMC_V4_manuscript.tex
pdflatex -interaction=nonstopmode AMC_V4_manuscript.tex
```
Runs may take different amounts of time. Some symbolic computations are expensive. The saved results are retained separately from new outputs if extracted into a fresh directory. The original V3 results and README_V3.md are historical comparators; reference_atlas contains their event data. The forced tests bypass localization deliberately. Nonregular cases use exact algebraic-point calculations; simple-event fallback uses exact adjacent counts and the proved boundary rule. Known numerical exceptions trigger fallback; unexpected software errors propagate. The optional partition_data argument is for controlled experiments only and must be derived from the same exact event polynomial.

## Evidence and limitations
- 137 archived regular-event replays, 148 open-interval counts. 95 new verified local certificates, 10 exact nonregular events, 123 new open-interval counts (16 randomized and 2 Duffing adaptations). Totals: 242 events, 232 local, 271 intervals across 29 configurations. Replays reuse previously isolated intervals; new runs construct partitions. Independent sample counts do not by themselves verify the global partition or all algebraic boundary values.
- audit_v4.py checks 48 transformed fold and 48 transformed boundary identities and six exact analytic nonregular families. Forced test: 22 events / 27 intervals. These checks are independent computations, not independent researcher peer review.
- duffing_audit.py independently checks 20 intervals and 18 event values by scalar monotone-branch analysis. The published Duffing model is adapted to a constant load with chosen couplings and positivity conditions; not a reproduction of the published numerical experiment.
- The exact SymPy lexicographic point solver uses shared event partitions and exact univariate filtering. It is an external computational algebra baseline, not an optimized end-to-end parametric classification package. bench.log retains printed timing rows. The original streaming CSV lost rows during file synchronization; recover_bench.py recovers complete repetitions from printed full precision values. The R6 trial lacking a completed lex run is excluded. Fresh matched V4 timing medians use three repetitions per R5 and P33. Archived V3 timing results are separately identified. Timings are from shared compute, not dedicated hardware.
- Degree-eight atlas attempt exceeded 75 seconds; no completed degree-eight result. Degrees nine and ten were not fully attempted. leading_audit.csv verifies only the leading forms at t=1/10 through n=10. Completed classification remains n<=7.
- The 272 seed tests are repeated starts at 68 existing events; 270 passed. They are not 272 independent problems. Two rational singleton intervals have coinciding narrow starts.

The manuscript does not claim universal speedup, complete bit-complexity, or independent verification of every event value. Review the source, proofs, references and raw evidence before submission.
