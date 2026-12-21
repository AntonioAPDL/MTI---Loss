# Stage B.2R reproducibility and next-session handoff

Read B2R_REPORT.md, DECISION.md, GATES.json/CSV, THEORY_ADDENDUM.md and
TARGET_DICTIONARY.json. Actual scientific gates at source generation:
{"R0": "PASS", "R1": "PASS", "R2": "UNRESOLVED", "R3": "NOT RUN", "R4": "NOT RUN", "R5": "NOT ESTABLISHED", "R6": "NOT RUN"}.
The frozen old B2 verdict is unchanged. All971 starting tracked paths, main
manuscript/supplement, Stage16, companion repositories and earlier adverse
evidence remain untouched. This optional population track does not delay paper
coauthor review. No B3 or optimizer/contact study is launched.

## Exact roots and source

Private root: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220
Research checkout: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220/worktree
Research branch: research/mti-stage-b2r-precision-tail-diagnosis
Remote: https://github.com/AntonioAPDL/MTI---Loss
Actual sampling source: 1707e9dcc3ba8028cf7eceaf04508cfc42a2a547
Frozen config SHA256: 16d7d1a31fc5141414ff680f02fbf5c198ee8f0c6eed468d319e4d178c7783c8
Original main checkout remains deliberately untouched at
/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-STAGE16.
Verified current main after publication is in /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220/verified-main.
Final main/research/integration hashes and time are in FINAL_REMOTE_READBACK.json.
No same-commit self hash is invented. Reports/evidence may have a later commit
than sampling; identities and original Git blobs record the actual run version.

AUTHOR_AUTHORIZATION.json / IMPLEMENTATION_BRIEF.txt contain the fresh64 CPU-hour
mandate and hash. INFRASTRUCTURE.json records standalone host/affinity,8 workers,
one BLAS/OMP thread, nice5,1GiB worker AS,12GiB stage-private files; R children
inherit the AS cap. ENVIRONMENT.json gives exact Python/NumPy/SciPy/mpmath/R/
posterior/pdflatex and preserved companion heads. No copied old allocation used.
baseline.json protects all971 prior bytes/filesystem/Git modes. The old B2 usage
ledger is also verified unchanged at final acceptance.

## Safe status and bounded command

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
cd /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220/worktree
"$PY" -m research.bayesian_population.stage_b2r_precision_tail_diagnosis.pipeline status
"$PY" /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220/health.py
```

The original bounded launch was `python -m
research.bayesian_population.stage_b2r_precision_tail_diagnosis.pipeline execute`
from the exact registered source and environment. There is no need to launch
it again after completion. Completed-stage execute reads the existing marker;
it cannot start scientific jobs to bypass a failed gate. Exact source/PID
checks prevent duplicate jobs on resume; a changed source cannot silently
continue a partial chain. A future new scientific protocol is a separate decision.

The focused test command is `python -m
research.bayesian_population.stage_b2r_precision_tail_diagnosis.validation`.
It appends a new private software attempt and charges actual current authority;
do not pretend an old copied authorization grants a new allocation. The exact
test names, source/config/log hashes and output routing are in TESTS-*.json and
tests/*/verdict.json. Standalone document rebuild needs only committed TeX and
figures, not the private bank or Python authorization.

## Data, outputs and numerical scope

fits/<ID>/identity.json records data SHA, full run-source files, parameters,
actions, role and frozen config. Four chain directories have warmup states,
partition/g/PCG64 checkpoints and compact NPZ raw/RB/RB_atoms/error/state/labels.
No giant full atom bank is duplicated. Conditional inner RNG keys are explicit;
first inner full G is genuine, never an average masquerading as a posterior draw.
jobs/ has actual launch PIDs, caps, inputs, heartbeats/logs and completion receipts.
All attempts/failed or unrun IDs remain. Successful diagnostic input CSVs are
reconstructable from saved chunks, source and recorded matrix/hash metadata;
R results/logs stay. Failed input CSVs are preserved.

Qualification attempted8 fresh fits/32 chains: 6 PASS and
2 UNRESOLVED. g precision, direct population means, marginal
distribution/CDF checks and optional q are distinct. The nuisance g mean .02
cutoff is conservative and not a primary paper estimand; where Rhat/ESS pass,
its miss does not itself demonstrate bad functional precision or tail learning.
It remains in force here, with no outcome-informed tolerance or scope change.
Fresh positive n8 tail-M2 MCSE raw1 .0360, nested4 .0278, primary conditional RB
.0134 at same saved-bank cost. Finite-bank MCSE does not necessarily decrease
monotonically with inner replication; preserve extreme values and block analysis.

ESTIMATOR_COMPARISON.json gives matched saved-bank estimates, A/B projections,
actual fit CPU and block sensitivity. RUN_SOURCE_AND_REPLAY.json verifies every
actual source Git blob, data SHA, chunk SHA, four first emissions per complete
fit and first saved checkpoint successor for chain0. These are exact replays,
not independent new experiments. Private raw data, latent labels and arrays are
not published. Software n5 CRP and256 conjugate-normal fixtures are not science.

SBC_NOT_RUN.json / mechanism_NOT_RUN.json contain complete planned IDs and
reasons when gates close; if phases run, SBC_RESULTS.json / MECHANISM_RESULTS.json
record all independent datasets/target counts and failure/ambiguity sensitivity.
The scientific default is64 own-model datasets (32/domain),32 conditional-count
mechanism datasets plus6 nonredundant known-partition fits. Two body-only oracle
fits are prospectively omitted. Neither posterior draws nor oracle fits are
independent datasets. Unconditional .95 reliability/superiority is not tested.

## Actual recovery and final acceptance

B2R_GIT_RECOVERY.bundle preserves full history; B2R_INCREMENTAL.tar.gz includes
only new B2R source/compact evidence and private arrays/diagnostics/logs/scripts.
No old massive raw archives are duplicated. FINAL_RECOVERY.json gives their
exact SHA256, bytes, actual clone/restore directories and all-member byte/mode
checks. REPRODUCIBLE_BUILD.json records an actual bitwise advisor rebuild from
the recovered committed source/figures. Document command, from docs/:

```bash
mkdir /path/to/NEW-output-directory
SOURCE_DATE_EPOCH=1797811200 FORCE_SOURCE_DATE=1 \
pdflatex -interaction=nonstopmode -halt-on-error \
  -output-directory=/path/to/NEW-output-directory B2R_ADVISOR_REPORT.tex
# Repeat the same pdflatex command two more times.
```

Advisor source suppresses the path-dependent trailer ID; no scientific datum
is changed by document metadata. The Git bundle is actually cloned, the archive
actually extracted safely and every byte/mode checked. Source-only document
rebuild does not require historical bank objects or new stochastic work.
Full numerical diagnostic replay additionally requires private arrays and exact
recorded environment/source. Use explicit recovered data paths for readback;
do not accidentally write into old roots from a new checkout.

Final receipts are FINAL_REMOTE_READBACK.json, FINAL_GATES.json,
FINAL_RESOURCE.json, FINAL_RECOVERY.json and INTEGRATION_VALIDATION.json. Source
R6 points to the post-publication external acceptance to avoid a hash cycle.
Final acceptance is not claimed until real recovery, integration tests and
main/research readback pass. Final metadata is external to its own archive/commit.

No active/queued scientific job remains at final delivery. Read the exact
qualification limit and scientific usefulness before deciding on any future
study; unused CPU does not reopen a closed gate. Practical A remains NOT
ESTABLISHED, full optimizer/contact/L2/B3 NOT RUN. Main paper proceeds independently.
