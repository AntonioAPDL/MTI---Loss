# Stage B.1 — prior characterization and reproducibility handoff

This opt-in research extension characterizes the frozen A hierarchy and two
historical references. It does not alter the MTI paper, Stage A, Stage 16,
old evidence or any posterior method. Start with PRIOR_REPORT.md for the
executive interpretation and decision; it consolidates the requested
EXECUTIVE, DECISION and HANDOFF material. ELICITATION.md lists the missing
expert facts; MODEL_CARD.md gives exact priors; MECHANISM_DESIGN.md gives
prospective B.2/B.3 gates. Nothing automatically launches the next stage.

## Exact versions and locations

- Starting verified main: 48edff70b50637a82ff73f46a68a5a8d531d950f.
- Protocol registration: 9c7474e (full SHA recoverable through Git).
- Allocation amendment: 28c5013; explicit user authorization for serial prior-only
  execution, one numerical thread, 8 charged CPU-hours, 1 GiB new private output.
- Bank generator source: see immutable BANK_LOCK.json in the evidence package;
  source commit df7935d. It is distinct from later deterministic reporting code.
- Config SHA256: fb4902f5a3d8556c8dffb988a1abe0f69a9baf8f6109598b09c6d517ea80ed88.
- Branch: research/mti-stage-b1-prior-qualification, normally integrated into main.
- Source directory: research/bayesian_population/stage_b1_prior_qualification.
- Evidence: research/bayesian_population/evidence/stage_b1_prior_qualification_v1.
- Private root:
  /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1_prior_qualification_v1_20261218.
- Worktree: the private root's worktree/ directory. The original checkout is
  preserved separately; its local main need not advance when remote main does.
- Python: /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python.
  No installation or new native code was required.

## Safe readback, tests and exact prefix replay

Run from the B.1 worktree in bash. These are foreground commands; do not start
another study bank merely to inspect completed results.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MTI_B1_WORK=/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1_prior_qualification_v1_20261218
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
cd "$MTI_B1_WORK/worktree"
"$PY" -m research.bayesian_population.stage_b1_prior_qualification.cli status
"$PY" -m research.bayesian_population.stage_b1_prior_qualification.cli validate
"$PY" -m research.bayesian_population.stage_b1_prior_qualification.replay --domain real --prior analytical-A --bank 0 --replicate 0
"$PY" -m research.bayesian_population.stage_b1_prior_qualification.cli build
```

Tests/builds/replays append new timestamped attempt records and CPU charges.
Replay regenerates the exact registered atom prefix, checks bitwise arrays,
global center and residual, and adds zero independent prior populations.
Replicate IDs 0..511, bank 0/1, priors analytical-A/original/fixed and domains
real/positive are explicit. Twelve representative bank prefixes were replayed
successfully; the final manifest verifier hashes all 6,144 records/checkpoints/
arrays. Checkpoints contain RNG states for exact continuation. A fresh larger
study or changed prior needs its own authorization and registration.

The original sequence was register → validate → deterministic → timing-pilot
→ prior-banks → same-prefix quantile review → summarize → report → build.
Generation commands remain opt-in and allocation/G1 guarded. They are **not**
instructions to run new draws now. The current completed root is append-only.
summarize writes a fresh analysis directory; it does not rewrite bank records.
report.main() initially creates docs/ exclusively; rebuild the supplied TeX
directly, rather than invoking the initial report-source constructor again.
For an independent restored study, use a new direct child root whose name starts
stage_b1_prior_qualification_v1_, supply explicit authorized allocation and
frozen registration, then validate first. Do not copy an old allocation as
permission for new computation.

## Evidence and interpretation

evidence/manifest.json hashes the compact delivery contents. Large tables and
exact raw logs use deterministic gzip where needed; decompress with gzip -dc.
The raw log hash and compressed hash are both recorded, with a roundtrip check.
Every population record has an ID and SHA; selected functional failures stay
in the denominator. Analysis is conditional on numerical kernel accuracy.
Zero formal certificates are claimed. Width, paired price, endpoints,
displacement, contact and exact events have separate status.

PRIOR_THEORY.tex distinguishes proofs from conditional numerical implications;
TEST_REPORT.md distinguishes independent checks from historical inherited
evidence. Library/platform/BLAS versions are in environment.json. Full historical
130-test and native sanitizer checks were not repeated. Archive/raw preservation
counts from prior stages are labelled inherited; the 696-file baseline and all
B.1 record hashes are checked fresh. No copyrighted source PDFs enter Git.

## Next session

Read PRIOR_REPORT.md, ELICITATION.md, gate-matrix.json and final delivery/readback
receipts. Confirm no new expert evidence has arrived before considering B.2.
If it has, record the domain, physical scale, prior bounds and acceptable
exceedance probabilities independently. A changed A requires a new protocol;
these banks cannot qualify a change. Address numerical precision only for
scientifically needed targets. Do not treat missing elicitation as a need to
launch more posterior fits. No remaining B.1 jobs require monitoring.
