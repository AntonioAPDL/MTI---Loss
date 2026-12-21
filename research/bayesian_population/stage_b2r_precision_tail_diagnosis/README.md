# Stage B.2R — estimator-specific posterior and tail diagnosis

Start with PROTOCOL.md, TARGET_DICTIONARY.json, THEORY_ADDENDUM.md and config.json.
Fresh64 aggregate CPU-hour budget,6-hour initial refinement,6.4-hour delivery
reserve. All971 prior tracked paths immutable. Model and sampler are inherited
from B2; only conditional output/qualification policy and gated scientific
runners are added. B2's old UNRESOLVED verdict and zero science counts remain.

Private root:
/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
cd /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220/worktree
"$PY" -m research.bayesian_population.stage_b2r_precision_tail_diagnosis.pipeline status
```

`pipeline execute` is idempotent for completed jobs and derives scientific
prerequisites from hashed actual fit identities, tests and config. A bounded
supervisor owns unique IDs/PIDs, heartbeat/state chunks, explicit caps and
completed receipts. It exits at the registered stop, never auto-launches B3.
Do not run a second supervisor. Resume only its exact recorded source; source
or PID mismatch fails closed. The64-hour allowance is not permission to spend
the balance after the protocol stops.

`python -m ...validation` runs new estimator tests plus65 relevant unchanged B2
tests. Regression writes are rerouted only to new private software directories;
original roots remain read-only. Test costs belong to B2R, not old allocations.
Scientific CRP/datasets are created only after R2, external mechanisms only
after R3. Software n5 CRP and conjugate-normal power fixtures are not scientific
datasets. Never count inner populations/posterior samples as independent data.

After execution, read B2R_REPORT.md, DECISION.md, TEST_REPORT.md, GATES.json/CSV,
artifacts/B2R_ADVISOR_REPORT.pdf and HANDOFF.md. Final external private receipts
record actual Git readback, budget, archive/Git restore and completed zero-worker
state; their hashes cannot self-reference the commit/archive they identify.
