# Opt-in extended DPM investigation

Read ../EXTENDED_DPM_PROTOCOL.md, ../EXTENDED_DPM_THEORY.md,
../EXTENDED_DPM_AUDIT.md and ../EXTENDED_DPM_DIAGNOSTIC_UNITS.md before replay.
The final executive/technical reports and handoff determine scientific status.
Successful software execution is not posterior qualification or statistical gain.

## Environment and explicit builds

Run from the repository root in the existing locked Python3.11 environment.
No system installation is required. Set:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MTI_BP_WORK=/path/to/replication-work
export MTI_EDPM_WORK="$MTI_BP_WORK/edpm1"
```

The work root must contain the four exact archived inputs
pv2/dpm-{normal100,normal500,heavy100,heavy500}/parameters.npz. These are included
under inputs/ in the new archive, with hashes matching the original v2 archive.
No observation is regenerated from a guessed seed. Use a FRESH output directory
for a replay or different software; never overwrite the sealed historical run.
The old compiled caches are not needed:

```bash
python -c 'from research.bayesian_population.extended_dpm.fast import build; build()'
python -c 'from research.bayesian_population.native import build; build()'
python -c 'from research.bayesian_population.comp_validation.native import build; build()'
python -m research.bayesian_population.extended_dpm.tests
python -m research.bayesian_population.extended_dpm.controller plan
```

The plan command generates no draws. Other named stages explicitly execute
work. The controller checks locked NumPy/SciPy/pandas/matplotlib/mpmath,
Python3.11, R4.5.3/posterior1.7.0, immutable records and aggregate budget.
No automatic package installation or download occurs.

## Execution sequence

```bash
python -m research.bayesian_population.extended_dpm.controller audit
python -m research.bayesian_population.extended_dpm.controller audit-original
python -m research.bayesian_population.extended_dpm.controller scaling-final
python -m research.bayesian_population.extended_dpm.controller chains
python -m research.bayesian_population.extended_dpm.controller diagnostics
python -m research.bayesian_population.extended_dpm.controller chains-K40
python -m research.bayesian_population.extended_dpm.controller diagnostics-K40
python -m research.bayesian_population.extended_dpm.controller extensions
python -m research.bayesian_population.extended_dpm.controller unit-qualification
python -m research.bayesian_population.extended_dpm.qualification plan
python -m research.bayesian_population.extended_dpm.qualification targets
python -m research.bayesian_population.extended_dpm.qualification closed
python -m research.bayesian_population.extended_dpm.comparison choose
python -m research.bayesian_population.extended_dpm.comparison run
```

Use a persistent tmux session or an actual scheduler allocation. Jerez's original
execution uses sixteen low-priority single-thread workers on distinct physical
CPUs, with no exclusive allocation. Adapt concurrency to actual host policy;
having64 logical CPUs is not itself permission to consume all64. No old
development/confirmation command is invoked by this package. Original default
samplers, priors and MTI engines stay unchanged.

The initial stage registration commit is7b02289, the final corrected sampler
sources are atd39ab0e, and the diagnostic-unit amendment is978d3a2. Later
reports/receipts contain actual phase source maps, containing commits and
archive hashes. Raw prior/reproduction attempts precede some engineering
repairs; their precise execution sources are not misrepresented as the final
version. Phase5 qualification streams are independently registered in the
same initial configuration.

## Checkpoints, failures and continuation

`python -m research.bayesian_population.extended_dpm.status` reports live cell
progress, source-lock integrity, active worker RSS and completed charged CPU.
Active job CPU is reserved/monitored and charged when wait4 collects completion;
the completed ledger alone is not a live total of work in flight.

Each chain has immutable identity.json and atomic chunk-NNNNNN directories.
Each completed chunk has parameters.npz, actual draw IDs, diagnostics,
reconstruction metadata, complete allocation/parameter/RNG state and a manifest.
Checkpoints are250 sweeps, including warmup; warmup is never counted as retained.
No sampling RNG is consumed by reconstruction or diagnostic evaluation.
Serial/parallel coordinate outputs and interrupted/resumed prefixes are tested.

Completed jobs are verified/reused; existing incomplete job records cause a
refusal instead of an unrecorded restart. For an interrupted job, first ensure
its controller/process group has stopped. Preserve its job JSON/log and any
.working/.part artifacts in a separately named failed-attempt directory OUTSIDE
the chain's chunk glob. Keep sealed chunk directories intact. Re-submit the
SAME job/seed/source/config and original CPU affinity through the governed
controller; a completed source-matching checkpoint supplies the resume state.
Record the reconciliation. Never delete a bad chain or reuse a key for a new
scientific draw. Different source/dependency versions require a fresh output
root unless a separately documented compatibility audit proves continuation.

Old failed attempts are not pooled with exact same-seed replays. Initial
engineering failures and the reservation reconciliation remain in the ledger;
later wait4 records contain actual child/descendant CPU on failure as well as
success. Live process-tree monitoring and prelaunch reservations enforce the
ceiling; parent/controller overhead is charged too. Report administrative
conservative upper bounds distinctly from measured worker CPU.

## Meaning of outputs

- diagnostics/: original raw-unit benchmark, including genuine failures and
  the installed package's absolute-epsilon false-constant results.
- unit-diagnostics/: power-of-two unit correction, original records linked,
  tail indicators verified unchanged, physical MCSE restored. This does not
  relax thresholds or transform priors.
- qualification-* chains: fresh independent repetitions for corrected survivors.
- targets/: all retained primary eta.1/free functionals, all13 paths on128
  stratified draws, coupled100x moment/numerical refinement on64 draws/cohort.
- target-diagnostics/: separate model, numerical, rank/ESS, mean precision and
  credible-limit precision outcomes. Optimizer success does not qualify MCMC.
- functional-boundary-audit.json: later diagnostic interpretation, preserving
  all original flags. Solver-tolerance variation at active tilt−.1 is not
  qualified stochastic information. Six original engineering flags correspond
  to zero interpreted full-functional passes; decision inference is separate.
- closed-decisions/: optional independent-bank target checks. MCMC limits are
  approximate and dependence-aware; no IID binomial guarantee is available.
- report/: read-only CSV/JSON/PNG/PDF export from preserved evidence.
- scientific/: immutable source/protocol selection lock and independent paired
  panel, or explicit NOT_RUN evidence when no configuration qualifies. Generating
  metadata never enter comparison_fit.py. Read EXTENDED_DPM_COMPARISON_PROTOCOL.md.

The collapsed model is an infinite-DPM partition posterior, reconstructed with
bounded omitted kernel moments. The blocked K20/K40 model is a finite
last-stick-one approximation. They are not exactly the same target. Stored
residual moment bounds describe the omitted coordinate tail; explicitly rescale
retained mass/moments or add normalization terms when using them. Scaling and
offsets also transform raw moment bounds. Closed-action code implements this.

Full posterior optimizer inference and fixed-action decision inference have
different qualification gates. A failed width-price precision gate is not proof
that an independently qualified interval probability is wrong. Conversely, an
approved candidate is not a shortest-feasible-interval certificate, frequentist
coverage theorem or demonstration of improvement over BB/directDP.

## Export and archive

```bash
python -m research.bayesian_population.extended_dpm.numerical_audit
python -m research.bayesian_population.extended_dpm.failure_audit
python -m research.bayesian_population.extended_dpm.truth_audit
python -m research.bayesian_population.extended_dpm.report report
python -m research.bayesian_population.extended_dpm.release_checks
python -m research.bayesian_population.extended_dpm.planning
# Inspect the exported figures and write scientific-figure-inspection.json.
python -m research.bayesian_population.extended_dpm.evidence
# Commit the reviewed reports, source and compact evidence before packaging.
python -m research.bayesian_population.extended_dpm.archive
python -m research.bayesian_population.extended_dpm.final_resource
```

Export is read-only and refuses an existing output label. Archive requires clean
committed sources and no live project workers/telemetry, acquires the controller
lock, preserves failed/incomplete evidence, includes source and exact inputs,
and verifies every payload member plus the whole compressed-file hash. It omits
rebuildable shared libraries/bytecode. Packaging writes its receipt AFTER the
archive: an archive cannot contain its own final hash or completed CPU charge.
The archive's 20261217 filename is the registered stage identifier; actual job
and completion timestamps are recorded independently. Redirect packaging output
outside MTI_EDPM_WORK so an actively written log is not part of its own payload.

The release gate includes `score_audit.py`: independent density quadrature at
every available sealed policy action, including the exact normalized represented
weights of randomized comparators. It verifies numerical scores and constraint
classifications without calling the analytic truth scorer, fitting or optimization.
The receipt is `policy-score-quadrature-audit.json`; this is a verification of
existing results, not another scientific replication or a calibration test.

The archive also includes work/source-history.bundle, verified complete Git
history through its recorded packaging source commit. An offline checkout is:

```bash
mkdir replay-repository
git -C replay-repository init
git -C replay-repository fetch /absolute/archive/work/source-history.bundle HEAD
git -C replay-repository checkout --detach FETCH_HEAD
```

Copy the archived inputs/pv2 and inputs/cv1 directories to a fresh MTI_BP_WORK.
Install/use the recorded environment, explicitly build the native libraries, and
use a fresh MTI_EDPM_WORK. The frozen comparator can be rebuilt from that checkout
with `python -c 'from research.bayesian_population.population_validation_v2.frozen import build; build()'`;
this uses the preserved historical Git commit and never edits run16 in place.

For a historical scientific replay, preserve the archived comparison-lock.json
in the fresh scientific/ directory before comparison execution. This fixes the
original method, controls, source hashes and seeds; reranking algorithms using
new machine timings would instead define another selection. Compute a fresh
resource forecast and keep the global ceiling. Resource-gated extraction
availability can differ on another machine even with identical stochastic
streams; do not promise cross-platform identity of wall/CPU costs or cap outcomes.
The bitwise checks refer to the tested locked stack and explicit saved prefixes.
The archive retains one-off engineering counts, figure inspection and incident
receipts as evidence. Reexecuting these commands in a fresh work root is distinct
from inspecting those historical receipts or copying them into a new run.
