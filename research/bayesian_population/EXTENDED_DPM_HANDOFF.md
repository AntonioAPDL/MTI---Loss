# Extended DPM handoff

Use the final executive report and evidence receipts for the completion verdict.
A running controller or a successful software test is not scientific qualification.

## Complete-panel verdict, 18 December 2026

All 192 independent datasets and 12 cells are complete; zero simulation runs remain.
The study seal is10:00:14 AM Boston (EST), and automatic reports/checks were ready
at 10:08:32 AM. No MTI simulation worker remains active. The full scientific panel,
final figure and tables have been reviewed. Required software and final protection/
crosslink/quadrature checks pass. Optional UBSan remains unavailable.

Read `EXTENDED_DPM_EXECUTIVE_REPORT.md` for all12 cell results and
`EXTENDED_DPM_NEXT_STAGE_PLAN.md` for the completed analysis and proposed follow-up.
The latter replaces the earlier160-case provisional recommendation. Numerical
transport, boundary/argmin qualification and saved-bank model criticism are the
worthwhile next tasks. No larger stochastic study is launched by that plan.

No DPM default is promoted. Full-functional inference remains unqualified.
Large-sample widths improve in three laws and worsen in three relative to BB;
small-sample failures include approved actions. R16 provides no matched-reliability
advantage or common .95 floor. Keep all failures and Range backups.

The pre-packaging governed cost was78.4223 CPU hours out of 256; measured peak
aggregate worker-tree memory was6.3964 GiB. Final delivery receipts supersede
that cost snapshot. The archive contains the clean source/evidence packaging
commit; subsequent receipt/publication metadata have their own release commit.
The external archive receipt and compact `delivery/` records provide the exact
source, archive SHA, resource total and offline-restore evidence. The remote
publication receipt is recorded after pushing and independently checking refs.

## Exact locations and lineage

- Checkout: `/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-STAGE16`.
- Workspace: `/home/jaguir26/projects/interval-coverage/MTI-Jerez`.
- Raw work: `/data/muscat_data/jaguir26/mti_bayesian_population_runs/edpm1`.
- Python: `/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python`.
- Archive: `/data/muscat_data/jaguir26/mti_bayesian_population_runs/archives/mti-extended-dpm-v1-20261217.tar.gz`.
- Public destination: `AntonioAPDL/MTI---Loss`, main and
  `research/mti-extended-dpm`; publication requires final receipt/ref verification.
- Baseline `a663b38d5f6f6b00cbcf62a1b61c95869841f1ff`; initial protocol `7b02289`;
  corrected sampler `d39ab0e`; diagnostic amendment `978d3a2`;
  scientific source lock `804f8db`. Later reporting/audit commits do not alter
  these frozen scientific sources. Exact full hashes are in Git/receipts.

The main manuscript, Stage16 and the two companion repositories remain protected.
The read-only companion checkouts are:

| Checkout | Preserved HEAD |
|---|---|
| `/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/RQR-GIBBS` | `150a7b7d8da2ebba61fed66674c8a044e550c33d` |
| `/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-EXTENSIONS` | `488d072507f977362ba6c2890e02692e81df9d72` |

Their clean-tree and exact-HEAD checks are recorded in release-checks.json.
They are not runtime dependencies of the new samplers. A fresh scientific replay
without those checkouts must describe the original-server protection audit as
historical evidence, rather than claiming to have rerun that companion check.
No original development/confirmation schedule is reopened. New scientific streams
use entropy18379305412760689117, phase6, law/n/replicate coordinates in the unchanged
generator. Fit seeds use separate coordinates beginning(6,1000,ordinal,purpose).
BB/DP further separate each purpose by(771,model_index),0BB/1DP. Actual seeds and
data hashes are stored for every case; generating metadata never enter the fitter.

## Read these first

1. `EXTENDED_DPM_TECHNICAL_REPORT.md` and the executive report.
2. `EXTENDED_DPM_PROTOCOL.md`, `EXTENDED_DPM_COMPARISON_PROTOCOL.md`,
   `EXTENDED_DPM_DIAGNOSTIC_UNITS.md` and `EXTENDED_DPM_THEORY.md`.
3. Compact evidence and external `comparison-lock.json`, final resource,
   release-check and archive receipts.
4. `extended_dpm/README.md` for execution details and immutable checkpoint rules.

Population/state qualification, numerical/truncation accuracy, full functional
precision, fixed-action probability precision and statistical adequacy are distinct.
The post-gate boundary audit also prevents calling solver-tolerance variation
around active tilt−.1 qualified stochastic information. Six original heavy-tail
functional flags remain in the evidence, with zero interpreted full passes.
No configuration passed the global full-functional gate. Fixed-global collapsed
and split/merge passed all four decision fixtures; efficiency selected split/merge.
The independent exploratory panel evaluates that frozen decision policy including
all Range backups. Its functional results are descriptive. R16 cannot establish
calibration, superiority or matched reliability. BB/DP full functional UQ remains
unqualified. Frozen Strict/Dense apply only to positive strictly ordered n500 data.

## Reproduce without overwriting existing work

Verify the delivery archive's whole SHA256 and its member manifest first. Extract
into a fresh directory. Recover the exact source and full ancestor history from
`work/source-history.bundle` using the offline Git commands in the package README.
Use the locked Python3.11/R4.5.3/posterior1.7.0/compiler environment. No automatic
installation or dependency upgrade is part of a replay.

```bash
cd /absolute/path/to/replay-checkout
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MTI_BP_WORK=/absolute/path/to/fresh-replay-work
export MTI_EDPM_WORK="$MTI_BP_WORK/edpm1"
mkdir -p "$MTI_BP_WORK" "$MTI_EDPM_WORK"
cp -a /absolute/path/to/extracted/inputs/pv2 "$MTI_BP_WORK/"
cp -a /absolute/path/to/extracted/inputs/cv1 "$MTI_BP_WORK/"
python -c 'from research.bayesian_population.native import build; build()'
python -c 'from research.bayesian_population.comp_validation.native import build; build()'
python -c 'from research.bayesian_population.extended_dpm.fast import build; build()'
python -m unittest research.bayesian_population.extended_dpm.tests -v
```

Follow the package execution sequence for audit, multicore benchmark, increasing
chains, raw/corrected diagnostics, independent confirmation and gated targets.
Build the frozen comparator in the fresh disposable export before a scientific
replay. Preserve the original baseline manifest with its byte/mode information
for protection checks; a different environment or file mode must be documented.
Do not copy old completed job receipts into a fresh execution and claim they
represent new execution. To inspect original results, verify the archived shards
directly instead of regenerating observations or guessing seeds.

## Inspect or resume an interrupted execution

Read the existing session log and confirm its controller/process group before
starting another. Never signal unrelated Jerez jobs. The controller lock prevents
competing owners. Scientific source/protocol/config hashes must match the
registered lock. Completed cells are immutable and reused; completed predictions
and reference actions are manifest-verified. Changed software requires a new
versioned investigation or an explicit compatibility audit.

For a genuinely interrupted job, preserve its JSON/log/result and partial working
directories outside the completed chunk glob. Verify every completed chunk, then
resume the identical seed, observations, controls and original CPU affinity.
The general controller deliberately refuses an unexplained incomplete job record;
do not delete it to bypass reconciliation. Keep all charges, failed states and
source identities. Repeated same-seed draws are not independent observations.

The whole-case budget is 7200CPU seconds; functional extraction has a separately
registered1800CPU-second cap. Whole16-case cells must fit the remaining allocation
before launch. The global ceiling remains256 aggregateCPU hours including failures,
verification and packaging. No user approval is needed merely to continue within
the existing authorization; exceeding it or changing scientific scope needs a
new decision.

## Recorded monitoring interruption

The first n=100 cell required an operational continuation after a live scratch
scan raced an atomic checkpoint-directory rename. Inspect external
`controller-scan-recovery/plan.json`, `prepared.json`, `operational-tests.json`,
`resume-invocations.json` and `resume-receipt.json`. The original failed log is
`scientific-comparison-final.log`; the continuation log is
`scientific-comparison-continuation.log`. The intermediate resume log is
`controller-scan-recovery/resume.log`. Never overwrite those records.

All interrupted cases retain their original data, seeds, controls and affinities;
completed prefixes are verified before and after resumption. The two original
completed n=100 cases are reused. Resource reconciliation retains a conservative
one-core wall bound and reduces remaining per-invocation reservations so the
original total case cap is unchanged. The final release gate verifies this
history and all completed-prefix hashes. Total elapsed study time is recorded
separately from the frozen continuation summary's wall clock.

## Completion checks

After all production exits, export/inspect the evidence, run `release_checks`,
commit the validated additions, and create the verified archive. Its receipt is
necessarily outside its own payload. Run `final_resource` after packaging, then
commit the final receipts and handoff. The publication receipt records the exact
release commit; verify both remote branch hashes and a clean working tree.
Copy the final usage ledger with the delivery receipts and verify its SHA256
against final-resource.json; its sum includes packaging and the preserved
reservation reconciliation. The earlier report/resources.csv is a snapshot.
The archive records its earlier packaging source commit, not a fictitious
self-containing final hash. Keep this distinction when citing the release.

Any future log-domain truncated-Gamma repair, different prior, adaptive procedure,
broader numerical qualification or confirmatory experiment must preserve this
study and use a separately committed design. A specific repair candidate is not
permission to replace unfavorable recorded outcomes.

## Verified final delivery identities

- Raw packaging source commit: 7d5f231707d3dc55da56fc9382e88a3b35db0e60.
- Archive: /data/muscat_data/jaguir26/mti_bayesian_population_runs/archives/mti-extended-dpm-v1-20261217.tar.gz.
- Archive whole SHA256: 6bc3c858dfa8fd2aa0cb0d4adfa589a098a9c7310872af38f2cfbb5da529439f.
- Compressed bytes: 17428470392; payload members: 277918.
- Member hashes, sizes, modes, embedded manifest, fresh offline source restore
  and frozen-reference history/tree: PASS.
- Final CPU charge: 79.032464924 hours, within 256.
- Sampled peak aggregate worker-tree memory:
  6.396420 GiB.
- Final ledger and receipt copies: evidence/extended_dpm_v1/delivery/.
- Full historical bundle is in the archive's work/source-history.bundle.
- Supplementary19-case saved-bank review and portable replay script:
  evidence/extended_dpm_v1/delivery/SAVED_BANK_REVIEW.md. It is later
  deterministic postprocessing of archived raw inputs, not a new fitted result.

The final release commit is the Git commit carrying these receipts, intentionally
later than the archive's source commit. After committing, verify main and
research/mti-extended-dpm against origin. The external publication receipt is
/data/muscat_data/jaguir26/mti_bayesian_population_runs/edpm1/publication-20261218.json.
It records exact final local and remote hashes and clean-tree status after push.
No self-containing commit/archive hash is claimed.
