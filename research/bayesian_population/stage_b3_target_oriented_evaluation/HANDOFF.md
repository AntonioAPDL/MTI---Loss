# Stage B.3 reproducibility and next-session handoff

Scientific decision: MIXED_REGIMES; practical A NOT ESTABLISHED.
All 102 core fits, nine fixed continuations and the two historical engineering
continuations are finished. No further stochastic work is queued or authorized.
Final repository/recovery/resource acceptance is recorded separately below.

## Exact locations and source

Private root: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220

Research worktree: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/worktree

Source namespace: research/bayesian_population/stage_b3_target_oriented_evaluation

Compact evidence: research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2

Research branch: research/mti-stage-b3-target-oriented-evaluation

Remote: https://github.com/AntonioAPDL/MTI---Loss.git

Actual immutable sampling commit:
6312f0c5ac9e8a6131242229a58af3777cbc603d.
The final release-test commit and Python digest map are in FINAL_RELEASE_TESTS.json.
The final research/main commit IDs, ancestry and remote readback are in
/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/FINAL_REMOTE_READBACK.json. This later receipt cannot be embedded
self-referentially in the commit it verifies.

The separate committed delivery-closeout.json attests the verified payload
commit; its carrier adds only that file. The final carrier bundle/restore
checks that ancestry and all unchanged source/artifact hashes.

## Read-only status and verification

    cd /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/worktree
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.health
    /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.delivery_b3 verify --root .
    git status --short
    git log -1 --format=fuller

Health separates the 102 core IDs from the nine continuations. Its fit-level
sampling screens are not final estimator-specific qualifications. Consult
VALIDATED_TARGET_LEDGER.jsonl.gz, PRIMARY_ENDPOINTS.csv, FIXED_ACTIONS.csv and
SBC_PER_ID_RANKS.csv in evidence. Primary figures/results are never replaced
by selected longer banks.

## Recovery evidence and dependencies

New private incremental archive: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/B3-private-payload.tar.gz

Archive manifest: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/ARCHIVE_MANIFEST.json

Payload-commit full-ancestor Git bundle: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/B3-repository.bundle

The final carrier bundle is an incremental delta with the full payload bundle
as prerequisite. Restore the full bundle first, then fetch the carrier delta;
do not clone the delta alone. FINAL_GIT_RECOVERY.json records both bundle hashes
and the actual restored final HEAD.

Final closeout-carrier bundle: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/B3-final-repository.bundle

Final carrier Git restore: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/final-git-recovery

Actual extraction: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/archive-recovery

Actual offline Git clone: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/git-recovery

Offline PDF rebuild: /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/offline-pdf-rebuild/B3_ADVISOR_REPORT.pdf

Require PASS in /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/FINAL_RECOVERY.json before claiming recovery.
It checks every archived regular-file hash and filesystem mode, the actual
Git clone, committed evidence, bitwise PDF rebuild and exact representative
posterior first-output/checkpoint replay from extracted files. The archive
includes only new B.3 payload, source/evidence and failed new-stage attempts;
historical archives are referenced rather than duplicated.

The full combined T-bank reanalysis additionally requires
/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2r_precision_tail_diagnosis_v1_20261220
and its verified archive/bundle from B2R_READBACK.json. T first-new-output
recovery uses the extracted new checkpoint alone; it does not imply that
the old prefix was archived again. Recovery is deliberately non-destructive.
Exact recovery steps are recover_b3.py; do not rerun it over existing recovery
directories or overwrite old research. Use a new isolated root for another restore.

The private numerical verification commands executed were validate_analysis_v3.py,
verify_recorded_runs.py, independent_summary_checks.py, analyze_sensitivity.py,
target_ledger.py, export_endpoint_tables.py and summarize_science.py under the
private root, with all four numerical thread variables set to 1. The completed
mechanism/observed-threshold analysis was computed progressively in the free
eighth slot and hash-checked against the final inputs. Immutable receipts make
these commands one-shot writers; inspect receipts rather than blindly rerun.

Deterministic advisor compilation uses build_advisor.py, SOURCE_DATE_EPOCH
1797830107, FORCE_SOURCE_DATE=1, an empty PDF trailer ID and three pdflatex
passes. The build receipt and actual all-page visual review identify its source
and PDF hashes. Rebuild into a fresh output directory.

## Resources and closed scope

Fresh allowance: 64 planned / 80 hard CPU-hours, initial T/setup cap 4 hours,
initial delivery reserve 7 hours, at most eight one-thread workers, private
output ceiling 12 GiB. Final actual/conservative charges, delivery use, disk,
memory evidence, contingency and zero-job reconciliation are in
/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b3_target_oriented_evaluation_v2_20261220/FINAL_RESOURCES.json. Do not equate CPU and wall time or infer an
aggregate peak from a sampled RSS snapshot.

All old results stay closed. No new prior search, repeated extension until pass,
automatic B.4 or manuscript integration. Read DECISION.md before proposing any
new application-elicited study; new stochastic work needs a new specific plan
and authorization.
