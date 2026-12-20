# Reproducibility and next-session handoff

Start with PRIOR_REFINEMENT_REPORT.md, DECISION.md and GATES.json/CSV.
The machine matrix is per-domain/prior/target, including attempted/qualified/
unresolved counts, criteria, uncertainty, evidence hashes and CPU where
applicable. Its initial R5 row points to the final delivery/readback receipt;
the private FINAL_GATES.json includes actual final publication acceptance.

## Inputs and outputs

The root is
/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1r_prior_refinement_v1_20261220.
Its worktree/ is the isolated source checkout. Original bank objects are
read-only at the previous stage_b1_prior_qualification_v1_20261218 root.
INPUT_AUDIT.json verifies all 6,144 records, checkpoint JSON and actual NPZ
objects. baseline.json records all 787 protected byte/filesystem/Git modes.
Old 696-file/archive/raw/member checks remain historical, with inherited
provenance explicitly distinguished from the fresh B.1R checks.

Useful receipt pointers:

- ORACLES.json: analytical means/covariances and independent 70-digit checks.
- CHEAP_COMPLETE.json: all 6,144 common-K32 paired records and run source lock.
- PROFILE.json: four balanced engineering IDs and resource projections.
- SOLVE_COMPLETE.json: all 321 cases, 265 actual same-stream continuations,
  54 longer stored-prefix uses, independent comparisons and holdout limits.
- CENTERING_AUDIT.json and FIXED_ACTION_AUDIT.json: independent replay/action
  verification. Their exact source commits are recorded.
- SUMMARY.json: separate-bank and justified pooled uncertainty tables/CSV.
- tests/, builds/, visual/: every attempt, failure, PDF and page inspection.
- FINAL_REMOTE_READBACK.json, FINAL_GATES.json, FINAL_RESOURCE.json:
  actual final source/integration/remote refs, preservation and resource usage.

README.md contains exact venv/environment/CLI commands. The phase sources and
hashes in receipts reconstruct the actual numerical run, even though later
commits add reporting/readback wrappers. Normalized values are conditional L1,
never L2. No old gate is renamed or overwritten.

## Portable recovery

Delivery creates B1R_INCREMENTAL.tar.gz and B1R_GIT_RECOVERY.bundle privately
under this root. SHA256 values, source commit and actual restore checks are
recorded in FINAL_RECOVERY.json and the final readback receipt. The incremental
archive includes this stage's sources, compact/derived results, continuation
arrays, logs and build evidence; it does not duplicate massive historical
archives or redistribute primary literature PDFs.

The Git bundle contains recoverable source/history. Verify it with
git bundle verify, clone into a fresh directory, and compare the restored
source/evidence/PDF hashes using the supplied manifest. The implementation
performs this restore rather than merely documenting it.

Report/proof builds can be reproduced from the delivered TeX/figure sources
without original raw banks. Full reanalysis additionally requires the sealed
original B.1 bank root and every recorded input hash. If it is unavailable,
stop the affected reanalysis, recover that exact root from the user's private
backup, and verify against the old record/checkpoint/array manifest. Do not
substitute a new bank or silently regenerate unverified data. The archived
B.1R derived outputs remain readable independently.

Final publication metadata is external to the commit it identifies to avoid
self-referential hashes. The final branch is independently pushed; normal main
integration preserves authorized concurrent changes. The original local main
checkout may remain older deliberately; do not reset or clean other worktrees.

## Next session

No B.1R job needs monitoring. Review the precise scope before choosing a next
stage. A generic fixed-action/first-second-moment inference diagnosis may be
worth separately proposing, with actual posterior transition and precision
checks first. Practical A requires independent elicitation. Do not broaden
to high-order moments, unresolved component-mass corners or optimizer UQ on
the basis of stable primary widths. The main MTI paper proceeds independently.
