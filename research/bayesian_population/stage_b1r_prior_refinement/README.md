# Stage B.1R — analytical prior and numerical refinement

Read PRIOR_REFINEMENT_REPORT.md and artifacts/PRIOR_REFINEMENT_REPORT.pdf.
THEORY.tex and artifacts/THEORY.pdf state the assumptions, exact identities
and numerical limits. DECISION.md gives the restricted generic B.2 proposal;
ELICITATION_ADDENDUM.md lists missing practical information. No next-stage
job is launched.

All 6,144 old bank populations are reused. New independent populations,
posterior fits, MCMC, SBC and B.2/B.3 counts are zero. Primary numerical replay
is 321 cases (256 A, 32 original, 33 fixed), all conditional L1 width/price
passes. There are no L2 certificates. The near-tie stress and optimizer/contact
targets remain unresolved. Historical B.1 gates and the main article remain
unchanged.

## Exact roots and versions

- Fetched base: 3a6d134fd688c8f267a55d59d728f08083824731.
- Registration: d96ecb1a78956c3f789675a4f48a2f793badd8ad.
- Primary cheap/profile/solver worker source:
  16b7237290eef4c46ce9e216d11ac016da02bdf6.
- Summary source: c7366c2eabf868303f38addb6ce3b875e5845bb0.
- Additional independent audits: 1b98571 (full commit recorded in receipts).
- Frozen original bank generator: df7935d064989ebace773d190043f0f756a9f358.
- New branch: research/mti-stage-b1r-prior-refinement.
- Private root:
  /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1r_prior_refinement_v1_20261220.
- Original inputs remain read-only under:
  /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1_prior_qualification_v1_20261218.
- Source namespace: research/bayesian_population/stage_b1r_prior_refinement.
- Compact evidence: research/bayesian_population/evidence/stage_b1r_prior_refinement_v1.

config.json is the authoritative committed registration. Run locks and receipts
give exact SHA256 values. Early private bootstrap drafts are not the locked
protocol. The new allocation is explicit, serial foreground, one numerical
thread, four charged CPU-hours, 2 GiB RAM and 1 GiB new private output.
The old B.1 allocation is not reused.

## Safe commands in the existing completed root

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MTI_B1R_WORK=/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1r_prior_refinement_v1_20261220
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
cd "$MTI_B1R_WORK/worktree"
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli status
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli audit
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli test
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli cheap
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli solve
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli summarize
"$PY" -m research.bayesian_population.stage_b1r_prior_refinement.cli build
```

Completed phases read back their receipts instead of generating another run.
Tests and builds append timestamped attempts and resource charges. Fresh
execution order was audit → test → oracles → profile → cheap → solve →
independent audits → test → summarize → report preparation → build/review →
delivery. Additional theory/tests/report commits preserve code provenance.
Do not invoke report_builder.prepare() again in an existing docs/ tree: its
exclusive constructor prevents overwriting a report source attempt.

No posterior command exists. Extensions only accept registered old IDs and
K64/K128, replay the entire original prefix/RNG state, and write B.1R paths.
They are not new independent populations. CLI phase readback does not initiate
extensions. All failures, limits, untouched historical tests and numerical
scope are documented in TEST_REPORT.md and versioned receipts.

HANDOFF.md gives archived-output/Git recovery, exact private files and final
publication readback. A new resource allocation is required for future work;
copying an old allocation file is not permission.
