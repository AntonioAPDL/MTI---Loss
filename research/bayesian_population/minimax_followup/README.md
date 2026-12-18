# Sharp minimax and DPM follow-up: opt-in research extension

Start with [EXECUTIVE.md](EXECUTIVE.md), [DECISION.md](DECISION.md), [the theory PDF](doc/sharp-reliability.pdf), [novelty audit](NOVELTY.md), [saved-bank investigation](SAVED_BANK_REVIEW.md), [prior/functional decision](PRIOR_AND_FUNCTIONAL.md) and [numerical report](NUMERICS.md). The [candidate insert](doc/candidate-insert.tex) is separate from the protected paper. Nothing here is imported by a production fitting/default policy module.

Starting main:8888848994198eb6fdcf906d1f4c2626dcf776bd. Initial prospective protocol commit:f67d910947f0f6221245174c90d15da19dc09841. Dedicated branch:`research/mti-sharp-minimax`. The stage uses less than its32 aggregate CPU-hour ceiling; see the final resource receipt. No changed prior passed the gate, so no new qualification/scientific fit is pending.

## Paths and evidence

- Checkout:`/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-STAGE16`.
- Historical raw study:`/data/muscat_data/jaguir26/mti_bayesian_population_runs/edpm1`.
- New work/evidence:`/data/muscat_data/jaguir26/mti_bayesian_population_runs/minimax_followup_v1`.
- Python:`/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python`.
- Public compact evidence:`research/bayesian_population/evidence/minimax_followup_v1`.
- Incremental portable archive and receipt:stage work root, named in `delivery-receipt.json`.
- Historical16.23GiB archive remains referenced, not copied. SHA256:`6bc3c858dfa8fd2aa0cb0d4adfa589a098a9c7310872af38f2cfbb5da529439f`.

The incremental artifact contains compact stage evidence and Git history. Original populations/observations remain in the old archive; the1.4GiB derived per-draw arrays remain on the server and can be deterministically regenerated, so neither is duplicated in the incremental package. Source-specific per-case input manifests and summary receipts link them. Literature PDFs are private and excluded from redistribution.

## Reproduce without fitting

From the checkout, use the existing virtual environment and fixed single-thread settings:

```bash
export MTI_BP_WORK=/data/muscat_data/jaguir26/mti_bayesian_population_runs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
```

For a fresh independent output location, set `MTI_MINIMAX_WORK` before importing the extension. The raw historical root stays unchanged. Reproduction is additional work charged to its own explicitly authorized budget, not a reason to spend the completed stage's remaining allocation automatically.

```bash
# Self-contained theory and high-precision Gamma cases:
"$PY" -m unittest -v research.bayesian_population.minimax_followup.tests.Theory \
  research.bayesian_population.minimax_followup.tests.Gamma.test_registered_mass_ratio_quantiles \
  research.bayesian_population.minimax_followup.tests.Gamma.test_independent_density_quadrature
# Full engineering checks also require the original archived observations/banks:
"$PY" -m research.bayesian_population.minimax_followup.tests
# All saved banks; uses/validates existing completed derived outputs on resume:
"$PY" -m research.bayesian_population.minimax_followup.run_retrospective
"$PY" -m research.bayesian_population.minimax_followup.analyze
"$PY" -m research.bayesian_population.minimax_followup.calculations
"$PY" -m research.bayesian_population.minimax_followup.figures
```

Some immutable calculation/summary records intentionally refuse a differing rerun: use a fresh stage output root. Complete readers validate manifests and skip existing derived banks; interrupted directories are quarantined, logs are versioned and unrecorded killed workers are conservatively charged their CPU cap. The coordinator reserves8 single-thread workers,600CPU seconds per case plus reserve. It does not fit or regenerate posterior draws.

`validate_legacy.py` runs five unchanged suites using fresh output directories and explicitly builds the frozen weighted kernel into scratch. `build.py` copies the protected paper to scratch before compilation, then builds the separate theory. The initial completed scratch copy can be reused with `--theory-only`; protected source/PDF bytes and modes stay untouched. `preservation.py` rechecks483 protected tracked files and Stage16, companions, and all62,920 old completed manifests with deduplicated payload hashing.

## Interpretation and continuation

The104 distinct top-level tests comprise91 unchanged tests (89 initial passes,2 prerequisite errors subsequently passing) and13 extension tests. Six independent existing oracle routines are additionally exercised against v2 inside one extension test. Resolution-limited quantiles are explicit expected classifications, not evidence that their unattainable scalar tolerance passed. Complete attempt logs are retained, including failed reference/setup attempts.

No continuation of simulations is needed. The next useful action is coauthor review of the separate theorem/insert and external-priority audit. The precise scientific stopping decision is in `DECISION.md`; do not infer DPM superiority, restore unqualified functional claims or reopen Stage16.
