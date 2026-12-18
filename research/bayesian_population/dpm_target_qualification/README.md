# Target-aware MTI theory and engineering

Start with [EXECUTIVE.md](EXECUTIVE.md), [THEORY.pdf](THEORY.pdf),
[THEOREM_TABLE.md](THEOREM_TABLE.md), [DECISION.md](DECISION.md) and
[HANDOFF.md](HANDOFF.md). The frozen article and validation are unchanged.

The author explicitly chose theory/engineering only. No new stochastic
qualification, prior populations, SBC, mechanism fits, pilot or confirmation
were run. The opt-in model is an analytical definition and kernel toolkit,
not a production sampler or qualified inference method.

Other deliverables: immutable PROTOCOL.md and additive SCOPE_AMENDMENT_01/02.md;
MODEL_CARD.md, PRIOR_REPORT.md, LITERATURE.md, COMPUTATIONAL_REPORT.md and
SCIENTIFIC_REPORT.md. Compact machine-readable evidence lives in
`../evidence/dpm_target_qualification_v1`; large evidence/archives stay on /data.
The deterministic figure explicitly distinguishes width/price continuity from
argmin/contact discontinuity. Editable proof source is THEORY.tex.

From repository root, using the existing project venv and no installation:

```bash
export MTI_BP_WORK=/data/muscat_data/jaguir26/mti_bayesian_population_runs
export MTI_TARGET_WORK="$MTI_BP_WORK/dpm_target_qualification_v1"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
"$PY" -m research.bayesian_population.dpm_target_qualification.cli status
```

To reproduce engineering, choose a **fresh** MTI_TARGET_WORK, copy the supplied
baseline/author-scope records from the evidence directory into it, initialize
the new engineering ledger with a declared administrative allowance and budget,
then run `engineering`, `validate`, `build`, `sanitizer`, `preservation` as
modules in that namespace. These commands preserve immutable attempts and fail
on incompatible output reuse. The historical regression checks require the
original /data inputs, recovered from the referenced archives if necessary;
do not fit missing banks automatically. `validate` supplies fresh destinations
and builds the frozen weighted kernel as an explicit prerequisite.

`cli qualification` (and other scientific subcommands) deliberately exits 2.
It cannot be used to bypass the author restriction. A future research project
requires a new protocol/scope, an independently justified prior domain and
explicit resources; this stage contains no automatic resumption of science.
