# Bounded validation API and replay

Run from the repository root in the pinned environment (`requirements.lock`).
All new backends are opt-in research code. Existing package defaults and the
original scientific gates are unchanged. Never interpret a numerical return
as a posterior convergence pass. Read VALIDATION_DECISION.md first.

Use separate input and output roots to replay preserved arrays without
replacing earlier evidence. The input archive is listed in ARTIFACTS.md.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MTI_BP_INPUTS=/path/to/unpacked/original-engineering-archive
export MTI_BP_WORK=/path/to/new/authorized/scratch
python -m research.bayesian_population.comp_validation.cli build
python -m research.bayesian_population.comp_validation.cli build --execute
python -m research.bayesian_population.comp_validation.cli tests-final --execute
python -m research.bayesian_population.comp_validation.cli regression --execute
python -m research.bayesian_population.comp_validation.cli theory
```

The first build is a dry run; execution is explicit. The governor refuses an
existing stage log: use a fresh scratch root for a full replay. Each invocation
has a CPU/wall/RSS limit and an aggregate ledger. The prospective config limits
execution to one process/thread, 16 CPU hours total, a written decision by two
CPU hours and 8 GiB scratch. A repeat is a new run, never an overwrite.

The following ordered commands are bounded engineering diagnostics, not a
scientific study. Fits use independent engineering coordinates, not development
or confirmation streams. Do not execute all stages without reviewing resource
usage and the registered protocol. Original archives are mandatory inputs.

```bash
python -m research.bayesian_population.comp_validation.cli baseline --execute
python -m research.bayesian_population.comp_validation.cli compare --execute
# Write a measured GO_NO_GO.json before expansion when required by the governor.
python -m research.bayesian_population.comp_validation.cli parity --execute
python -m research.bayesian_population.comp_validation.cli dp --execute
python -m research.bayesian_population.comp_validation.cli ties --execute
python -m research.bayesian_population.comp_validation.cli coupling --execute
python -m research.bayesian_population.comp_validation.cli positive-dp --execute
python -m research.bayesian_population.comp_validation.cli posterior --execute
python -m research.bayesian_population.comp_validation.cli prior --execute
python -m research.bayesian_population.comp_validation.cli sensitivity --execute
python -m research.bayesian_population.comp_validation.cli collapsed --execute
python -m research.bayesian_population.comp_validation.cli fullpaths --execute
python -m research.bayesian_population.comp_validation.cli operational --execute
```

`fullpaths` requires common-bank and final-backend parity. It benchmarks saved
populations, marks all results numerical-only, preserves chain IDs and refuses
over-budget expansion. `collapsed` is the single predeclared invariant alternative
in COLLAPSED_BLOCK_V1.md; it does not select or promote a sampler. Full targets
for an alternative cohort are refused unless its state/terminal gate passes.
No current alternative cohort passes that gate.

```python
from research.bayesian_population.distributions import MixtureDraw, WeightedDraw
from research.bayesian_population.comp_validation.native import build
from research.bayesian_population.comp_validation.api import path, solve, fixed_shift
build()                         # explicit compilation, outside Git
real = MixtureDraw([1.], [0.], [1.], 'real')
positive = MixtureDraw([1.], [0.], [.2], 'positive')
signed_atoms = WeightedDraw([-2., -.5, 1., 3.], [.1, .2, .4, .3])
r = path(real, [0., .1, 1., float('inf')], backend='native')
s = solve(positive, eta=None, epsilon=.1, backend='native')
a = path(signed_atoms, [0., .1, 1.], backend='rational')
f = fixed_shift(real, 0.)
```

Check each row's status, raw price and numerical gap, content and displacement,
closed metrics and ties. `rational` computes the fractional target for finite
floating inputs using exact rational arithmetic; its hull is a separate closed
action. `cached_python` is a readable mixture reference; `legacy_reference`
retains the earlier solver explicitly. Shape shortcuts require structural
proof; unknown mixtures always take the general branch-and-bound fallback.
Floating brackets are numerical guards, not formal interval certificates.

Fixed-action evaluation does not require solving every population optimum:

```python
from research.bayesian_population.comp_validation.closed import evaluate, probability
closed = evaluate(signed_atoms, [[-2., 3.], [-.5, 3.]])
q = probability([real, real], [[-3., 3.]], chains=1)
```

`probability` reports conservative boundary ambiguity and DP residual bounds;
MCMC banks require chain IDs, balanced chain ordering and MCSE. This lower-level
numerical API is not an approved decision or scientific convergence bypass.
Keep the original `decisions.common_decision` quality contract and independent
search/recheck banks. Constant empirical indicators remain unresolved.

Deterministic jobs are scheduled before extraction. Resume verifies source,
configuration, binary and fit hashes; aggregation cannot fit missing populations.

```bash
python -m research.bayesian_population.comp_validation.cli parallel-plan \
  --fit /path/to/parameters.npz --domain real --fixture normal500 \
  --draws 4000 --chunk 64 --workers 1 --execute
python -m research.bayesian_population.comp_validation.cli blocks --execute
python -m research.bayesian_population.comp_validation.cli verify --directory /path/to/sealed/block
```

Calling blocks again resumes complete verified blocks and quarantines partial
ones. A corrupt, stale or missing block is an error. Changing chunk/order is
covered by serial scheduling tests; actual multi-process execution needs an
explicit facility allocation record (`parallel_authorization.json`) with cores
and memory. No such allocation or actual parallel performance is claimed here.
`chains.fit_chains` uses deterministic chain-coordinate seeds; separate serial
chain jobs match the original four-chain call bitwise. Do not conflate this
emulation with testing an actual allocated multi-process run.

The report exporter never repairs missing runs:

```python
from research.bayesian_population.comp_validation.report import collect
collect('research/bayesian_population/evidence/comp_validation_v1')
```

```bash
python -m research.bayesian_population.comp_validation.cli report --execute
```

The report command consumes reviewed evidence and sources, creates its PDF in
scratch and starts no stochastic fits. The original CLI's `pilot`, `lock` and
confirmation execution remain blocked. Default CLI import never runs a study.
