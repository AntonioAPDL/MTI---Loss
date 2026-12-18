# Population validation v2 API

All v2 methods are opt-in. Read POPULATION_V2_PROTOCOL.md and the final report
before inference. Imports and dry runs never launch a pilot or original study.
Historical config/defaults and comp_validation_v1 are preserved.

From the repository root in requirements.lock's existing environment:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MTI_BP_INPUTS=/path/to/original-and-cv1-inputs
export MTI_BP_WORK=/path/to/fresh/authorized/output
python -m research.bayesian_population.population_validation_v2.runner checkpoint
python -m research.bayesian_population.population_validation_v2.runner checkpoint --execute
python -m research.bayesian_population.population_validation_v2.runner tests --execute
python -m research.bayesian_population.population_validation_v2.runner exact --execute
python -m research.bayesian_population.population_validation_v2.runner identities --execute
python -m research.bayesian_population.population_validation_v2.runner refinement --execute
python -m research.bayesian_population.population_validation_v2.runner priors --execute
python -m research.bayesian_population.population_validation_v2.runner q --execute
python -m research.bayesian_population.population_validation_v2.runner dpm-prior --execute
python -m research.bayesian_population.population_validation_v2.runner dpm-normal100 --execute
python -m research.bayesian_population.population_validation_v2.runner dpm-normal500 --execute
python -m research.bayesian_population.population_validation_v2.runner dpm-heavy100 --execute
python -m research.bayesian_population.population_validation_v2.runner dpm-heavy500 --execute
python -m research.bayesian_population.population_validation_v2.runner examples --execute
python -m research.bayesian_population.population_validation_v2.runner regression --execute
```

The checkpoint expects both preserved archives and cv1/initial.json in the input
root; see the handoff for portable archive layout. All execution uses the serial
process-tree governor. Each stage log is immutable; a complete replay needs a
fresh output root. Source/config/HEAD hashes and dependency version are recorded.
The written measured GO_NO_GO.json is required before crossing7200 CPU seconds;
it does not authorize pilot generation. Aggregate cap57600 CPU seconds,1800 CPU/
wall per invocation,2GiB,8GiB scratch, no actual multi-process allocation.

The following exact examples are executed by the `examples` stage, not invented
interfaces:

```python
import numpy as np
from research.bayesian_population.population_validation_v2.dp import sample, Base, content
from research.bayesian_population.population_validation_v2.weighted import IntegerSweep
real = sample(np.linspace(-2,2,20), draws=4, seed=202612170311, domain='real')
positive = sample(np.exp(np.linspace(-1,1,20)), draws=4, seed=202612170311, domain='positive')
path = IntegerSweep(real[0], c=.9).path([0,.1,float('inf')])
absolute = IntegerSweep(positive[0], c=.9).path([0,.1,float('inf')], absolute=True)
shift = IntegerSweep(real[0], c=.9).fixed_shift(0.)
beta_content = content(np.linspace(-2,2,20), -2,2, base=Base('real',2))
```

IntegerSweep interprets stored binary64 masses exactly normalized as rationals;
it returns support IDs, full tied-support set, rational representative start,
optimal-cell start/displacement constraints with open-boundary flags and squared
allowance intersection, fractional and closed metrics, exact finite-law status
and integer bitlength. Price requires the free solve in the same path. This is
not exact infinite-DP inference. Original ExactSweep stays an independent oracle.
No new native build is needed: Python arbitrary integers avoid overflow and the
measured improvement does not justify another compiled backend. The continuous
mixture native build and its old sanitizer limits are unchanged.

`sample(..., variant='alpha_low'|'primary'|'alpha_high'|'scale_low'|'scale_high',
fine=True)` uses predata priors in the v2 config and100x tighter absolute moment
bound. Same seed/draw index preserves observed weights, top mass and prior atom/
stick prefixes. `model='BB'` couples observed weights with DP; independent banks
need independent seeds. Primary real Normal(0,2), positive Lognormal(0,1), alpha1,
anchor1,offset0. Known units can transform Base explicitly; positive nonzero
offset is rejected rather than silently recentered from data. No oracle or hidden
scale enters the API. v2 streams differ from historical direct_dp by design.

Closed-action posterior calculation uses `decisions.joint_probability` on the
population bank and `decisions.common_decision` with independent search/check
banks; finite fractional optimum is not needed. `partition.rb` is an independent
conditional-DP diagnostic and explicitly returns `qualified_for_approval=False`.
Its root/Beta/moment calculations are numerically tested, not an outward-rounded
interval certificate. `precision.adaptive_check` accepts only independent iid
Bernoulli lower/upper observations and allocated residual risk; RB approval is
blocked. Caller must fix candidates from search alone; seed inequality by itself
cannot prove independence. Bounded means use Hoeffding, never exact binomial.
No MCMC or empirical-zero bypass exists.

Examples, tests and reproducibility receipts are in the v2 external archive.
Raw arrays and archives are not tracked. Public compact tables refer to exact
raw record names and hashes, not private server paths. Unqualified posterior
output remains diagnostic even when finite-law solver status is exact. The
original production and confirmation CLI remain closed.
