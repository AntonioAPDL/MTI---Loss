# Bayesian population models for MTI functionals

Latest bounded stage: [POPULATION_V2_DECISION.md](POPULATION_V2_DECISION.md)
(short findings), [POPULATION_V2_REPORT.md](POPULATION_V2_REPORT.md),
[POPULATION_V2_THEORY.md](POPULATION_V2_THEORY.md),
[POPULATION_V2_API.md](POPULATION_V2_API.md) and
[evidence/population_validation_v2](evidence/population_validation_v2/).
Direct-DP closed-action validation and the independent24-dataset pilot are
complete. Full functional precision remains unresolved; the one new DPM
candidate fails qualification. No scientific default or original study opens.
The historical sections and artifacts below remain preserved.


Previous bounded follow-up: [VALIDATION_DECISION.md](VALIDATION_DECISION.md),
[VALIDATION_REPORT.md](VALIDATION_REPORT.md), [THEORY.md](THEORY.md) and
[VALIDATION_API.md](VALIDATION_API.md). Numerical backends are experimental;
DPM scientific eligibility remains unresolved, development/confirmation R=0.
The historical delivery below is preserved. The new exact-support audit narrows
its DP failure to endpoint tie selection on the archived fixture; it does not
certify general endpoint identification. Engineering publication on main is
separate from scientific adoption.

This opt-in research extension compares BB, a proper weak direct DP and a
truncated Gaussian/lognormal DPM on the same retained-mean interval target.
It does not replace the manuscript's procedure, supply a new tolerance theorem,
or amend the frozen study. PROTOCOL.md and config.json define the design;
AUDIT.md gives conditional derivations and legacy limitations. See DECISION.md
for the actual completion gate, rather than assuming all proposed phases ran.

Use the existing pinned Python environment with NumPy/SciPy/pandas/matplotlib
and installed R posterior 1.7.0 for diagnostics. No new R package, global
installation or network access is required. Run from the repository root.
Set MTI_BP_WORK to your authorized personal scratch directory; otherwise the
ignored repository scratch/bayesian_population directory is used.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.bayesian_population.cli preflight
python -m research.bayesian_population.cli build
python -m research.bayesian_population.cli test
python -m research.bayesian_population.cli prior
python -m research.bayesian_population.cli benchmark --execute
python -m research.bayesian_population.cli pilot
```

The last command lists the complete schedule without generating observations.
Engineering fixtures and timing subsets are not the prescribed 512+192
development datasets. The default test command uses only engineering streams,
independent quadrature/LP references and disposable frozen source exports.
Posterior draws, chains and numerical risk are recorded separately from fixed-law
sampling uncertainty. A short chain or a successful fit is not a convergence pass.

The following commands are guarded and must not be interpreted as evidence
they have run. Missing/incomplete gates raise errors, never silently downgrade
MCMC accuracy, generate missing shards or switch models:

```bash
python -m research.bayesian_population.cli pilot --execute --limit 1
python -m research.bayesian_population.cli aggregate
python -m research.bayesian_population.cli lock
python -m research.bayesian_population.cli fit-only --phase confirmation
python -m research.bayesian_population.cli score-only --directory PATH_TO_SEALED_SHARD
python -m research.bayesian_population.cli replay --directory PATH_TO_SEALED_SHARD
python -m research.bayesian_population.cli report
```

`--limit` is a resumable job batch limit, not a reduction of the registered R.
Confirmatory generation needs a completed engineering gate, complete development,
selected resource tier, authorized resources, and a committed exact code/config
lock. Operational production is also behind the unresolved engineering and
independent target-chain gates; its orchestration has not been validated by a
full development panel. The common-decision API below is available for
engineering checks. No unrun operational or confirmatory performance is implied
by a runnable dry schedule.

Minimal APIs in caller measurement units:

```python
from research.bayesian_population import bb, direct_dp, dpm, optimum, path
from research.bayesian_population.engines import Prior
positive = [.3, .5, .8, 1.1, 1.8, 3.]
signed = [-2., -.8, -.1, .4, 1.2, 2.]
b = bb(positive, draws=1000, seed=410)
dp = direct_dp(positive, draws=1000, seed=411, domain="positive")
# A real model is used because support is declared, regardless of sample signs.
fit = dpm(signed, draws=1000, warmup=1000, chains=4, K=20,
          domain="real", prior=Prior(), seed=412)
absolute = optimum(b[0], eta=None, epsilon=.1)
standardized = optimum(b[0], eta=.1)
unconstrained = optimum(b[0], eta=float("inf"))
# path shares the same F draw across allowances and pairs each width price.
paths = path(b[:2], etas=(0,.1,1))
```

Mixture fits in examples are not automatically validated. `fit` stores actual
mixture parameters/draws, chain/draw identifiers, seed, prior and last-stick
approximation metadata. `diagnostics.assess` must examine the target's
permutation-invariant quantities; state-only diagnostics do not pass W/price/q.
For diagnostics with constant sampled prices, unestimable ESS/Rhat is explicitly
unresolved, not a silent pass. `inference.functional_prediction` makes this gate
and returns numeric and posterior diagnostic statuses.

Each population draw supports cdf, quantile, partial_moment(order 0/1/2), mu,
sigma and closed_interval_stats. Weighted support collapses exact ties, including
fractional boundary allocation; an action includes all boundary mass. Numerical
solver status/gap, L/U/start, mass, mean, signed displacement, width, tilt range,
active flag and actual closed stats remain explicit. Scalar median width is
separate from width of coordinate-median endpoints. Tiny negative raw prices
are retained and only rounded to zero within an explicitly recorded gap bound.
No unique optimizer or precise endpoint inference is asserted for near ties.

`fixed_shift(draw, delta)` uses a signed absolute displacement and rejects an
unattainable shift. BB predictive fixed-shift risk is evaluated against the
empirical law; a posterior mean of optimized endpoints is not that Bayes action.
No extra MTI pseudo-likelihood is applied to an F-model likelihood.

`joint_probability(draws, [[L,U],...])` uses both constraints on each SAME F,
returns joint lower/upper (for DP truncation), marginals, MCSE and risk budget.
`common_decision(data, independent_search_draws, independent_check_draws)` uses
the full observed count menu, .99/.997 search ladder and Range backup. The
default count 467 is specific to n=500; small examples must specify a valid
count and cannot inherit that content guarantee. Autocorrelated MCMC banks
need explicit chains and a passing functional diagnostic record. Their recheck
is approximate and never binomial exact. Rejected, unresolved, backup and
posterior-only abstention are distinct. Range q need not be one for DP/DPM.

Prior transforms are explicit: `Prior.transformed(shift,scale)` accompanies
X'=shift+scale*X. For lognormal kernels the anchor and offset transform, leaving
log-coordinate prior unchanged. For signed measurements the same positive-affine
map transforms the real kernel. A hidden unit multiplier does not transform the
fitter's fixed prior; that is a separate sensitivity question. EB variants and
learned bases are not silently substituted. Missing/nonfinite, constant,
domain-invalid and zero-variance standardized inputs fail explicitly.

Large artifacts stay outside Git. `draws.npz` plus seeds/controls retain mixture
or weighted distributions, `path.npz` the draw-wise targets, prediction.json
summaries/diagnostics, and manifest.json exact hashes, data lineage and status.
Truth is separately serialized; only score-only imports the population oracle.
Storage refuses changed immutable records, corrupt shards, partial writes and
stale source/config caches. Aggregation never fits or repairs missing data.

Historical first-delivery status (before computational validation v1): the 21-test engineering suite passes. The
study-grade gate is UNRESOLVED. Two n=100 DPM fixtures fail state convergence
after 8,000 retained draws per chain; K40 target stability is not established.
Both recorded DP path rehearsals fail tighter-truncation stability (maximum
scaled change .4962 in the first and .3769 in the sealed release fixture).
This invalidates a study-ready DP-functional claim even though its fixed-band
Beta and posterior-moment checks pass. Prior fourth moments remain large.
Development and confirmation have R=0; no confirmation lock exists. The author
selected bounded engineering and documentation, without a study allocation.
Read REPORT.md, DECISION.md and evidence/test_matrix.csv before scientific use.

A complete, seeded BB/DP path engineering rehearsal (1,000 draws per engine,
12 allowances, plus tighter DP draws) is separately opt-in. It does not call the
study generator. Its failed DP gate is evidence, not a passing study result:

```bash
python -m research.bayesian_population.cli rehearsal            # dry run
python -m research.bayesian_population.cli rehearsal --execute  # bounded fixture
python -m research.bayesian_population.cli replay --directory "$MTI_BP_WORK/engineering-rehearsal-release"
python -m research.bayesian_population.export_evidence "$MTI_BP_WORK/compact-export"
python -m research.bayesian_population.cli report
```

The exporter requires the archived evidence names and a passing release test
log. Its output is a derived record of the checkout used to export it; the
committed evidence pins the actual engine commit. The report command consumes
reviewed committed CSVs and builds outside Git. Neither command starts fits.
For another computer, unpack the checksummed engineering archive under
MTI_BP_WORK, recreate the pinned environment, and build the native library.
A pre-existing rehearsal directory is checksum-verified and returned, never
overwritten; use a fresh work root for a new run. Preserved mixture arrays can
be loaded with numpy.load and passed row by row to MixtureDraw; ragged weighted
arrays use support/weights/offsets and retain residual-moment metadata.
