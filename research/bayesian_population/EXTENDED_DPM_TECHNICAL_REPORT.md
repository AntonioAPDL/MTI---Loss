# Extended DPM investigation: technical evidence

Baseline: `a663b38d5f6f6b00cbcf62a1b61c95869841f1ff`. Initial registration:
`7b02289`. Corrected sampling implementation: `d39ab0e`. Diagnostic-unit
amendment: `978d3a2`, before any comparative observations. This research adds
opt-in code and evidence; it changes no manuscript, frozen result or default.

## Interpretation and models

The induced response distribution is continuous even though the DP mixing
measure is discrete. Collapsed allocation Gibbs and its split/merge extension
target the infinite-DPM partition posterior under the declared restricted NIG
base. The K20/K40 blocked references are finite last-stick-one approximations,
not interchangeable exact samplers for that posterior. Alpha is fixed at 1.
The K20 field retained in collapsed/split-merge job keys is bookkeeping only;
it does not impose a20-cluster limit on their infinite-DPM allocation target.

See [mathematical derivations](EXTENDED_DPM_THEORY.md),
[prospective protocol](EXTENDED_DPM_PROTOCOL.md),
[initial audit and incidents](EXTENDED_DPM_AUDIT.md) and
[diagnostic-unit amendment](EXTENDED_DPM_DIAGNOSTIC_UNITS.md). The restricted
variance normalizer in each cluster's integrated likelihood is essential.
Split/merge uses a simple reversible sequential proposal; it is not advertised
as the complete Jain–Neal launch-state algorithm or new MCMC theory.

The two predeclared proper priors use an external unit anchor1/offset0. Neither
uses simulated truth, observed centering, or width/coverage selection. Neither
is physically elicited. Positive-domain predictive fourth moments are
1.1836244175e17 for the original hierarchical prior and 133.6948279 for the
fixed-global candidate. Predictive second moments are202.3687932 and 1.5339436.
Properness and finite moments therefore do not establish prior suitability.
Bounds on component variance, fixed concentration and a smooth kernel remain
modeling restrictions, particularly for gaps and poorly observed remote tails.

| Prior feature | Original hierarchical | Fixed-global candidate |
|---|---|---|
| Global location g | N(0, 2²) for real responses; N(0, 1) on the positive log scale | 0 |
| Conditional component mean variance | v / 0.25 | v / 2 |
| Component variance | IG(3, 0.25), restricted to [0.0009, 4] real or [0.0009, 1] positive | IG(3, 0.25), restricted to [0.0009, 1] |
| Concentration | 1, fixed | 1, fixed |

The candidate changes several prior features together. Its better mixing cannot
be attributed solely to fixing g; no factorial causal decomposition was run.

Each scientific dataset also receives the generator's independent positive
multiplier exp(Uniform(-2, 2)). The fitter receives observations and domain only;
the multiplier and rare-component count are withheld until scoring. The external
unit prior is deliberately not centered or rescaled from either those metadata
or observed data. It is consequently not a scale-invariant procedure, and this
panel tests its transport across that registered scale range. A numerical
all-in-one initialization failure at a large scale must not be mistaken for a
proof that the posterior itself has zero probability or cannot fit the data.
Per-cell reliability therefore averages over both independent samples and the
registered random multiplier distribution. It is not an estimate conditional
on one fixed physical scale. Normalizing widths by true SD does not make the
fixed-unit prior or its decisions scale invariant. The comparison is a transport
assessment of that frozen policy, not prior-predictive calibration under data
generated from the DPM's own prior.

## What the expanded chains established

All four earlier fixed-global convergence failures and the original hierarchical
normal100 failure reproduce bitwise. The new investigation then used four
overdispersed chains for every sampler/prior/fixture combination,2000 warmup,
unthinned1000/2000/4000/8000 checkpoints, K40 blocked checks and registered
near-gate16000 extensions. All failed/incomplete attempts are retained.

Under the diagnostic-unit correction,17 of32 initial population/state cohorts
passed. Fresh independent four-chain banks confirmed15 of those17, including
agreement of target means with the initial banks under the registered MCSE
criterion. The original-prior heavy500 split/merge repeat failed global location,
occupancy and other state checks. Fixed-prior normal100 blocked K40 failed
several population quantities and occupancy. Initial success alone is insufficient.

The installed posterior 1.7.0 package calls an absolute machine-epsilon range
test for some diagnostics. A residual mass near1e-18 can be variable but falsely
classified constant. A common exact power-of-two unit change per scalar fixes
that numerical classification while preserving order and checked tail indicators;
MCSE is converted back to physical units. Raw diagnostics remain available.
For one original-prior normal100 collapsed bank, residual tail ESS changed from
undefined to20025.8; actual mixing failures remained. Truly constant traces
remain unresolved. This is not a relaxed Rhat/ESS requirement.

The accelerated allocation loop uses installed SciPy Gamma P/Q through its
checked C API. An equal-work16-job benchmark was bitwise identical at 1,4 and 16
workers. The1-worker run took169.407 seconds; exact timings and speedups are in
the scaling evidence. Jerez provided no scheduler/allocation mechanism on PATH;
the investigation used16 low-priority single-thread workers, distinct physical
CPUs, resource reservations, checkpoints, monitoring and a persistent controller.
This is shared-server throughput, not an exclusive-allocation performance claim.

The decision-eligible fixed-prior split/merge method attained median minimum
population ESS per fit CPU second 19.1730 across the four registered fixtures,
versus 8.65384 for plain collapsed Gibbs. Selection uses population information
per measured fit/reconstruction/summary cost, not interval widths or reliability.
Complete extraction, diagnostics and checking cost extra and are charged separately.

## Separate inferential gates

Six heavy-tail cohorts met the original numerical/rank functional flags: fixed-prior blocked
K20/K40 at n100, and collapsed/splitmerge at n100 and n500. Normal cohorts did
not pass the complete numerical/functional gate. Consequently no configuration
qualified for full functional inference across all four registered fixtures.
Near-zero prices also expose unresolved rare-event or numerical variation;
roundoff is not counted as substantive price uncertainty.
When a true tilt lies on the same active boundary, a stored credible interval
whose width is only root-tolerance noise may include or exclude that truth by
roundoff alone. Its raw coverage flag is retained for reproducibility but is
uninterpreted as a statistical calibration result. The same caution applies to
unqualified descriptive BB/DP optimizer UQ; none is promoted by a favorable
coverage fraction.

A later, explicitly post-gate audit identifies another limitation in all six
heavy-tail cohorts. Their primary tilt traces remain at−.1 within about 2e-13,
matching the optimizer's standardized root-residual tolerance. Rank/ESS on that
residual variation is not evidence of resolved stochastic tilt information.
Unobserved departures from the boundary remain unresolved; they are not proved
impossible by observing none. Thus none of the six receives an interpreted full
functional qualification. The original six flags and all draws remain unchanged;
the audit is a separate sidecar. Other endpoint/width/price checks retain their
individual meaning. The scientific method was already registered as decision-only
because the global functional gate failed, so this correction changes neither
selection, seeds, fitting, decisions nor comparisons. Fixed-interval feasibility
uses population CDF/moments directly and has its own stochastic indicator checks.
The tilt is not structurally constant under the model: a single-lognormal limit
with log-variance.0016 lies within the base support and has an unconstrained
interval whose standardized displacement is strictly inside eta.1. Neighborhoods
with bounded residual moments have positive prior mass and positive likelihood
for finite positive observations. Thus empirical boundary locking does not justify
the mathematical-constancy exemption used for fixed alpha or fixed g.

The normal failures have an interpretable numerical component. Replaying saved
populations gives essentially identical reconstructed means/SDs, but tightening
the optimizer's objective gap can move endpoints more than the registered1e-6
sample-SD tolerance. A separate fixed-population audit used objective tolerances
1e-6/1e-8/1e-10 without generating MCMC draws or changing gates. For original
normal100 chain0 draw0, coarse versus tight lower endpoint differs by 2.01e-4
sample SD while width differs by 6.97e-8. For fixed normal500 draw0 the analogous
differences are1.07e-4 and 2.08e-8. Objective accuracy does not certify argmin
accuracy near flat minima. There are also preserved original-normal numerical
inversion failures. These findings do not retrospectively invalidate tested
width bounds or establish that every normal endpoint is inaccurate.

Independent density quadrature also checks the six registered scoring laws at
15 fixed endpoints each, including both sides of the Below remote-tail boundary.
Population first/second moments and the stated optimal-window content and signed
displacement agree with the scoring formulas. This audit uses no observations,
fits or new stochastic experiments. It verifies scoring identities and oracle
feasibility; the global optimizer arguments are separate. The first standalone
invocation omitted MTI_BP_WORK and correctly refused an unbuilt default cache;
the failed log and conservative charge remain alongside the successful recheck.

The release gate additionally integrates the registered densities at the actual
sealed decision endpoints. It recomputes policy width, content/mean/joint success
and Bayesian signed displacement, integrating the frozen comparator's represented
randomization weights exactly. It calls neither the analytic truth functions nor
the fitting/optimization code. On the complete192-case panel, all1,120 available policy scores at1,135
represented actions agree, with maximum numerical difference7.11e-15 and no
success-flag mismatch. The release gate verifies all 1,344 score references. Its first prefix-audit invocation rejected the frozen
action format's extra metadata columns; the reader was corrected without changing
any scientific record. The failed receipt and conservative CPU charge remain.

Closed-interval decision inference is distinct. Fourteen eligible fixture/
sampler/prior cohorts passed their separate dependence-aware probability check
and approved a candidate. Both fixed-prior infinite samplers passed all four
fixtures. Search uses independent phase4 chains; checking uses phase5 chains.
Both banks must pass population/state and consistency gates. The policy uses
the predeclared observed-count guard, candidate menu and .99/.997 search ladder;
no shortest-feasible-action certificate is claimed.

Check criteria are rank Rhat<=1.01, bulk and mean-indicator ESS>=1000,
MCSE<=.005, and qhat−2.576MCSE>=.95 for approval. MCSE is the larger of R's
dependence-aware estimate and chain batch MCSE. Binary quantile-tail ESS is
reported separately; all-success constant indicators remain unresolved. Coupled
residual reconstruction, explicit retained-mass rescaling and joint content/mean
events use the same population realization. These are approximate asymptotic
MCMC limits, not IID binomial guarantees or frequentist reliability guarantees.

## Validation and audit boundaries

Independent checks cover restricted marginal likelihood quadrature, Gaussian/
variance posterior integration with random global location, exact small-partition
invariance and detailed balance, K1 conditional inference, reconstructed posterior
moments, prior moments, small-model simulation-based calibration, native/Python
equivalence, checkpoint/failure recovery, serial/parallel identity, residual bounds,
quantile repair and source/seed separation. Original research regression suites
passed without source changes. A standalone replay test initially omitted its
explicit numerical build; its failed log and successful corrected recheck remain.

UBSan could not link because the host runtime library is absent. This is
UNAVAILABLE, not PASS. The available STL assertion/debug build passed1000 native
allocation sweeps. It does not substitute for a sanitizer proof. The earlier
verification summary faithfully retains the unavailable build failure.

Every one of 325 previously tracked files retains its baseline bytes and mode.
The final release audit also links every method's score to its sealed prediction
and frozen/generic reference, verifies registered observation bytes, domain,
controls, sources and seeds, and checks the recorded BB/DP model-purpose stream
recipe and uniqueness. Every case must retain all seven method records, including
unavailable comparators and backups. These are identity and reproducibility
checks, not a proof of model adequacy or of statistical independence of RNGs.
All three historical replication archives passed compressed-member readback and
whole SHA256 verification. The two companions remain unchanged. The second
failed attempt's1024 completed chunks match same-seed replayed parameter arrays
bitwise; duplicated draws are never pooled. The first sufficient-statistic
roundoff failure and the later diagnostic-quantile failure remain in the archive.
Ledger reconciliation releases erroneous provisional reservations only; spent
CPU and failures remain charged. Actual wait4/tree CPU, conservative administrative
allowances and packaging charges are distinguished in the resource evidence.

One target-summary field originally hashed the raw diagnostic record although
the immutable job explicitly selected the corrected gate directory. The final
release audit records both hashes and verifies the actual corrected gate for
every target; it does not overwrite the original summaries.

The first scientific cell exposed a further transport limitation: four n500
normal samples stopped in the first allocation sweep. An independent110-digit
calculation on each saved all-in-one initial partition gives finite log restricted
IG masses−786.06,−1653.35,−1439.42 and−2153.52, while the float probability
evaluation is zero. These are representability failures, not zero posterior
probabilities, evidence of nonconvergence after long chains, or proof of population
model inadequacy. The registered policy retains the numerical failure and Range
backup. The implementation and observations are not changed mid-comparison.
A stable log-domain truncated-Gamma calculation is a specific future engineering
candidate; it would require independent numerical tests and renewed qualification,
not a retroactive replacement of unfavorable policy results.

Scientific policy reliability and width include every registered case and backup.
Functional error/UQ summaries report their availability denominators; they cannot
rank methods by silently selecting successful extractions. Per-model process CPU
fields omit some child-process cost and can be missing for early failures. Use
the whole-case wait4 accounting for total expense. The additional resource table
subtracts measured BB/DP process cost to give an upper bound for DPM plus shared
startup/serialization cost, explicitly including failures and R diagnostics.
These are full research-case costs, including attempted functional extraction
and its checks as well as decision fitting/checking. They are not measurements
of a minimal decision-only deployment. BB/DP and DPM also use different numbers
of posterior draws, so their whole-case cost ratio is not a controlled sampler
efficiency comparison. The qualified-fixture ESS/fit-CPU comparison above answers
the narrower sampling-efficiency question within the registered DPM menu.

Endpoint unique-value and observation-anchoring fractions describe stored-draw
geometry. Continuous kernels can remove atomic anchoring by construction, but
this is not evidence of smaller estimation error, calibrated UQ or stability
under perturbations of the observations. Availability, paired truth errors and
numerical sensitivity must be considered separately; this stage does not add a
data-perturbation refitting study.
Smooth populations also do not exclude optimizer mode switches or atoms in
functional distributions. An active tilt can equal exactly plus or minus eta,
and an inactive constraint can give an exactly zero width price. Population
continuity is therefore insufficient for ordinary continuous-functional UQ.
All three Bayesian decision policies use the same observed-data endpoint menu.
Their selected actions therefore remain observation anchored even when their
posterior population draws are continuous. Stored functional endpoint resolution
and the geometry of the final decision are distinct quantities.

## What the exploratory panel can establish

Every registered dataset remains in the decision-policy denominator, including
numerical failures and Range backups. Thus policy width and joint reliability
evaluate the deployed rule, not just successfully approved DPM intervals.
The case-table `available` field means that a decision action was returned;
it remains true for a Range backup after a failed DPM fit. Fit qualification,
posterior approval, backup status and functional availability have separate
fields. Error-inventory rows at different stages can describe the same failed
case; their counts are not counts of independent scientific replications.
Full-functional error and scalar credible-coverage summaries have a different
availability denominator. They describe available draws from an unqualified
inferential procedure; they cannot establish calibrated joint uncertainty or
rank methods after silently conditioning on successful extraction.

With 16 successes in 16 independent datasets, the two-sided exact 95% reliability
interval still has lower limit about 0.794. Equal observed successes therefore do
not establish equal reliability, noninferiority, a common 0.95 reliability floor,
or a width advantage at matched reliability. Pointwise intervals and paired
contrasts remain exploratory across the 12 law/sample-size cells. The Dense
comparator integrates its represented randomization weights and is a bounded
score; treating its fractional outcomes as independent binary successes would
be incorrect. Constant paired contrasts retain uncertainty.

The in-sample three-quantile posterior-predictive CDF discrepancy is descriptive.
It is neither a posterior-predictive adequacy test nor evidence that the prior
correctly represents unobserved remote tails. Rare-component strata are scored
only after predictions are sealed and never supplied to the fitting procedure.
Between-prior engineering comparisons and analytic predictive moments describe
prior sensitivity; the selected-prior panel is not a full factorial comparison
of statistical performance under both priors.

## Conditions for worthwhile further work

The concrete allocation failure suggests a bounded engineering task: evaluate
restricted inverse-gamma normalizers and their ratios in the log domain against
the saved high-precision failures and independent quadrature, and verify the
corresponding conditional truncated-Gamma draws in the same extreme tails.
Repairing a likelihood ratio alone does not make inverse-CDF sampling numerically
reliable when both floating-point tail probabilities underflow. A repair would
need ordinary-range parity, extreme-tail accuracy, transition checks and renewed
qualification under a new version. Replacing the current failed cases after
seeing their outcomes would invalidate this comparison.

Full-functional work needs a separate prospective definition of meaningful
precision at an active constraint. A boundary-event indicator and conditional
interior tilt summaries could distinguish real boundary mass from root residual
noise. No observed interior draws would leave the event probability unresolved;
it would not create a mathematically constant tilt. Such a design must account
for MCMC dependence and rare transitions. Width-price atoms near zero need the
same care. For flat objective minima, tighten and verify endpoint enclosures or
report a certified near-optimal endpoint set; a small width gap alone cannot
certify the optimizer's location. These are future design options, not changes
to this stage's functional or decision gates.

A larger scientific comparison is worthwhile only after numerical transport and
the required target qualification are established, a practically relevant gain
is specified, and an independent reliability/power/resource design is committed.
Do not expand because one law has attractive widths, add priors selected by
coverage, relax a nuisance diagnostic after failure, or rerun difficult datasets
until they pass. BB/direct DP remain useful simpler references; their unresolved
full-functional UQ must remain explicit too.

## Operational checkpoint recovery

After the six n=500 cells, a sampled storage scan raced an atomic checkpoint
rename in the first n=100 cell. The controller encountered a disappearing
`.working` directory and stopped its 14 active workers. This was an operational
monitor failure, not a posterior diagnostic failure. The two already completed
cases, including their original numerical model failures, were retained.

The monitor now tolerates only missing paths during a live scan; permission and
other I/O errors still propagate. Four operational regression checks pass.
The recovery plan preserves all old job/log files, incomplete directories and
3,822 completed prefix files. It resumes all 14 interrupted cases from the same
sealed states, using the original observations, seeds, scientific controls and
physical CPU affinities. The final release gate requires byte identity of those
prefixes, the six completed cells and the two completed cases and job receipts.
No interrupted attempt is counted as a new dataset or independent posterior bank.

The original interruption provisionally charged 100,800 CPU seconds of full
reservations. The retained one-core wall-time upper bound is 4,523.914762 seconds,
including a 60-second margin; only unused reservations are released through
explicit per-case negative ledger entries. Each resumed invocation has its
remaining CPU reservation reduced by that bound, preserving the original
7,200-second total case cap. Failed work remains charged. Case cost tables use
charged CPU, including these conservative interrupted-prefix bounds.

The frozen study summary's wall clock covers its continuation invocation.
`final-resource.json` separately records total elapsed time from first cell
registration to final study sealing, including the interruption and recovery.
All sampler, fitter, scorer, protocol and configuration hashes remain frozen.

## Scientific comparison and recommendation

The final comparison findings, answers to the ten scientific questions, resource
receipt and release lineage are completed alongside the sealed panel evidence.

### Answers to the registered scientific questions

1. **Can the posterior be estimated reliably?** The fixed-global infinite DPM
   passed the registered population/state and independent fixed-action checks on
   all four engineering fixtures with both collapsed Gibbs and split/merge.
   This is target-specific evidence on four archived datasets, not a theorem for
   every distribution, scale or future sample. Complete optimizer-functional
   inference remains unqualified. Numerical initialization failures in independent
   observations also limit transport beyond the fixtures.
2. **Which approach is most efficient?** Among configurations eligible on all
   four fixtures, split/merge gave median minimum population ESS/fit CPU second
   19.1730, compared with 8.65384 for plain collapsed Gibbs. This supports the
   registered selection within this menu and cost definition. It does not rank
   every possible DPM algorithm, approximate blocked target, BB or direct DP.
3. **What was resolved?** Collapsing the partition and using a fixed-global
   restricted base improved the tested population mixing; independent banks
   confirm that this is more than a favorable initial diagnostic. Exact unit
   conversion corrected a demonstrated absolute-epsilon diagnostic artifact.
   Restricted marginal normalizers, singleton SSE handling, reconstruction
   bounds and diagnostic inversion were checked independently. All original
   failures remain; none of these checks grants universal convergence.
4. **What remains difficult?** Mixture-state exploration and prior-induced tail
   behavior remain possible difficulties. There are also demonstrated failures
   at a different level: floating-point restricted-Gamma mass underflow,
   flat-objective endpoint sensitivity, active-boundary tilt traces dominated
   by solver residuals, and unresolved near-zero price precision. Passing density
   or population diagnostics does not settle these functional questions or
   establish that the model represents an unobserved remote tail.
5. **Are endpoints inferred better?** Continuous kernels alter stored endpoint
   geometry, but fewer observation-anchored posterior endpoints do not establish
   lower truth error, stable argmins or calibrated uncertainty. Functional errors
   must retain their availability denominators and unqualified status. The final
   decision still comes from the common observed-data endpoint menu, and no
   observation-perturbation stability experiment was authorized or run here.
6. **Are Bayesian decisions improved?** The engineering checks establish that
   some fixed-action probabilities can be assessed with the declared approximate
   dependence-aware precision. That permits an honest exploratory policy
   comparison; it does not itself establish a better decision. Every case,
   failed fit and Range backup must remain in that comparison.
7. **Are widths smaller at comparable reliability?** No matched-reliability
   advantage can be established from 16 observations per cell. Even 16/16 has
   a pointwise exact 95% lower limit near .794. Shorter widths with observed
   failures cannot be described as gains at a demonstrated common .95 floor.
8. **What about small samples and difficult tails?** Normal n=100 already gives
   DPM joint success 14/16, versus 16/16 for BB and direct DP. Those DPM failures
   remain despite narrower average widths. The Below n=500 short-body results
   all involve samples with at least three remote-component observations;
   they do not test complete absence of that component. The complete per-cell
   and rare-observation results below determine the scope of any tail claim.
9. **Is the added complexity justified?** This stage demonstrates a worthwhile
   research capability, not a general deployment recommendation. It requires
   explicit priors, allocation machinery, numerical reconstruction, several
   independent banks and target-specific checks. Any application-level gain
   must survive reliability assessment and sensitivity analysis and justify
   its measured full cost. Smoother plots and successful optimization alone
   cannot justify that complexity.
10. **When should DPM, DP or BB be preferred?** Retain BB and proper direct DP
    as simpler, explicit references. Their unresolved full-functional UQ and
    their own empirical-support/base-measure tail restrictions must remain
    visible. Consider DPM only when a continuous population model and an
    externally defensible prior are appropriate, the application targets pass
    independent numerical/MCMC checks, and the cost is acceptable. An
    application-specific proper DP base also requires justification. No method
    is promoted as a new default, and no frequentist theorem is transferred
    between these model-based policies and the frozen comparators.

### Audited small-sample failures

Both normal n=100 failures were posterior-approved actions, not Range backups.
Case `8893cd9afb65a156e3af` (replicate2) has actual content .9024235005 but
signed displacement +.1040426843 SD, beyond eta=.1. Case
`81ae0893f115691f7297` (replicate13) has content .8961053739 and displacement
+.0044218770 SD: the content constraint fails. BB, direct DP, Range and Trim1
succeed in both cases. Their respective DPM widths are3.4640048 and 3.2527310
population SD. The independent density-integral audit reproduces these scores;
the failures are not floating-point ambiguity at a true constraint boundary.
The samples' independent multipliers are2.8098166 and 2.3158060. These two
observations do not identify a causal prior-scale mechanism or estimate a
population-wide failure rate precisely, but they directly demonstrate that
posterior approval is not a guarantee of joint frequentist success.

### Complete independent panel

The final study seal was written18 December2026 at 10:00:14 AM Boston. All 192
datasets,12 cells and 1,344 method records are present. The following table is
recomputed directly from all sealed case records by extended_dpm/final_review.py;
it checks agreement against the exported cell table. Widths are in true SD units.
All failed fits/gates and backups are included.

| Law | n | Joint successes DPM / BB / DP | Mean width DPM / BB / DP | DPM approved / backup |
|---|---:|---|---|---|
| normal | 500 | 16 / 16 / 16 | 4.804 / 3.651 / 3.662 | 9 / 7 |
| normal | 100 | 14 / 16 / 16 | 4.298 / 4.697 / 4.779 | 12 / 4 |
| heavy | 500 | 16 / 16 / 16 | 3.830 / 5.726 / 5.924 | 15 / 1 |
| heavy | 100 | 13 / 14 / 14 | 4.906 / 5.026 / 5.029 | 13 / 3 |
| split | 500 | 16 / 16 / 16 | 5.096 / 4.734 / 4.734 | 6 / 10 |
| split | 100 | 12 / 15 / 15 | 4.801 / 4.929 / 4.951 | 4 / 12 |
| Exp | 500 | 16 / 16 / 16 | 4.353 / 3.749 / 3.785 | 15 / 1 |
| Exp | 100 | 16 / 15 / 16 | 5.151 / 5.124 / 5.136 | 4 / 12 |
| Below | 500 | 16 / 16 / 16 | 5.313 / 10.062 / 10.060 | 13 / 3 |
| Below | 100 | 10 / 11 / 11 | 5.876 / 5.909 / 5.910 | 8 / 8 |
| Mixture | 500 | 16 / 16 / 16 | 4.601 / 4.999 / 5.111 | 16 / 0 |
| Mixture | 100 | 14 / 15 / 15 | 5.827 / 5.907 / 5.941 | 8 / 8 |

For n500, DPM approves74/96 actions and backs up22; all96 succeed. For n100 it
approves49/96 and backs up47. Of its17 small-sample joint failures,10 are approved
and 7 are backups. These pooled counts describe workflow composition ONLY;
different laws must not be pooled to claim a common reliability parameter.
All four approved split100 actions fail mean, one also content; its 12 backups
all succeed. Thus rejecting fewer fits is not itself a performance objective.

The n100 content/mean/joint counts for DPM are respectively:
normal15/15/14; heavy16/13/13; split15/12/12; Exp16/16/16;
Below15/11/10; Mixture16/14/14. Mean displacement is the recurring failure
mode, but content failures are scientifically important too. All are independently
reproduced by density quadrature. Both Mixture100 failures have displacement
about-.130 SD; one is an approved action and one a no-candidate Range backup.
DPM's small width difference versus BB/DP there is inconclusive and accompanied
by an additional observed failure. Below100's approved replicate 10 has content
.8681000482 at width10.01066946 SD even though a remote observation is present.

### Missing-tail and boundary analysis

Below100 contains 7 zero-remote,7 one-remote and 2 three-remote samples. Exact-count
stratification is post hoc; the pre-existing zero/nonzero strata remain separately
exported. DPM joint success is2/7,6/7 and2/2 respectively. Its zero-remote
approvals both succeed, but all five zero-remote backups fail the true mean
constraint. A no-candidate backup offers no uniform guarantee at this sample
size. BB/DP zero-remote success is3/7. Unconditional reliability stays primary.

The remote-count zero probability is .99^100=.366032 and .99^500=.00657048.
Seven observed zeros out of 16 at n100 are compatible with a material missing-tail
risk; no formal post hoc model-selection test is inferred. All 16 n500 samples
include at least three remote observations, so the n500 width benefit does not
establish missing-tail robustness. Eight DPM n500 actions are short body-only
intervals, with true signed displacement close to-.0995; the other eight span
the remote region, including three backups. Their mean width hides this mixture
of behavior. Avoid interpreting the average as a uniformly moderate interval.

For a finite-variance body and a remote component of mass epsilon translated
by M, with bounded within-component variances, the standardized displacement of
a bounded body interval tends to -sqrt(epsilon/(1-epsilon)) as M tends to
infinity. The eta=.1 critical mass is .1²/(1+.1²)=.00990099. This elementary
limit explains why a1% tail is near the tolerance boundary. It is a proposed
theoretical follow-up, not a universal finite-M impossibility result: the actual
Below law at M100 has a feasible short-body population oracle. The sign,
finite-M correction and retained body mean matter.

### Endpoint errors, qualification and reporting limits

DPM functional summaries are available for84/192 cases (47/96 at n500,
37/96 at n100). Its global interpreted full-functional qualification is zero.
Successful per-case numerical flags do not override the boundary audit.
BB/DP have192 descriptive summaries, also with unqualified full-functional UQ.
Different availability and unequal posterior draw counts prevent interpreting
a smaller conditional endpoint MAE or fewer observation-anchored draws as a
general inference advantage. Continuous kernels remove discrete support
anchoring but leave boundary atoms, flat minima and possible mode switches.

For binary policies, even16/16 has a pointwise exact95% interval [.79409,1].
For12/16 the interval is [.47623,.92734]; for10/16 it is approximately
[.35435,.84802]. These are pointwise exploratory intervals across many cells.
No simultaneous floor, superiority, equivalence or noninferiority claim follows.
Dense scores integrate represented randomization weights and use bounded-score
uncertainty, not independent Bernoulli intervals. Constant observed paired
contrasts remain unresolved, never a zero-uncertainty design estimate.

### Final verification and continuation decision

The final release gate passes with 62,920 completed manifests,325 protected
files/modes, Stage16 and both companions unchanged. It checks192 scientific
identities,1,152 distinct BB/DP purpose seeds and1,344 prediction-score references.
The final density audit agrees on1,120 available policies,1,135 represented
actions, maximum absolute numerical difference7.11e-15. All 6 normal initialization
failures have finite independent110-digit restricted-IG log masses, down to
-2745.0141. This is a numerical defect; posterior adequacy remains separate.
Required software checks pass, optional UBSan is unavailable.

The full192-case cost is 65.93771286 charged CPU hours, median 1225.090954 and
maximum1902.071489 CPU seconds/case. The pre-packaging total is78.4223 CPU hours;
later final-resource.json includes reporting and archive/readback. The study
summary wall clock covers only the continuation invocation. The final resource
receipt records first registration through final seal, including recovery.
Prediction and data seals, failed attempts, source locks and original unfavorable
results have not changed.

Prefer a bounded next version for arithmetic/functional qualification and saved-
bank adequacy analysis. Confirmation examples need234 or578 datasets per cell
under stated assumed alternatives and multiplicity, projecting2225 or5497 CPU
hours; neither fits the current remaining ceiling. No new experiment is run or
authorized by these calculations. See the detailed next-stage plan for gates,
deliverables, parallel tasks, stopping rules and article/coauthor implications.

## Supplemental saved-population moment investigation

A deterministic post hoc review now covers all ten approved n=100 failures and
nine first-index reference successes/backups within their five laws. All ten
failed cases' saved posterior median SDs lie below both true and observed sample
SDs. Seven descriptive 95% SD ranges and five mean ranges exclude truth; these
post-selected counts are not a calibration test. In Below replicate 10 the
sample SD/true SD is .9954, versus posterior median .1642, despite an observed
remote value. Its selected action has stored q=.99871875 but true content
.8681000482. Some successes also underestimate spread, so this is a lead for
explanation, not a sufficient causal rule. See
[evidence and replay](evidence/extended_dpm_v1/delivery/SAVED_BANK_REVIEW.md).

The fixed-global positive-domain prior gives a concrete mechanism to audit.
For a singleton cluster, g=0 and kappa=2 imply location|v,y ~ N(y/3,v/3)
on the log scale; its conditional posterior predictive component mean is
exp(y/3+2v/3)<=exp(y/3+2/3), since v<=1. This conditional identity is not a
description of every allocation. Inspect actual allocations, weights, residual
moments and the selected interval's q/r/mu/sigma decomposition before attributing
the full failure to prior shrinkage. The observed tail datum28.8263 gives a
singleton mean bound5.9721. Separately, zero-observed-tail cases pose an
information problem. More iterations and smoother densities cannot be presumed
to solve either problem.

Raw archive source: 7d5f231707d3dc55da56fc9382e88a3b35db0e60;
final charged CPU 79.032464924 hours. All archive
readback/offline-restore gates pass. The supplementary deterministic review is
delivered with final metadata after that packaging source commit; its raw inputs
are included in the archive and all original scientific records remain unchanged.
