# Extended DPM investigation: prospective protocol

Baseline a663b38d5f6f6b00cbcf62a1b61c95869841f1ff. This is a separate opt-in
research extension. The manuscript, Stage16, companions, all old evidence,
defaults and original development/confirmation schedules stay closed. The user
authorizes 256 aggregate CPU hours, background execution and safe main release.

## Preservation, sequence and resources

Commit this protocol/configuration before new comparative outcomes. Record hashes
and executable modes of every existing tracked file, historical archive hashes,
software and environment. Reproduce all four previous fixed-global failures with
the exact old seeds and compare saved parameter arrays and diagnostic results.
Reproduce one original hierarchical failure as an additional baseline.

Jerez has 64 logical/32 physical CPUs, no scheduler on PATH, no CPU cgroup quota,
and no documented numerical core restriction in the login policy. Use at most16
low-priority, single-thread CPU workers, distinct physical CPUs when possible;
leave other jobs untouched. Stop launching at load48 or available RAM<32GiB.
Use a persistent tmux controller, immutable job records, atomic checkpoints,
POSIX controller lock, process-tree accounting and CPU reservation before launch.
Total ceiling256h includes tests, failed jobs, diagnostics, extraction and archive
work. Reserve2h for reporting/packaging. Each worker<=4GiB RSS/AS, tree<=64GiB,
new scratch<=32GiB. Record measured1/4/16-worker throughput before expansion.
No implication of a facility-reserved exclusive allocation.

## Targets and priors

Response kernels are normal in real units, lognormal in positive units. Existing
proper hierarchical base: g~N(0,2^2) real or N(0,1) positive; v~IG(3,.25)
restricted[.0009,4] real/[.0009,1] positive; m|v,g~N(g,v/.25).
Fixed-global alternative: g=0, kappa=2, v~IG(3,.25) restricted[.0009,1].
Alpha=1 fixed in both models, so concentration diagnostics are mathematically
N/A, not discarded stochastic targets. Anchor1/offset0 external engineering
units; no truth-dependent or empirical-Bayes calibration, no prior selection
by width/coverage. Report analytic moments1/2/4 and prior predictive distributions
for both domains BEFORE fitting. Neither base is physically elicited.

## Small sampler menu and validation

1. Unchanged blocked Gibbs, including existing exact collapsed global-location
   block, K20; K40 for truncation comparison. Baseline model is a finite
   last-stick-one approximation, explicitly distinct from an infinite DPM.
2. Collapsed CRP allocations under the SAME infinite-DPM base/prior, integrating
   m,v analytically including every variance-truncation normalizer. Plain Gibbs
   and Gibbs plus one random two-anchor sequential-allocation split/merge MH
   proposal per sweep are compared. Random g updated by a one-dimensional
   marginal slice kernel, followed by fresh conditional component parameters.
   Posterior mixing measure reconstructed by DP conjugacy, including residual
   base components. No finite symmetric mixture is mislabeled a DPM sampler.

Before fits: cluster marginal vs independent quadrature; all partitions n4
exact posterior oracle, Gibbs detailed balance/invariance and split/merge proposal
balance; K1 location/variance oracle; posterior reconstruction moments; gamma
truncation, lognormal moments and serial/parallel/checkpoint identity tests.
Review Neal(2000), Jain-Neal(2004), Walker(2007), Kalli et al.(2011),
Papaspiliopoulos-Roberts(2008), van Dyk-Park(2008), Vehtari et al.(2021).
Slice/retrospective/gradient alternatives are reviewed, not all implemented.
Reject unjustified target-changing shortcuts. Reuse existing numerical engines.

Pre-production implementation note: Python collapsed allocation took11.86 CPU
seconds for20 n500 sweeps. The measured bottleneck justified a sampler-only
C++ loop using the INSTALLED SciPy Gamma P/Q C API, checked against the Python
target and exact partition oracles. It adds no dependency and changes no MTI
optimization code. PCG64 still supplies every permutation/uniform; source,
compiler flags, SciPy ABI and binary hashes are pinned. Native20-sweep timing
was.109 CPU seconds in the initial matched-size engineering check; formal
multicore throughput is measured separately before production.

## Diagnosis and escalation

Four archived observations: normal/heavy x n100/500. Separate versioned new
streams; four deliberately different initial allocation structures (one cluster,
ordered4, ordered8, random8); random globals start at prior center plus
[-2,-.5,.5,2] prior SD. The blocked reference draws initial component parameters
from the original proper prior around these overdispersed global starts; its
first allocation update uses those parameters. Warmup2000; retained
checkpoints1000,2000,4000,8000. All
failing cohorts extend through8000 unless numerical/resource failure; no selective
restarts. Same states/prefixes persist; no discarded bad chains. Longer16000 only
when maxRhat<=1.03 and minESS>=200 at8000, within remaining64h diagnosis budget.
All samplers/priors/four fixtures assessed. Stop a candidate after numerical
invalidity; do not tune priors, step sizes or diagnostics against results.

Initial gate: rank splitRhat<=1.01, bulk AND tailESS>=400 for all registered
nonconstant stochastic model and population targets; MCSE mean<=.01 sampleSD
for physical means/SD/quantiles, <=.005 for probabilities/densities in declared
units. Empty-state/occupancy/variance-contribution diagnostics remain visible.
Tail first/second moment MCSE thresholds are .01 sampleSD/.01 sample variance,
respectively (declared before the new diagnostic fits).
Only mathematically fixed quantities excluded. Empirical constants unresolved.
Population summaries: mean,SD,CDF at observed .1/.5/.9 quantiles, density at median,
population .05/.5/.95 quantiles, tail mass and first/second moments above observed
.95 quantile; model summaries occupancy,g,empty weight/second share,largest
occupied variance,terminal weight where applicable. Identical data thresholds
are fixed before chain sampling. No label-dependent parameter Rhat gate.

For state survivors, extract all retained paths at primary eta.1 and free using
the validated native engine; all13 paths on a fixed128 stratified subset;
100x tighter solves on64 fixed stratified draws. L/U/W/tilt/price/free endpoints
receive Rhat/ESS and MCSE gates; 95% credible limits need MC uncertainty brackets
<=.1 sampleSD (tilt dimensionless). Constant rare prices unresolved unless proved.
Failure does not invalidate a separately qualified fixed-action decision target.
Numerical failures are retained, never dropped; unresolved endpoints near ties
are not called precise. Truncation K20/K40: independent four-chain comparison,
target mean differences<=.01 sampleSD+3 combinedMCSE; terminalmax<=.001.
Collapsed reconstruction uses mass1e-12, omitted kernel moment bounds1e-8 with
risk1e-8/draw;100x tighter coupled reconstruction and input/moment audits.
This is tested stability, not general optimizer-continuity proof.

MCMC joint probabilities use chain diagnostics and dependence-adjusted MCSE,
never IID binomial certificates. Independent four-chain search/check banks;
q0=.95, conservative check qhat-2.576*MCSE>=.95 with indicator ESS>=1000,
Rhat<=1.01, MCSE<=.005; this is an asymptotic numerical criterion, not a rigorous
false-approval guarantee. Constant all-success indicators unresolved. Search
the unchanged closed-span menu (.99/.997 ladder), Range fallback separately
reported. No shortest-feasible-interval certificate is claimed.

Prospective decision implementation detail (before any new q evaluation): search
uses the first1024 retained draws of each of four chains; the independent check
uses every retained draw. Indicator ESS means dependence-adjusted MEAN ESS,
min(N,qhat(1-qhat)/MCSE^2), plus rank bulkESS>=1000. MCSE is the larger of the
R posterior mean MCSE and within/between-chain batch MCSE. Binary quantile-tail
ESS can be undefined when both tail quantiles equal1; report it and the original
general scalar-gate result, but use the registered indicator-mean criterion for
this separate decision target. This changes no continuous model/population or
functional tailESS requirement. Empirically constant indicators stay unresolved.
The n100 observed-count guard is ceil(.934n)=94, n500467, identical across methods
in any new comparison; no mean theorem is inferred from this guard. Explicit
retained-mass rescaling handles posterior reconstruction normalization; omitted
raw moments have their own bounds and union risk. No exact floating certificate
or frequentist reliability guarantee is inferred from approximate MCMC limits.

## Conditional independent comparison

Only sampler/prior/model configurations qualified for the relevant inferential
target enter that target's comparisons. First qualifying computational method
by median ESS/CPU across all4 fixtures; retain both priors without outcome
selection. If none qualify, scientific comparison NOT RUN with exact blockers.
Independent phase streams, never old development/confirmation. Fresh paired
16 datasets/law at n100 and500: normal,heavy,split,Exp,Below,Mixture (192 total).
Generate only after qualification/resource gates; fit API never receives law,
truth or multiplier. BB/directDP/frozen references use unchanged models/rules;
full BB/DP functional UQ stays explicitly unqualified. Seal predictions then
score endpoint/tilt/width errors, scalar UQ, content/mean/joint success, approval,
backup/unavailable, width,time/memory. Include posterior predictive CDF adequacy,
misspecification and latent-tail strata descriptively. No post-hoc winner or
calibration claim; no confirmatory data this stage. If192 cannot fit112h,
complete16/law n500 first, then n100; otherwise stop before partial law groups.
Any future confirmation needs a separately committed independent design.

## Completion

Archive raw traces/checkpoints/failures with member and whole hashes. Publish
compact evidence, figures, executive and technical reports, exact gate verdicts,
lineage and replay commands. Verify protected bytes/modes, old regressions,
transition tests, all manifests, remote refs and clean tree. Safe engineering
release can merge/push main and preserve the branch even when scientific gates
fail. Answer all10 brief questions without manufacturing positive findings.
