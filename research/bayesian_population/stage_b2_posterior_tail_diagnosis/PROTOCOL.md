# Stage B.2 registered implementation and ordered execution

This is the explicit 20 December 2026 execution revision, not B.1R. All old
work is read-only. Base main is 0a6ed272b46d6c22762754f635251b73987dcf3f.
The exact author brief and new allocation are preserved privately. config.json
and TARGET_DICTIONARY.json lock all IDs, coordinates, targets, numerical risk,
precision and stop rules before derived output. This registration commit is
recorded separately from subsequent run-code commits.

## Target and algebra correction

Reuse dpm_target_qualification.model.design_a, its normalized cluster target,
engines.collapsed_global_posterior, repaired minimax_followup.gamma and installed
posterior diagnostics. No historical Prior accepts vmin=0: never pass A through
that historical positive-cutoff constructor. Section 2.3 of the author brief
has a typographical exponent: the cluster marginal factor is Gamma(a_j)/b_j**a_j,
not Gamma(a_j)/b_j**a. This is independently integrated, not a prior change.
Use centered within-cluster squared deviations and Welford updates, not an
unchecked difference of large squared sums. No split-merge or compiled rewrite.

Each sweep updates allocation with theta/v collapsed conditional on g, draws
occupied v given partition/g, and then g given partition/v with theta integrated.
These are an auxiliary-variable Gibbs kernel on the exact partition/g marginal.
Discard auxiliary v. At output regenerate v/theta conditional on current
partition/g, then occupied Dirichlet weights and residual DP conditional on that
same g. Output draws never alter the chain RNG or feed stale atoms into the
allocation step. Independent namespaces identify every chain and output state.

## Locked scope

Four engineering and four locked fixtures cover both domains; exact fixture IDs,
sample sizes and construction are in config.json. Deterministic normal-quantile
bodies with prescribed remote observations are engineering inputs, not a
mechanism panel or independent scientific replication. Tiny references enumerate
unlabelled partitions through n=7; expensive integrated checks use locked n=4.
Two n50/32-sweep profiles estimate actual RB/full-draw/diagnostic cost. Profiles
do not count as qualified fits. All four independent starts and seeds are locked.

Engineering uses 512 warmup and 2048 retained sweeps per chain, one bounded
extension of 4096 if needed. No warmup/tolerance changes after outcomes; no
extension beyond this schedule. Retain every state for diagnostics and compact
moments/labels sufficient for replay; full population draws are reconstructable
from fixed independent per-state seeds. G2 requires every declared primary
target in every locked and engineering fixture, both domains. No post hoc
narrowing. Constant q indicators are unresolved, not an ESS or precision pass.
No iid-binomial bounds for MCMC. Rhat<=1.01, bulk/tail ESS>=400 plus actual
target MCSE and residual ambiguity must pass separately. Margins are engineering
screens, not posterior reliability guarantees. Independent tiny partition/g
reference agreement must also pass. An unqualified algorithm yields no scientific
verdict against A. Correctness of finite tests does not prove convergence.

Primary action is menu index zero, c=.9/eta=.1. Secondary menu actions remain
descriptive and cannot bypass a failed primary gate. Mu MCSE<=.01; M2 MCSE<=2%
of max(1,|estimated M2|); tail probability/content <=.001; standardized
displacement <=.002; q<=.005; tail M2<=2% of max(1,|estimated tail M2|).
Continuous primary quantities also require rank diagnostics. Signed tail first
moments and centered tail shares are reported with their own diagnostics.
An unestimable primary result is unresolved, never omitted.

Full-population calculations carry residual mass, absolute first/second moment
Markov bounds and finite numerical margins separately. Registered checkpoints
K64/K128 have a union bound over two orders, two checkpoints and a ceiling of
3,000,000 population draws, with total residual family risk .001. Both truth
and fitted draws consume this ceiling; a new ID/continuation cannot silently
reset it. Conditional Markov bounds use the actual g and remaining mass. Unknown
residual density is never bounded by probability mass alone. No L2 claim.

## Later-phase registration (no automatic execution on failed gates)

G0/G1/G2 first. SBC IDs are S-{domain}-{0..31}, n50, fresh CRP generative draws
and conditional truth G, not B.1R banks. Prior generation uses Gamma rejection
independently of posterior inverse-Gamma inversion. Truth parameters never enter
the fitting API. Four rank bins and eight prespecified targets per domain;
Bonferroni KS alpha .05/16. Synthetic rank experiments (2048 replicates) assess
power against declared gross bias/dispersion defects; >=.8 power is required.
This is a gross-defect diagnostic resolution, not ability to exclude modest
miscalibration. Randomized ties have independent seeds; retain rank intervals.
Use 32 full posterior draws, eight per independent chain at spacing64. Check
lag64 sensitivity; approximate MCMC SBC is explicitly labelled. Data-dependent
score is mean log probability in fixed model-scale halfwidth .1 bins around
observations, not a point-density log likelihood with unbounded residual density.
Power/budget/convergence/ambiguity limitations leave G3 unresolved. Keep all IDs.

Only G0-G3 opens M-{domain}-{body-only,tail0,tail1,tail3}-{0..3}, n100, epsilon.01,
body variance1, remote variance.25, real separation6/log separation2.5. Truth
second moments are 1.36 real and .99*exp(2)+.01*exp(5.5) positive, so remote
material is consequential. Counts are conditioned, never unconditional iid
coverage. Tail threshold is model midpoint; exact tails include overlap.
Empirical and frozen BB are the two references. Replicate0 has a separately
labelled known-membership oracle; no tuned prior or causal interpretation.
Scientific error margins: M2 relative .10 with scale floor1, tail mass .005,
tail share .10. Fixed menus are frozen before data, no optimizer policy/B.3.
All primary requested/failed/unresolved/not-run IDs stay in denominators.

## Resource and site policy

Fresh author allocation16 aggregate CPU-hours; initial engineering1 hour within
it; >=1.6 hours reserved for verification/delivery. Standalone Stat server per
/etc/motd, no squeue/qstat detected. Existing unrelated jobs remain untouched.
At most four nice5 single-thread workers, <=1GiB AS per worker, <=4GiB new private
files. Initial profile serial; expand only from measured full target costs and
available headroom. Reservation/worker CPU caps and parent accounting include
failures and tests. No unlimited background process; foreground supervised jobs
are preferred. No other-stage allocation or CPU availability claim inferred from
64 visible cores. Stop incomplete scope as UNRESOLVED at budget gates.

## Delivery

Phase-specific source commits precede runs. Add only B.2 source/evidence paths.
Preserve all877 old paths, their filesystem/Git modes and bytes, old branch tips,
companions and original checkout. Reports state G0-G7 and A-E outcome, actual
cost, exclusions and retained failures. Restore a compact archive and Git bundle,
build/inspect advisor PDF, push research branch first, re-fetch main and integrate
normally. No B.3, manuscript edits or practical prior qualification.

## Amendment 01 — binary estimand diagnostics (after engineering only)

The initial E runs found that inherited generic ess_tail operates on 5th/95th
quantile indicators. For a Bernoulli variable one can be identically constant
even when the event is well sampled. Its unavailable value cannot be repaired
by more iterations and is not ESS of the event mean. This diagnostic-type
implementation error does not imply a posterior transition defect. Preserve
all four original attempts, UNRESOLVED assessments, checkpoints and CPU.

Use rank Rhat<=1.01, direct indicator ESS>=400 and MCSE<=.005 for q; numerical
ambiguity remains .001 and genuinely constant events remain UNRESOLVED.
Quantile-tail ESS stays reported NOT APPLICABLE for binary means, never a
passed package diagnostic. Continuous targets retain bulk/tail ESS400.
No prior, transition, parameter, scientific margin or precision is changed.

AMENDMENT_01.json fixes fresh R1-E/R1-L IDs and seeds before corrected output.
Old attempts are not rerun/promoted; deterministic fixture values are identical.
An independent synthetic Bernoulli check demonstrates the error; constant-event
rejection remains tested. This is the single allowed diagnostic correction.
Further qualification failures stop expansion. The one-hour initial engineering
cap includes interrupted attempts. SBC/mechanisms remain gated and untouched.
