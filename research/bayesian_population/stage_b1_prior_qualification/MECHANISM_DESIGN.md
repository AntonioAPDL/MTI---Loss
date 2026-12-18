# Conditional mechanisms and prospective B.2/B.3 — NOT RUN

B.1 calculates fixed-allocation, fixed-g restricted-NIG integrals. It does not
sample a posterior partition, global location, cluster weight or chain. The
registered grid has g=-1,0,1; repeated center g+d, d=-8,-4,-2,0,2,4,8;
n=1,2,5,10; and scatter variance 0 or 1. Singleton positive-scatter rows are
explicitly NOT APPLICABLE. Real and positive A/original/fixed are retained.
Positive observed z means X=exp(z), not a raw separation of z measurement units.

The center's global weight is kappa/(kappa+n): .2 for an A singleton and 2/3
for fixed. Variance is integrated over the updated restricted IG, not replaced
by its mean. The same-center different-scatter rows isolate the sum-of-squares
term. One-factor contrasts hold all parameters fixed except kappa, variance
floor, upper bound, or fixed g at the same observed z=4. They are algebra
contrasts, not new models to simulate/select. Historical prior comparisons
change multiple features jointly and are not causal ablations.

The 36 contrast records contain six A baseline rows, three real-domain
upper-bound checks (A and original both use vmax=4, so no parameter changes),
and 27 substantive one-factor changes. The three no-change controls are not
independent evidence of a variance-bound effect.

The separate frequency/separation table uses e=.001,.01,.05, real separation
2,5,10,20, equal within variances 1, and
Var(Y)=1+e(1-e)*separation^2. It also gives (1-e)^n for n=100,500. An unobserved
rare component and suppression of an actually observed point are different
mechanisms. Fixed-cluster shrinkage alone cannot diagnose their marginal
allocation/global-weight effects. A singleton may be genuine material or error;
retaining every extreme is not an automatic scientific requirement.

The old 192-case study remains exploratory and untouched. The four approved
n100 split failures were mean failures while backups succeeded; the saved
Below10 diagnostic had an observed remote point and suppressed posterior SD
and tail mass. These forensic facts motivate questions, not tuning. No old
outcome or hidden truth enters B.1's prior construction or thresholds.

## B.2 proposal: ordered diagnosis, no automatic execution

1. **Application gate first.** Obtain independent domain/scale, variability,
   frequency/separation, measurement-error and tail-contribution bounds, including
   acceptable prior exceedance probabilities. Freeze one A/domain/scale and
   prospective targets, or stop. No broad candidate search. A changed prior
   requires a later protocol; these banks cannot confirm that change.
2. **Numerical target gate.** Validate restricted-IG extremes, likelihood
   normalizers/Jacobians, physical moments, complete tiny partition targets,
   residual moments and true-population quantile/width bounds. Require finite
   certified inputs before advertising global functional certificates. Width,
   price, endpoints, standardized displacement and q-boundaries have separate
   error budgets. Do not infer endpoint accuracy from objective gaps alone.
3. **Sampler engineering gate.** A Design-A posterior implementation must target
   the actual shared-g hierarchy and same variance restrictions. At fixed g,
   compare small partition sums with collapsed conditionals; separately verify
   global updates, occupied/residual weights and equivalent representations.
   No fit is supplied by B.1. Transition correctness does not prove exploration.
4. **Independent precision gate.** Register independent chain/bank initializations,
   warmup, stopping, rank/folded R-hat, bulk/tail/local ESS and direct MCSE for
   moments, tail shares, W/price and feasibility. Constant/rare indicators need
   binomial precision, not a spurious ESS pass. Multimodality, residual and
   discretization errors are distinct failure categories. All attempts retained.
5. **Own-model SBC gate.** New independent full-hierarchy priors and data, never
   B.1 replay populations or old cases, with calibrated rank/tie/autocorrelation
   handling. Include likelihood, mean/variance/tail and qualified functional
   quantities. A possible fixed design is 128 datasets/domain only after timing
   and precision/power registration; that number is not authorized or asserted
   sufficient here. SBC checks implementation under the model, not external fit.
6. **Controlled mechanism gate.** Prospectively use independent synthetic
   diagnostic cells: n=100,500; deliberately zero, one or five remote observations;
   transformed separation 4 or 8, in each scientifically justified domain
   (24 cells across both domains if both justified). These conditioned cases
   are diagnostics, not a frequentist validation panel. Freeze one candidate
   and reference comparisons; isolate location shrinkage, global g, variance
   restrictions, allocations, weights, numeric errors and exploration separately.
   Begin with exact tiny allocation oracles; no allocation sampling in B.1.
7. **External model check.** Use genuinely independent application observations
   or external fixed laws chosen before outcomes. Prior/model misspecification,
   posterior numerical error and decision-policy failure must remain distinct.

Timing is a gate, not a fabricated ETA. B.1 measures prior generation/queries;
those timings do not estimate absent Design-A posterior-chain costs. A future
allocation should first reserve a bounded engineering/timing step (for example
one CPU-hour), then project all independent banks/SBC/diagnostic cells, memory,
disk and finalization reserve from observed costs. The historical 5.6-CPU-hour
functional-fit estimate belongs to another implementation and cannot justify
a new allocation. No scheduler request or posterior runtime is approved here.

## B.3 proposal: independent comparison only after B.2

Register a new paired pilot covering the full intended scope, including adverse
cases, with one frozen candidate and existing references. Outcomes include
joint success J_F, posterior q_x, paired widths/prices, numerical/approval/backup
status, and sensitivity of mean width to rare large reports. Keep failures and
backups in denominators. A common reliability floor is not matched reliability.
Do not add a new policy or select favorable laws from old results.

Choose confirmation sample size from independent pilot discordance and paired
width variance plus expert-specified meaningful margins and multiplicity.
Freeze it before confirmation; new seeds/populations, no optional stopping,
retuning, old-case pooling or repeated favorable reruns. An underpowered result
is inconclusive. Any proposed step needs a separate scientific and resource
authorization. The main MTI article does not wait for B.2 or B.3.
