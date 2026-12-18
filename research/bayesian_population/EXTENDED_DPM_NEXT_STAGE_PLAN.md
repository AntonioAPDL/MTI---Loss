# Extended DPM: decision plan after the current investigation

Prepared 18 December 2026, about 8:55 AM Boston time (EST).
Status: provisional, based on 160 of 192 completed independent datasets.
The remaining Below and Mixture n=100 cells can change the assessment. This is
a planning document; it introduces no new experimental registration or execution.

The immediate recommendation is to finish and preserve the registered study,
then distinguish numerical repair, functional qualification and model adequacy.
The current evidence does not justify promoting DPM as the default or starting
a larger comparison merely because some intervals are shorter.

## 1. Current state and what completion means

The scientific implementation is locked at
`804f8db4c959ef17841d15f1da2d3b3fcd3d03e9`, with the original study baseline
`a663b38d5f6f6b00cbcf62a1b61c95869841f1ff`. Later reporting, operational repair
and audit changes do not change the locked sampler, fitter, scorer or protocol.
The current study remains closed to tuning, replacement datasets and new priors.

| Item | State at this review | Required next outcome |
|---|---|---|
| Independent paired datasets | 160/192 scored, 83.3% | Finish remaining 32 |
| Large samples, n=500 | All six laws complete, 96/96 datasets | Preserve seals and all failures/backups |
| Small samples, n=100 | Four laws complete, 64/96 datasets | Below16 active, Mixture16 queued |
| Workers | 16 progressing, one thread/core affinity each | Retain the existing resource controls |
| Required software tests | Passed; fitter source hashes unchanged | Final complete-artifact verification |
| Protected work | 325 files retain bytes/modes; Stage16 and companions unchanged | Repeat final protection gate |
| Full optimizer-functional qualification | Zero interpreted passes | Report this scientific limitation explicitly |
| Fixed-action qualification | Both fixed-prior infinite samplers passed four engineering fixtures | Keep this narrower qualification distinct |
| Reports and deterministic planning | Queued after study completion | Inspect final results and figures |
| Raw archive, final receipts and publication | Pending | Complete these after review |

Software success is not a promise of statistical superiority. A complete,
reproducible negative finding also completes the investigation successfully.
Final delivery requires the executive/technical reports, inspected figures,
compact evidence, verified raw archive/offline history, final resource ledger,
handoff and verified main/feature publication. The automatic queue stops at
reports/checks/planning ready for review; it does not perform that final delivery.

## 2. Evidence that should determine the next decision

Every policy result below includes all registered cases and Range backups.
Widths are means in true population SD units. Joint success means both true
content >=.9 and absolute standardized retained-mean displacement <=.1.

| Law | n | DPM joint /16 | BB joint /16 | DP joint /16 | Width DPM / BB / DP | DPM approvals /16 |
|---|---:|---:|---:|---:|---|---:|
| normal | 500 | 16 | 16 | 16 | 4.804 / 3.651 / 3.662 | 9 |
| heavy | 500 | 16 | 16 | 16 | 3.830 / 5.726 / 5.924 | 15 |
| split | 500 | 16 | 16 | 16 | 5.096 / 4.734 / 4.734 | 6 |
| Exp | 500 | 16 | 16 | 16 | 4.353 / 3.749 / 3.785 | 15 |
| Below | 500 | 16 | 16 | 16 | 5.313 / 10.062 / 10.060 | 13 |
| Mixture | 500 | 16 | 16 | 16 | 4.601 / 4.999 / 5.111 | 16 |
| normal | 100 | 14 | 16 | 16 | 4.298 / 4.697 / 4.779 | 12 |
| heavy | 100 | 13 | 14 | 14 | 4.906 / 5.026 / 5.029 | 13 |
| split | 100 | 12 | 15 | 15 | 4.801 / 4.929 / 4.951 | 4 |
| Exp | 100 | 16 | 15 | 16 | 5.151 / 5.124 / 5.136 | 4 |

Interpretation:

- The sampler investigation made substantive progress. Among configurations
  eligible on all four engineering fixtures, split/merge attained median minimum
  population ESS/fit CPU second19.1730 versus8.65384 for plain collapsed Gibbs.
  This is a within-menu efficiency comparison with the same declared target,
  not a full deployment-cost comparison against BB/DP.
- Both normal100 failures were approved DPM actions. One missed the mean bound;
  the other retained content .8961054. All four approved split100 actions failed
  the true mean bound, one also content; all12 Range backups succeeded. These
  are important counterexamples to treating posterior approval as a frequentist
  guarantee. They do not isolate one causal explanation among prior/model fit,
  finite-sample behavior or limitations undetected by finite diagnostics.
- The Exp100 policy achieved16/16 primarily through backups: only4 were approved.
  It was also slightly wider than DP. Its success is not evidence that the DPM
  posterior alone solved the decision problem.
- Sixteen successes yield an exact pointwise95% reliability interval
  [.79409,1]. Twelve successes yield [.47623,.92734]. These are exploratory
  pointwise intervals across many cells, not simultaneous confirmatory claims.
  Do not pool different laws to claim a common .95 floor or infer equivalence
  from equal successes. Paired method comparisons must preserve their pairing.
- Continuous posterior densities change endpoint geometry. They do not establish
  more accurate endpoints, calibrated uncertainty, unique optima or immunity to
  optimizer mode switches. All decision methods still use the same observed
  endpoint menu. Functional resolution fractions also depend on draw count.
- Per-cell reliability averages over the registered random scale multiplier as
  well as sampling. Standardized width does not make the fixed-unit prior scale
  invariant. This panel is not calibration under data drawn from that prior.

## 3. Finish v1 before choosing a new experiment

Run the existing queue only. Require the study seal, 192 registrations, all seven
method records per case including unavailable comparators, source/seed/data links,
prediction-before-scoring evidence, and the full independent density-integral
score audit. Read numerical failures, functional availability, probability gates,
approval/backup counts and paired contrasts together. Preserve unfavorable cases.

For Below100, inspect zero, one, two and at-least-three remote-observation cases
descriptively, retaining the unconditional denominator. Finer strata added after
seeing results must be labeled post hoc. They cannot become fitting inputs,
procedure-routing rules or a reason to generate replacement observations.
For Mixture100, check whether the favorable n500 finding persists in the actual
policy, including its backups and failures. Neither remaining cell is optional.

Inspect the final scientific figure and engineering diagnostics. Complete the
ten-question technical assessment and concise advisor report. Archive the exact
sources, full history, inputs, failed and incomplete evidence; verify every
payload/member mode, embedded manifest, compressed SHA and offline Git restore.
Keep the packaging commit distinct from the later final-receipt commit.

Success: all final artifacts and checks accounted for, honest scientific verdict,
clean Git tree and matching verified remote main/feature hashes. A missing host
UBSan runtime remains UNAVAILABLE; it must not be silently marked PASS.

## 4. Diagnose causes before expanding the model menu

| Problem | Evidence already established | First worthwhile task | Success / stop rule |
|---|---|---|---|
| Restricted-Gamma arithmetic | Four scaled normal500 initial partitions have float probability0 but finite110-digit log masses down to about-2153.5 | Test log normalizers, their ratios and conditional truncated draws together | Independent extreme-tail/ordinary-range agreement; otherwise retain numerical unqualification |
| Active-boundary tilt | Six original functional flags are dominated by root residuals near-.1 | Define boundary probability and conditional interior targets, with certified numerical classification | No solver noise counted as stochastic information; unobserved interior events remain unresolved |
| Near-zero width price | Zero atoms and small unresolved positive prices | Separate zero-price probability from positive-price size | Numerical bounds distinguish states; rare events require their own precision |
| Flat endpoint objectives | Endpoint movement exceeds1e-6 sample SD despite tiny width changes | Certify endpoint location or an explicit near-optimal set on saved populations | Meet the declared location target, or retain set/endpoint uncertainty rather than claiming a point certificate |
| Approved but failing actions | Normal100 and split100 examples | Decompose population mean, SD, retained moments and event probabilities using saved banks | Evidence-backed failure explanation; no assumed causal cure from one prior change |
| Unobserved tails | Below500 has3-8 remote observations in every sample | Examine the remaining n100 strata and derive contamination sensitivity | Application assumptions stated explicitly; no claim that smooth density fitting identifies an unseen tail |

These are separate problems. Fixing initial underflow cannot by itself explain
or cure the four approved split100 failures. More MCMC iterations cannot by
themselves turn optimizer residuals into resolved functional variation.

## 5. A bounded future engineering version

After preserving v1, use a separate branch/version/work root. First repair only
the demonstrated arithmetic issue, retaining the same mathematical model.
Evaluate restricted inverse-gamma log masses and log ratios without subtracting
underflowed tail probabilities. A finite log mass is insufficient: conditional
Gamma inversion/sampling must also work in the same tails. Use independent
high-precision quadrature and tractable conditional oracles, saved failures,
ordinary-range parity, detailed balance/small-partition checks, and resumed-chain
identity tests. Preserve every v1 failure as a regression fixture.

Prospectively fix the numerical tolerance and domain grid before treating new
results as validation. A reasonable proposed fixture criterion is absolute log
mass error <=1e-10 against a high-precision reference, followed by separately
declared ratio and conditional-draw checks; this is a proposed future criterion,
not a relaxed v1 threshold or an already achieved result. Benchmark the repair's
cost before extending it to long chains. If the repair fails accuracy, preserves
the wrong target or makes the cost unaffordable, stop and document it.

The numerical literature treats evaluation and inversion jointly; it motivates
this narrow task, but does not certify a particular unimplemented patch.
[Gil, Segura and Temme (2012)](https://ir.cwi.nl/pub/20433).

## 6. Define the inferential target at boundaries

For a future full-functional study, define the scientific target before drawing
new chains: optimal endpoints/width, the boundary event |tilt*|=eta, conditional
interior tilt when it is estimable, and the zero-price event. Use numerical
enclosures/free-interval feasibility to classify these events, with an explicit
unresolved category when refinement disagrees. A convenient epsilon chosen after
viewing traces is not a mathematical event definition.

Retain four overdispersed independent chains and rank/ESS/MCSE checks for genuinely
variable targets. Specify event-specific precision and independent-bank agreement
prospectively. All-zero/all-one MCMC event traces are not independent binomial
samples and do not imply known event probability. Conditional interior summaries
need sufficient resolved interior information; otherwise report them unresolved.
Handle zero-price atoms similarly. Do not waive registered quantities merely
because the width curve looks stable.

For endpoints, distinguish objective-gap accuracy from argmin-location accuracy.
A local curvature bound can translate an objective gap into a location bound only
under verified curvature and separation assumptions. For multimodal/flat cases,
report a certified near-optimal set when a unique point cannot be justified.
Choose either a defensible point target with its original precision requirement
or a newly defined set target; do not silently substitute one for the other.

Target-specific multi-chain diagnostics and quantile MCSE follow the principles
of [Vehtari et al. (2021)](https://arxiv.org/abs/1903.08008). The boundary/set
design above is this project's proposed next step and needs independent review.

## 7. Investigate adequacy using saved evidence first

Before changing priors, read the saved independent check populations for all
approved failures and representative successful/backed-up cases. Compare true
and posterior population mean/SD, retained first moment, mass, and the joint
event for the SAME selected interval. Decompose mean displacement carefully:
the posterior mean of a ratio is not the ratio of posterior means. Examine
gap bridging, tail moments, scale transport and between-bank agreement.
These diagnostics are retrospective explanations, not confirmation data.

Maintain an explicit hypothesis table: demonstrated arithmetic defect;
demonstrated numerical-functional precision issue; possible prior-scale shrinkage;
possible smooth-kernel behavior in gaps/tails; possible residual mixing problems.
Do not name one of the latter a demonstrated cause without a discriminating test.
The present three-quantile in-sample CDF discrepancy is not an adequacy test.

Only if these findings support a concrete model change should a limited candidate
be specified. Elicit an external physical scale and tail assumptions where possible.
If observed scaling/empirical Bayes is proposed, state it as a separate procedure
and include that step in subsequent evaluation. Do not supply generating truth to
the fitter or select a prior by the best widths/coverage on the192 now-seen cases.

Computation checking, model criticism and validation are distinct parts of
[Bayesian Workflow](https://arxiv.org/abs/2011.01808). A future small oracle/SBC
study can test a changed algorithm under its own generative model, but passing
SBC does not establish reliability under arbitrary DGPs. Account for MCMC
dependence and atom/tie handling in any SBC design.
[Talts et al.](https://arxiv.org/abs/1804.06788).

## 8. Use an analytic tail calculation before buying more simulations

For a remote component with probability.01, the probability of observing none is
.99^100=.36603 at n100 and .99^500=.0065705 at n500. The chance that all16 n500
datasets contain at least one is about.89990. Thus the absence of missed-tail
samples in the completed n500 panel is unsurprising; it is not a robustness test.
These are deterministic calculations from the existing registered generator.

A useful theoretical investigation is a finite-variance body with a component
of mass epsilon translated a distance M away, whose within-component variance
stays bounded. As M tends to infinity, an interval confined to a bounded body
has standardized displacement tending to -sqrt(epsilon/(1-epsilon)). For
epsilon=.01 its magnitude is.1005038, slightly beyond eta=.1; the corresponding
critical epsilon is eta^2/(1+eta^2)=.009901. This limiting calculation illustrates
moment sensitivity. It is not a claim that every body interval fails for the
actual finite-M=100 Below law, where a feasible short-body oracle exists.

Check the assumptions, finite-M bounds and overlap with the existing paper before
presenting any theorem or novelty claim. Do not expect a more elaborate sampler
to remove an identification problem that comes from unobserved contamination.

## 9. Require a real benefit and a resource design before confirmation

Specify the application target first: joint reliability floor/noninferiority,
practically meaningful paired width or loss improvement, failure policy and
acceptable deployment cost. Keep every failed fit and backup in the denominator.
State multiplicity and difficult-scenario requirements. BB/DP remain comparators
with their own unqualified full-functional UQ; they are not automatic gold standards.

The present16 replicates are exploratory. Seventy-two all-success replicates is
the mathematical best case for a two-sided95% lower bound reaching.95; it is
not an adequately powered design by itself. An illustrative one-sided test of
p<=.95 against ASSUMED p=.98 at alpha.05 needs234 independent datasets per cell
for about80.9% power. An illustrative36-test Bonferroni version needs578 for
about81.2%. Those assumptions are not estimates or commitments from this panel.

Using the current maximum completed whole-research-case CPU cost with50%
headroom, the12-cell examples cost roughly2225 and5497 CPU-hours. These are
planning extrapolations, not guaranteed upper bounds: repair and qualification
can change cost, and current runs include costly attempted functional work.
Benchmark a minimal decision-only implementation separately if that is the next
scientific target. Do not turn unused budget under256 hours into authorization
for a new production study. Commit an independent design and approved resources
before generating any confirmation observations.

## 10. Parallel work and stopping rules

While the current16-worker study runs, useful parallel work is writing the advisor
summary, reviewing the arithmetic/boundary proofs, checking citations and preparing
read-only case analyses. Keep these light enough to avoid delaying the experiment.
The automatic exports/audits/planning are already queued; launching duplicates
would conflict with immutable output records and the controller's ownership.

Defer additional prior grids, sampler families/HMC/slice implementations, larger
panels and confirmatory simulations. There is no demonstrated need for those to
resolve the current arithmetic and functional issues. Do not restart unfavorable
datasets, relax diagnostic gates or pool laws to create a reliability claim.

Proceed to a future model comparison only after the numerical kernel passes,
the intended inferential target qualifies, an application-relevant benefit is
specified, and the independent resource/power design is affordable. If these
conditions are not met, retain DPM as a research option and complete the article
using its supported methods and limitations. The manuscript and Stage16 remain
unchanged by this planning document.

## Evidence and continuation locations

- Raw current study: `/data/muscat_data/jaguir26/mti_bayesian_population_runs/edpm1`.
- Completed per-cell records: `scientific/cell-*-scored.json` and registrations.
- Runtime/status: `extended_dpm/status.py`; current log
  `scientific-comparison-continuation.log`.
- Fresh health receipt:
  `/home/jaguir26/projects/interval-coverage/MTI-Jerez/notes/bayesian_population/extended_dpm/health-20261218-0848-Boston.json`.
- Deterministic calculations:
  `/home/jaguir26/projects/interval-coverage/MTI-Jerez/notes/bayesian_population/extended_dpm/health-planning-deterministic-20261218.json`.
- Full background continuation instructions:
  `/home/jaguir26/projects/interval-coverage/MTI-Jerez/notes/bayesian_population/extended_dpm/BACKGROUND_HANDOFF.md`.
- Final v1 analysis must also read the last two cells, complete exported diagnostics,
  rare-count strata and final resource/confirmation-feasibility receipts.
