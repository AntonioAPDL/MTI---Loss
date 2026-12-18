# Initial audit and interpretation of possible failure mechanisms

Baseline a663b38. Read the new final report for outcomes of the expanded runs;
this audit separates inherited observations, implementation issues and causal
hypotheses. All prior scientific schedules stay closed.

## What is reproduced

All four previous fixed-global n100/500 normal/heavy fits reproduce bitwise in
weights, locations, variances, traces, allocation counts and sampler summaries.
The original hierarchical normal100 K20 failure also reproduces bitwise. These
are exact old seeds and observations, not replacement failures. Historical
whole-archive SHA256s and compressed member readback pass for all three archives.

Previous fixed-global maxRhat/minESS: normal1001.398/8.72; normal5001.060/51.89;
heavy1001.026/244.44; heavy5001.303/10.53. The prior allowed heavy100 extension
still had occupancyRhat1.01427/ESS324.49. The original hierarchical normal100
global-location Rhat1.617/ESS6.70 accompanied sigmaRhat1.149/ESS18.54.

## Demonstrated facts versus hypotheses

| mechanism | inherited evidence and interpretation |
|---|---|
| global location dependence | Old marginal-g block improved some normal500 global mixing; other cohorts still failed. Removing random g did not eliminate failures. Global coupling is a contributor candidate, not a complete demonstrated cause. |
| allocation/occupancy exploration | Label-invariant occupancy failed in the nearest fixed-global cohort. Motivates marginal allocation and split/merge moves; not proof that every population functional is wrong. |
| empty components | Old empty raw second-moment contributions were slow/variable. Integrating unoccupied atoms out of allocation dynamics is mathematically available. Reconstruct them for actual population draws rather than dropping their uncertainty. |
| prior tails | Original positive predictive fourth moment is1.1836244e17, versus133.6948 for fixed-global; second moments202.3688 versus1.53394. Both proper, neither physically elicited. These analytic differences are real, but do not alone establish posterior model inadequacy or explain every convergence failure. |
| concentration behavior | Alpha=1 is fixed by both registered models. There is no stochastic alpha chain to diagnose or tune. |
| truncation | Old normal100 fixed-global maximum last weight.00964 exceeds.001. K40 and infinite-partition reconstruction investigate this separately from mixing. A small last weight alone is insufficient for tail moment accuracy. |
| initialization | New independent overdispersed initializations are deliberate. They improve diagnostic challenge; no controlled factorial experiment isolates initialization as a cause. The new blocked reference uses the existing marginal-g transition with the same declared overdispersed g starts as other methods. |
| chain length | Old1000/2000 evidence did not establish that8000/16000 would fail. New registered prefix diagnostics test this without selective restarts. |
| numerical functional accuracy | Previously tested extraction accuracy does not qualify posterior draws. Retain all old tight-tail numerical failures and test new draws independently. |
| population misspecification | Bounds on component variance and smooth positive density can constrain tail/edge/gap approximation. Model adequacy requires separate scientific evidence, not visual density agreement or MCMC diagnostics. |

The marginal sampler integrates component parameters AND the mixing measure
for allocations; conditional reconstruction restores random density uncertainty.
It is an infinite-DPM target under the declared base. K20/K40 blocked samplers
are finite approximations. Changes in performance cannot automatically be
attributed solely to one sampler when truncation or prior differs.

## Numerical and execution incident record

The initial short scaling run stopped after a compiler-warning-only source
cleanup changed the checked binary fingerprint before rebuild. Its failure is
retained. A separate long1/4/16 benchmark used rebuilt code and identical streams.

The first production launch exposed accumulated subtraction error in cluster
sufficient statistics: a singleton's apparent SSE was-2.718e-13 after16 sweeps
in the exact failing normal100 seed/chain1. Mathematically a singleton SSE is0.
Both Python/native kernels now use that identity, reset remaining singleton sums
to its actual observation, and rebase statistics from allocations each sweep.
No likelihood, prior, tolerance, diagnostic threshold or seed was tuned. The
same failing stream passes1000 sweeps; long native resume checks pass. Every
first attempt is retained, including32000 partial retained engineering draws.
There were no completed qualification cohorts or scientific comparison outcomes.

The initial controller provisionally charged full job reservations on errors.
Its preserved entries are reconciled to a conservative bound: sum of all
single-affinity/single-thread worker wall durations plus60s=1128.77965 CPU seconds.
The negative reconciliation entry releases only that artificial reservation,
not spent compute. New jobs use wait4 actual child/descendant rusage, live tree
monitoring and reservation before launch. All failures remain charged.

One administrative native-build command used the old CV1 governor, adding a
1.842531CPU-second BUILD receipt to its external ledger. It ran no old scientific
schedule, changed no historical archive, and is charged again conservatively
within the new setup allowance. No old result or failed evidence was removed.

UBSan cannot link on this host because/usr/lib64/libubsan.so.1.0.0 is missing.
Keep the build log and label unavailable; do not claim sanitizer qualification.
The final software evidence records independent oracles, regressions and the
available guarded/debug compiler checks separately.

The corrected sampler then revealed an independent diagnostic quantile problem
on normal500: the existing native coordinate stopping rule can meet its
coordinate enclosure while its representative fails the separate2e-14
probability-residual check. No quantile tolerance was loosened. A new opt-in
diagnostic wrapper retains passing native values and otherwise uses an independent
bracketed CDF/SF root with the SAME probability check. Each repaired draw is
flagged in metadata. The MTI optimizer and all old source files stay unchanged.
The second attempt's24 completed and8 failed jobs, including all successful
normal100 banks, remain under attempt2. Replays keep the same observations,
priors, seeds, transitions and gates; duplicated draws are never pooled as new
posterior information or scientific replications. Failed original quantiles
are not erased. Final evidence checks parameter-prefix parity with those banks.
