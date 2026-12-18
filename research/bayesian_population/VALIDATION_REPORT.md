# Mathematical and computational validation of Bayesian MTI populations

17 December 2026. Bounded engineering amendment, not completion of the registered
study. Read VALIDATION_DECISION.md for the scientific verdict and
VALIDATION_HANDOFF.md for the release/artifact receipt. All compact records below
are in evidence/comp_validation_v1; preserved first-delivery tables remain in
evidence/ and the original 90.5 MB archive.

## Executive assessment

Quantile inversion was the measured bottleneck. Per-draw caching, proved shape
restrictions where applicable, general density-bounded search and a native
kernel make the saved-population target substantially cheaper. Every comparison
pairs widths within the same F and uses all 12 finite allowances plus an explicit
unconstrained solve. The exact finite-law solver separates fractional allocation
from the closed hull and exposes ties. No new Gibbs loss, temperature or tilt
prior is introduced into proper Bayesian updating.

Numerical work does not resolve DPM posterior inference. All eight independent
original-kernel repeats and all eight prespecified invariant-block fits fail the
augmented state gate. The saved normal n500 full bank fails functional diagnostics
as well. Three prior sensitivities also fail state diagnostics. No qualified
posterior comparison, coverage, joint reliability or scientific superiority is
established. E5 is NOT RUN; development and confirmation R=0, tier unselected,
no confirmation lock or production allocation. The manuscript and existing
scientific defaults remain unchanged.

## Checkpoint and preservation

Initial research HEAD: 51bbc5d80fcbbc90bfaffb35fed9e423deb5cb62. Initial and
re-fetched main: 00abac6d46cbd809d3f3a461167c74785f5d095d. The prior four research
commits are retained, not rebased. New code lives under research/bayesian_population;
run16/engine.cpp is read-only. The 105 tracked protected paper/run16 files are
checked by bytes AND Git mode against the initial map, plus frozen.sha and a
scope diff from live main. The safe-release receipt records the final checks.
Reference roots remain read-only at RQR-GIBBS 150a7b7d8da2ebba61fed66674c8a044e550c33d
and MTI-EXTENSIONS 488d072507f977362ba6c2890e02692e81df9d72.

The original archive SHA256 is
8214007b3a4465de0a2a2bce3daf80910de557643513a67f4f98dc6b501f7f8f
(90,526,072 bytes). Whole-file and every embedded payload hash were verified
before use. Saved parameter arrays and coupled weighted banks, not replacements
from an unknown run, supply the comparisons. Stage15_Report.pdf remains
unavailable as documented by AUDIT.md; its historic claims are not independently
re-certified. The new claim_evidence.csv distinguishes reproduced, confirmed,
narrowed and inaccessible assertions.

## Mathematical contract and dispatch

THEORY.md proves continuous exact-content reduction under continuous positive
density on connected support, finite mean and positive finite variance; monotone
window mean and zero-shift root; natural-boundary existence and KKT limitations;
unimodal quasiconvex width and strict-shape uniqueness/clipping; the decreasing
density counterexample to width convexity; the small-content converse; and
log-concave width consequences in start, tilt and allowance. Weak shape alone
never supplies uniqueness. A single fixed content or sampled density grid does
not certify unimodality. Disconnected supports and atoms require their own target.

The published Saumard--Wellner review gives Bobkov's quantile-density
characterization at Proposition 2.21(c), not the supplied 2.22, under nonatomic
strict-CDF/support hypotheses. The note derives the MTI consequences rather
than claiming basic shortest-interval, log-concavity or BNP results as new.
The manuscript already contains the covariance bound and zero-price threshold
(eq:cs); the diagnostic amendment attributes it explicitly. Other primary
references and their limited roles remain in evidence/related_methods.csv.

Implementation dispatch is structural: exact common variance and mean span<2 SD
certifies strict log-concavity; exact common real centers certify unimodality;
lognormal transformation needs the stated log-density proof, not measurement-scale
log-concavity by assumption. Unknown mixtures always use global fallback. All
63 archived K20 comparison draws have unknown shape. General per-eta searches
share only immutable per-draw caches; pruning for one eta never prunes another.
Node bounds use monotone quantiles and component density extrema, with derivative
division disabled when lower density is unusable. Width-only nodes avoid moments;
root and final original-unit feasibility audits retain them.

The C++17 ABI uses no RNG/callbacks/global mutable model, fast-math or external
library dependency. Explicit builds are keyed by source, compiler, flags and ABI;
binaries have independent hashes. Input shapes/units/finite values, original
support, overflow, infeasibility and budgets are checked before/after the bridge.
Root/quantile enclosures are floating numerical safeguards, not a formal
outward-rounded interval certificate. Raw negative prices are retained, with
quantified numerical bounds; the unconstrained solve must also pass before its
paired price can receive numerical success. Endpoints near tied minima remain
less precise than objective widths.

For finite laws, ExactSweep interprets normalized binary64 masses rationally,
sweeps every P and P-c breakpoint plus open cells, and checks squared feasibility
without tolerance-based removal of tiny atoms. Tight supports at excluded cell
boundaries are handled separately. All equal rational-width support cells and
their attainable mean/allowance intersections are retained. The closed hull has
its own actual mass/mean; it is not a new solution to a whole-atom >=c problem.
Independent small-support pair enumeration and LP feasibility checks distinguish
this reference from the unchanged historical weighted kernel.

## Baseline and measured efficiency

The unchanged profiled reference used 146.87 CPU seconds and 218.24 wall on 63
saved populations. Quantile calls accounted for 126.24 of 145.10 path CPU seconds
(about 87%); 44,528 inversions were observed. Profiling overhead is not used for
speed ratios. The separate unprofiled matched comparison is:

| Fixture | Draws | Reference CPU s | Cached Python CPU s | Initial native CPU s | CPU ratio | Wall ratio |
|---|---:|---:|---:|---:|---:|---:|
| normal100 | 16 | 58.103 | 3.996 | .472 | 123.1 | 35.75 |
| normal500 | 16 | 52.629 | 3.868 | .416 | 126.6 | 7.84 |
| heavy100 | 15 | 12.487 | 4.876 | .552 | 22.6 | 3.32 |
| heavy500 | 16 | 12.896 | 5.268 | .585 | 22.0 | 3.52 |

This is 819 solves per backend, 189 backend/draw records. All selected widths
agree within combined numerical objective gaps; no unresolved row is dropped.
Final guarded ABI parity and 100-times tightening on the original eight selected
extremes are separate evidence, rather than assuming the initial prototype
measurement represents every later build. Shared-host wall variation is large;
10x wall improvement is not claimed for every regime. Fit, extraction, diagnostics
and q costs are separate. No reference full-4,000 bank was measured, so historical
4.53/1.31-hour forecasts are not presented as an actual full-bank speedup.

The initial final-ABI extraction attempted 4,000 normal500 and heavy500 paths:
normal 112.87 CPU/129.88 wall seconds, no unresolved block; heavy 159.63 CPU/189.63
wall seconds with eight failed populations in seven blocks. Those failures remain
in the immutable first run. Direct exception tracing and independent references
locate an over-wide fixed local probability bracket near u=1-c: shift residual
already passes, but its physical endpoint-error bound does not. ROOT_BRACKET_V2.md
registers adaptive local bracket shrinking, retaining both sign checks and all
original tolerances. Every originally failed population is replayed. Tightening
those particular tails 100 times can still fail a numerical guard; that is
recorded separately and never called a pass. The final full-bank table below
reports the independent corrected-code rerun, not a repaired first archive.

## Direct DP: endpoint selection versus objective error

The exact old release replay reproduces the 0.3768949013 SD endpoint change
bitwise, using the same data, per-draw streams and support/weight arrays.
Coarse/fine banks replay bitwise, and explicit stick/base atom prefix records
agree for draws 0,419,999. Independent normalization avoids creating a different
population by normalizing saved arrays a second time.

The old paired maximum scaled width and price changes are only 2.276e-15 and
2.258e-15. In fixed-law comparisons, 769/12,000 BB endpoint rows and 805/12,000
DP rows change under exact ordering; every changed old support is exactly
feasible. Independent pair-oracle objective differences are zero. Equal or
near-equal lattice widths are ordered differently by affine arithmetic and a
changed support range. That is distinct from content failure, a large width
error or demonstrated population-level truncation instability of the objective.

Exact rational physical-support ordering gives maximum L/U/width/price refinement
change ZERO across 1,000 paired draws and 13,000 rows per bank, passing the
unchanged 1e-6 SD standard on this archive. A separate positive 64-pair/832-row
fixture also gives zero; 32 tiny-weight adversarial cases and portable exact/LP
oracles pass. Old failures are narrowed, not erased. Near ties and nonunique
supports remain scientific information: this evidence does not prove general
argmin continuity, posterior endpoint identification or calibrated DP intervals.
The default historical inference gate is not silently switched to this backend.

## DPM, proper prior and target diagnostics

All new diagnostic fits use the unchanged observations, registered proper priors,
four chains, 1,000 warmup and 1,000 retained per chain, K20/K40 and independent
engineering coordinates. No development/confirmation observation is generated.
The augmented gate requires Rhat<=1.01, bulk AND tail ESS>=400, plus terminal
stick<=.001. It includes global location, occupied components, empty-component
second-moment contribution, maximum occupied variance and empty weight. Labels
and stick size alone cannot certify posterior exploration.

| Fixture | K | Conditional sigma Rhat / bulk ESS | Conditional global Rhat / ESS | Alternative sigma Rhat / ESS | Alternative global Rhat / ESS |
|---|---:|---:|---:|---:|---:|
| normal100 | 20 | 1.149 / 18.5 | 1.617 / 6.7 | 1.150 / 17.5 | 1.182 / 16.1 |
| normal100 | 40 | 1.276 / 10.8 | 1.709 / 6.4 | 1.095 / 30.3 | 1.146 / 24.2 |
| normal500 | 20 | 1.001 / 3724 | 1.026 / 247 | 1.002 / 4046 | 1.020 / 742 |
| normal500 | 40 | 1.001 / 3127 | 1.051 / 122 | 1.000 / 3379 | 1.006 / 823 |
| heavy100 | 20 | 1.167 / 16.6 | 1.402 / 8.7 | 1.199 / 14.1 | 1.441 / 8.0 |
| heavy100 | 40 | 1.080 / 32.9 | 1.321 / 9.9 | 1.047 / 58.2 | 1.124 / 22.3 |
| heavy500 | 20 | 1.004 / 1876 | 1.245 / 12.0 | 1.040 / 78.5 | 1.548 / 7.2 |
| heavy500 | 40 | 1.025 / 190 | 1.840 / 5.8 | 1.074 / 33.6 | 1.331 / 9.6 |

All 16 augmented state/terminal gates FAIL. The one alternative integrates local
means out of the global-location conditional, then redraws every local mean;
COLLAPSED_BLOCK_V1.md proves invariance. Independent K1 conditional/marginal
quadrature checks pass. Some normal500 global-location mixing improves, but
occupancy/CDF/other targets still fail. The original conditional kernel remains
default. Full alternative-cohort targets are NOT RUN because no cohort qualifies;
no further sampler tuning or longer chains are launched to chase success.

Archived full-tail diagnostic banks retain Q99, Q999, remote mass and first
moment at 10, component variance and tail summaries. The original normal500
full functional bank fails even after mathematically constant prices (.4,1)
and zero-eta displacement are explicitly marked ESS N/A with a proof. Its eta0
price has Rhat 1.0417/ESS70.5; eta.1 displacement has Rhat1.0445/ESS62.9.
Full corrected-code functional/tilt/free-width and fixed-action records are
reported below and in CSV, with actual MCSE and chronological chain ordering.
Other empirical constant prices/indicators remain UNRESOLVED, not converged.

Independent 60-digit prior integration agrees with existing SciPy moments;
positive primary E[X^2]=202.3687932 and E[X^4]=1.1836244e17. Stronger values are
22.335637 and 1.0992464e10; weaker values 2.2384437e15 and 1.7815397e77. Primary
prior mass above 10 is .03464, first-moment contribution .76268; above 100 mass
.0004591, first-moment contribution .10318. Stronger tails are smaller but still
substantial. Six variant/domain cells, 48 retained prior populations and full
numerical curves are preserved; eight populations per cell cannot certify
predata plausibility. No outcome chooses the prior, and actual anchors remain
offset0/scale1 in declared units.

The three prespecified n500 posterior sensitivities (positive stronger/weaker,
real stronger) all fail augmented state. Heavy mean is descriptively .71769 versus
.71806 while SD is 1.34049 versus 1.58063, but failed chains prevent a stable
contrast. All three Range joint indicators are empirically1 with MCSE0, an
UNRESOLVED rare-event diagnostic, not certainty. The first weaker extraction
stopped on numerical errors after saving its fit. Read-only recovery preserves
that failure, all three original banks and explicitly missing summaries; no
replacement fit is silently generated. Corrected-code recovery is separately named.

## Closed Bayes action and reproducibility

The 595-candidate observed menu is checked on ordinary and remote-tail n500
samples using BB and direct DP, each with independent 768-draw search and recheck
banks. All 8 banks have exactly equal cached/direct lower and upper q, no
ambiguous event on these fixtures, and all four selected actions agree. These
four cases select a nonfallback action; fallback/abstention branches are covered
by the deterministic original regression tests, not falsely counted as observed
outcomes here. Both constraints use the same draw; DP residual risk remains.

The weighted cache is slower here: BB .286-.293 CPU versus .228-.231 direct;
DP .779-.788 versus .476-.481 direct per full menu. It is an optional reusable
endpoint evaluator, not a measured universal speed improvement. Saved heavy DPM
64-draw lower-q equality is exact and wall .0557 versus .7066 direct, but the bank
fails posterior qualification. No operational-only gate amendment is adopted;
the existing state/target checks and two independent-bank contract remain.
MCMC rechecks are approximate with MCSE, not binomial exact.

Serial job scheduling preserves fit/draw/chain/time IDs independent of chunks,
submission order and emulated worker grouping (1,2,4). Separate chain-coordinate
fits match the four-chain default bitwise. Resume verifies all hashes and
quarantines incomplete blocks; stale/corrupt/missing/duplicate blocks fail;
aggregation never samples, fits or fills holes. Actual multi-process execution,
speedup and worker-memory scaling are NOT RUN without an allocation. Prospective
workers are capped at4 with explicit core/memory authorization, BLAS1.

Debug C++ harness checks pass. ASan+UBSan and UBSan-only builds fail to link the
host's missing runtime targets, so sanitizer execution is NOT RUN. Both failed
build logs remain; this is not a passing sanitizer check or evidence of a detected
kernel defect. Original regression first aborted inside the LP dependency under
the resource ceiling; pinning HiGHS to one thread permits the unchanged scientific
checks to pass. Existing source streams/default parameter arrays remain bitwise
compatible. No system-level package or new heavy dependency was installed.

## Final corrected-code numerical and resource record

| Fixture | Populations | Finite rows + free solves | CPU s | Wall s | Unresolved blocks |
|---|---:|---:|---:|---:|---:|
| normal100 | 256 | 3072 + 256 | 7.475 | 10.273 | 0 |
| normal500 | 4000 | 48000 + 4000 | 111.741 | 151.825 | 0 |
| heavy100 | 256 | 3072 + 256 | 10.485 | 14.521 | 0 |
| heavy500 | 4000 | 48000 + 4000 | 160.848 | 212.718 | 0 |

The two full n500 banks now both pass extraction at the registered 1e-6 SD objective gap and 1e-8 SD feasibility standard: 8,000 populations and 104,000 solves, plus the two n100 numerical-only 256 subsets. These are the SAME saved populations across backend versions, not new scientific samples. Both full n500 posterior-target gates FAIL. Three fixed-action heavy-bank q values are .0005, .14025 and1, with batch MCSE .0003564, .0081721 and0: the middle target exceeds the registered .002 MCSE ceiling and the last is an unresolved empirical constant. Complete tilt/free-width/closed-action diagnostics are retained for both banks.

All 8 original failures pass the registered reference check; 4 of their 100-times tighter calls remain unresolved. No additional kernel or tolerance adjustment follows that finding. The3 sensitivity banks now pass their 64-draw numerical subsets under the correction, but all retain failed state gates.

Cost components and forecasts are in cost_components.csv and cost_estimate.csv. BB/DP exact-rational n500 extraction is measured on64 draws per model/fixture, then explicitly projected to1,000 (DP includes coarse+fine). It is an independent accuracy reference, not a claim that this slow rational backend replaces the historical kernel. DPM full-grid extraction is measured; its operational one-eta+free cost is measured on64 saved draws and extrapolated to4,000 per bank. Operational projections include two independent banks. DPM q wall proxy remains separate because CPU was not recorded for that64-draw q measurement.

The forecasts cover512 functional and 192 operational development datasets per model,3,200/6,400 functional and 9,000/18,000 operational confirmation datasets per model (confirmation n500, as actual pipeline.schedule specifies). Every row is disabled and unqualified for scientific MC quality. Two fixture proxies do not bound six unmeasured functional laws. A full repeat doubles mechanical work; sequential1k/2k/4k/8k retained attempts cost15 extraction units and9.5 fit units if all are rerun, with no guarantee of convergence. The15x table is a transparent mechanical sensitivity, not an upper bound on trustworthy inference. Diagnostics, failed-law retries, unrelated legacy procedures and facility queue delays can add cost. There is NO qualified DPM study cost while the posterior gate fails.

At this reporting cutoff the ledger charges 2056.653 CPU seconds (0.5713 CPU hours), including failed attempts and a conservative 60-second charge for the initial direct test/build. It is therefore an accounted charge, not a falsely exact meter of that first invocation. Maximum sampled process-tree RSS is 330.9 MiB, scratch 160.4 MiB, within 16 CPU hours/2 GiB/8 GiB. The written GO record was made at 307.24 charged CPU seconds, before the two-hour checkpoint. All execution uses one process and BLAS1. Packaging/integration overhead is recorded separately in the final delivery ledger; no CPU or multicore allocation is inferred.

## Verification and release verdict

The original 21 regression tests and 14 population oracle checks pass separately from the new 21 computational tests. The first LP abort, two sanitizer link failures, first sensitivity extraction failure, two weighted-cost serialization failures and the first extreme-tightening replay failure remain in failed-stages.log and raw archives. Unconstrained controls are now explicitly encoded as infinity in JSON; NaN results still require a failure record. Clean integration checks and protected-file verification are recorded in the release receipt.

The engineering-only main release is eligible subject to the final protected-scope and actual integration test gate. Numerical accuracy is supported on the reported fixtures at the registered tolerance, with explicit tighter-tail limitations; posterior validity and scientific gain remain unresolved. No production study, confirmation lock, manuscript rewrite or companion modification is part of this release. Stop at engineering handoff.

Remote-tail first-moment summaries in the earlier exploratory diagnostic banks
use mu minus a partial moment and can lose relative precision for extremely
tiny tails. They are not a certified rare-tail oracle or a passing tail gate.
The stable interval-moment kernels and high-precision prior integrations are
separately checked; failed posterior gates prevent a scientific tail claim.

The earlier exploratory 24-sample K1 SBC record remains historical and narrowly
scoped. New alternative-kernel evidence consists of invariant-transition algebra,
independent K1 integration checks and eight multi-component diagnostic fits;
no new multi-component SBC or calibration panel ran after their state gates
failed. The full-bank `qualified_state_only` column preserves the archived
initial basic-state flag and does not certify the new augmented state gate.
Final candidate parity repeats after validation-only control checks; measured
full-bank timings remain pinned to the recorded v2 source rather than relabeled
as timing a later build. Original operational cost projections retain the direct
q routine: the saved DPM 64-draw wall extrapolation is about 88.3 seconds for
two 4,000-draw menus versus about 7.0 for the optional cache; neither is an actual
qualified 4,000-draw operational run or a measured CPU cost.

Final integration verification: commit `3a3c08d59e345e2c61ac9e47e8f46ca3cb11bf78` passes the 21 new
computational tests, 21 original regression tests and 14 population oracles in a
clean main worktree. `evidence/comp_validation_v1/release_gate.json` records
the PASS engineering release gate; scientific readiness remains false.
The delivered raw archive contains 1713 readback-verified payload files,
126317420 compressed bytes, SHA256 `5ad562fb0c7bd854a8e5be1eb107b65c20f088fe1dde69e6ec367d73e0efefb0`.
The final published containing-commit SHA is verified in the delivery receipt
and final response. No code or numerical controls change after this test.
