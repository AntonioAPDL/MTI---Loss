# Stage B.2R verification and retained attempts

The passing release version has 99 distinct tests, zero
failures/errors/skips: new estimator/grouping/RNG/rank/truth/gate/resource tests
plus65 applicable unchanged B2 checks (36 posterior tests, one independent
predictive oracle,9 delivery/generator tests and19 relevant historical regressions).
Any later completion-interface test is additional software scope, not a dataset.

The first94-test run passed. The next97-test attempt had one reused temporary
directory fixture error; all96 other tests passed and no stochastic fit had
started. The path is now unique per attempt. Its failure receipt/log/CPU remain.
The final97-test pre-holdout run passed at actual sampling source 1707e9dcc3ba8028cf7eceaf04508cfc42a2a547.
After execution, two additional software checks verify read-only completed-stage
execution and exact new-emission identity in serial versus separate processes.
The completion interface and unknown-phase rejection were tightened without
changing any prior, transition, estimator, precision threshold or fit outcome.
The current99-test release has34 new and65 inherited distinct checks. Actual
sampling remains at the original registered source, not the later delivery tip.
The actual45-column R diagnostic/input-reconstruction smoke check also passed.
Public delivery tests on the actual integrated candidate are recorded externally;
do not sum reruns as independent tests or scientific replicates.

New checks independently integrate real/lognormal physical densities for
theta-conditioned RB and verify conditional theta simulation, nested variance
with known stationary AR correlation and heteroskedastic emission, constant
conditional means, false flattening of group ESS and indicator-of-mean mistakes.
Output schedules leave outer RNG unchanged; first full draw is invariant under
inner count; inner streams differ. Checkpoint continuation and orphan recovery
are bitwise tested. Truth/oracle metadata leakage, missing chains, unknown phase,
stale evidence, PID reuse and exhausted64h budget fail closed. Constant q/CDF
cannot receive a fabricated convergence pass; RB is never used as a marginal
draw. Finite-rank jitter, ties, rank intervals and worst-case KS bounds are
checked independently. Truth actions/moments, residual accounting, stable bin
scores and atomic outputs are verified. Actual old APIs/source remain unchanged.

Legacy test writes are routed solely to new B2R software roots. The one old
mocked exhausted-budget test reads its original authorization read-only; actual
execution is charged to B2R64h. No inherited allocation is claimed. The old B2
ledger and971 protected paths are rechecked. Source/seed/data/chunk/replay
records separate generated science from fixed software fixtures.

SBC power uses2048 experiments per gross alternative, finite33-rank randomized
reference and alpha .003125. Complete-data powers .8452/.9629/1/1 pass .8;
unknown1/2 fail minimum power and were prospectively rejected before holdout.
The known wrong prior-only conjugate-normal software algorithm is detected by
a data-dependent score. It is not scientific own-model DPM calibration.

No native port was introduced; new C++/sanitizers and a broad unrelated old
suite are NOT RUN, not claimed passes. Ordinary numerical/oracle results are
conditional L1 working checks, not outward L2 certificates or proof of global
MCMC exploration. Source/PDF readback, full-page inspection, archive/Git restores,
bitwise document rebuild and actual remote/zero-worker acceptance have separate
delivery receipts. All scientific failed/unresolved/unrun cases stay in denominators.
