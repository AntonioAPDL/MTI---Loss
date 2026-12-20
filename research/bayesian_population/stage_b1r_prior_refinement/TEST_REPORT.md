# Verification scope and retained failures

Final current unit/regression suite: **120 distinct passing tests**, comprising
38 B.1R tests and all 82 directly applicable B.1/historical tests; zero failures,
errors or skips in that run. Do not sum reruns. Exact names, source hashes,
versions, commands and logs are in the versioned private tests/ receipts.
Additional checks are reported separately: 18 analytical moment/variance rows
with independent 70-digit oracles, 17 closed-action checks, eight selected bank
cases with multiprecision windows, and the registered fixture panel.

Ordinary numerical agreement uses 1e-8 relative/normalized and 1e-10 absolute
probability criteria. Quantile brackets require signed CDF endpoints and a
2e-12 coordinate criterion; tiny CDF residual alone is insufficient. Width
and price each require a 1e-3 SD interval gap. These are L1 practical checks,
not outward L2 certificates. Tests do not establish prior adequacy or posterior
performance.

## Independent paths

- Primary Gamma-coordinate moments are checked by variance-coordinate
  mpmath quadrature/incomplete Gamma functions at 70 digits. Joint Gaussian
  MGF coefficients check real kernel-product moments independently.
- Conditional probabilities are checked against one-dimensional g integration.
  Population moment variance uses H(h_r²), separately from H(h_2r).
- Scalar mpmath erf/bisection and direct partial moments check selected
  quantile windows. A separate stationary-density search checks every primary
  bank case, alongside the global bounding algorithm.
- Direct 70-digit erfc/closed integrals check population mean/SD, fixed-action
  content and displacement on eight locked bank cases and nine holdout laws.
- Reconstructed independent location streams reproduce all 6,144 original
  first-32 theta arrays bitwise before subtraction; observed centering error
  is quantified separately. Frozen continuation replays compare the entire
  saved prefix and RNG state before extending.
- Pointwise binomial/rank and bounded-fractional uncertainty, missingness,
  scope guards, exhausted budgets and fail-closed decisions have explicit
  fixtures. A failed prerequisite cannot be averaged into readiness.

## Attempts and numerical limits

The first 114-test run had ten errors from two causes: rounded one-component
inverse brackets were clamped to a degenerate mathematical bracket, and a
frozen test helper's default argument retained its old output root. The guard
prevented writes there. Signed local inverse brackets and a process-local
wrapper supplying the fresh regression root fixed these issues without
changing tolerances or historical source. The next 114-test run passed, then
six summary/decision tests expanded the suite to 120. All logs/CPU charges
are retained.

A later delivery regression aborted natively at the historical transport
linear-program oracle before its Python accounting finalizer. The native
HiGHS pool is independent of BLAS/OMP thread variables. The stage-local wrapper
now forwards threads=1 to that one frozen test call and records the bridge
warning; no tolerance, LP objective or historical source is changed. The exact
native resource failure was not diagnosable from its minimal stderr. The
interrupted log is retained and 120 CPU-seconds are conservatively charged for
the unmetered attempt. Future test-process core dumps are disabled locally.

The c=.45 near-tie holdout remains **UNRESOLVED** for global width/price.
Its candidate and multiprecision evaluations agree, but the global interval
cannot close under the registered CDF budget and reaches binary64 cell
exhaustion. The fixture was not used to retune heuristics or tolerances.
Other eta>0 holdouts pass; eta=0 passes only its expected deferral behavior,
and the eta=0 functional target itself remains unresolved. Uniform ties have
an analytical set-valued fixture; discrete atoms are refused by the continuous
solver. Seven inherited extreme-coordinate representability limitations are
retained through the historical tests, not relabelled successful inversions.

The initial additional centering replay was a precommit engineering trial;
its receipt is preserved. Final evidence was rerun from committed source.
No independent prior population or posterior fit was generated in any check.

## Regression routing and optional scope

Old B.1 DATA/OUT and its captured default root are redirected only inside the
test process to a fresh B.1R attempt. The frozen path guards and expectations
remain active. Minimax/target test environment variables are set before module
import. The old research roots and source bytes/modes remain unchanged.

No new native code was introduced, so C++/ASan/UBSan and parallel scaling are
NOT RUN. The unrelated complete historical 130-test sampler/native suite is
inherited, not freshly passed. Only the applicable 82 checks are rerun here.
Document builds/logs, all-page visual checks, deterministic rebuilds, protected
file/mode checks and archive/Git recovery each have their own delivery receipt.
