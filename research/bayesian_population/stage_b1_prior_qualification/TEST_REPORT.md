# B.1 verification scope and limitations

Final distinct suite: **82 PASS = 57 new + 25 applicable historical checks**,
zero failures/errors/skips in that execution. Counts do not sum reruns.
Exact test names, source hashes, interpreter and full log are in the
timestamped verdict and evidence package. Invocation:
the existing venv Python -m
research.bayesian_population.stage_b1_prior_qualification.validate,
with OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=NUMEXPR_NUM_THREADS=1.
Only one numerical worker is used, including the serial child parity fixture.

New fixtures independently check restricted-IG normalization/inverse queries,
Gamma versus variance-coordinate quadrature through eighth moments, physical
density/Jacobians and partial moments, shared-g versus independently averaged
hierarchies, DP moments, seeded prefix continuation/restart/corruption guards,
known suffix residual controls, transformed/reflected mixtures, functional
approximation/refusal, missing/censored summary bounds and exact-rank/binomial
uncertainty. Fixed-input high-precision references and structural identities
are distinguished from ordinary floating solver outputs. The source tests show
the precise coverage; this is not a claim of exhaustive formal verification.

The 25 fresh historical checks are Transport (6), Moments (5), Hierarchy (8),
Residual (3), plus Gamma's registered mass/ratio/quantile probes, six saved
restricted-predictive failure fixtures and independent physical-density
quadrature (3). Frozen arrays are read only; no historical fit is rerun.
The historical complete 130-test suite is inherited, not freshly passed:
sampler/native/bank tests are outside this Python prior-only addition and some
old Operations tests write old status. ASan/UBSan and old worker deployment are
not rerun or claimed. Seven known binary64 extreme-coordinate limitations remain
documented; passing their representability tests does not qualify those queries.

## Attempts and repairs retained

- Initial suite 68 PASS, followed by 72 and two 73 PASS runs as the independent
  eighth-moment, source lock and batched-query checks were completed.
- The first Gamma-coordinate engineering quadrature missed a sharp historical
  positive endpoint layer. Analytic stationary/derivative-scale partitions and
  an independent eighth-moment comparison repaired it before banks. Priors and
  registered tolerances were unchanged; failed engineering log remains.
- The first postprocessing expansion ran 80 tests with one ERROR: a mocked
  record omitted its required residual field. The completed fixture produced
  81 PASS, then the bounded-ratio ambiguity test produced the final 82 PASS.
- Four historical regression attempts created new timestamped diagnostic files
  in the old default root before import-time output routing was noticed.
  The exact new files were relocated into their B.1 attempt directories, with
  before/after SHA receipts. No pre-existing old file was replaced. The B.1
  wrapper now sets fresh MTI_MINIMAX_WORK and MTI_TARGET_WORK before import.
- Initial complete summary refused 48 reversed quantile intervals and two
  unordered bounded ratio intervals; all original records remain. The derived
  49,152-query same-prefix review uses the registered 2e-12 CDF budget and
  reports 0 unresolved inverse queries, maximum residual 2.021e-14. It is
  conditional refined accuracy, not uniform outward arithmetic. Ratio failures
  retain their raw point and full [0,1] uncertainty.

All failures, checks, timing and reporting are charged in usage.jsonl.
The 32 timing populations are separate from N_prior=6,144; deterministic fixed
seed fixtures and replays do not increase that count. Twelve representative
prefix replays match bitwise; every final record/prefix/array hash is verified.

## Mathematical review, not software self-certification

The proof note derives conditional/total DP covariance from finite partitions,
real and positive expected variance, Gamma normalization, residual conditional
Markov/quantile/W2 bounds, conditional functional-value bounds and a stopping-safe
prefix expectation/bias inequality for alpha=1. The latter uses exact residual
power moments and independently checked zeta-series integral bounds. No proof
of candidate-specific posterior Wasserstein consistency or sampler convergence
is supplied. Human mathematical review remains appropriate.

## Document and preservation checks

Both new documents compile in fresh scratch with three passes and fixed
SOURCE_DATE_EPOCH. The final build receipt records exact source/PDF hashes,
page counts, warnings and all-page visual review. Earlier overfull warnings
were corrected only in new documents; earlier build logs are preserved.
All old 696 tracked byte hashes, filesystem/Git modes, protected refs and
companion repositories are verified separately. New B.1 paths alone are
allowlisted. The archive rehash/raw member checks are inherited with explicit
provenance; no 16-GiB archive copy or new full historical run is claimed.
