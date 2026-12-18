# Post hoc saved-bank and observed-moment investigation

This is a deterministic retrospective extension to the complete-panel review.
No observations, chains, fits, probability gates or policy scores were changed.
It reads all ten posterior-approved n100 failures, plus the first-index approved
success and backup success within each of their five laws when available
(19 cases total). These reference cases are selected for explanation, not
independent validation or a balanced causal comparison.

All ten failures have independent check banks with32000 retained population
draws. The following q is the stored conservative-indicator sample proportion
for the FIRST approved candidate, which is the selected interval. It is not an
independent-binomial probability estimate or a repeated-sampling guarantee.
The posterior population moment ranges are descriptive summaries of saved
dependent draws, with no new coverage or calibration claim.

| Law / replicate | Selected q estimate | Sample SD / true SD | Saved posterior median SD / true SD | Median mu error / true SD |
|---|---:|---:|---:|---:|
| normal / 2 | 0.999812 | 1.0049 | 0.9054 | +0.1074 |
| normal / 13 | 0.999094 | 0.9221 | 0.8334 | +0.0451 |
| heavy / 1 | 0.992750 | 0.5535 | 0.5022 | -0.1331 |
| heavy / 2 | 0.991062 | 0.5459 | 0.5205 | -0.1393 |
| split / 1 | 0.992219 | 0.7839 | 0.6603 | -0.1073 |
| split / 2 | 0.998031 | 0.8612 | 0.6982 | -0.0851 |
| split / 8 | 0.998156 | 0.6148 | 0.5347 | -0.2270 |
| split / 12 | 0.990563 | 0.8830 | 0.7272 | -0.0500 |
| Below / 10 | 0.998719 | 0.9954 | 0.1642 | -0.0695 |
| Mixture / 8 | 0.991094 | 0.6269 | 0.4463 | -0.2021 |

All ten saved posterior SD medians are below the true SD, and below the observed
sample SD. Seven descriptive95% SD ranges exclude truth, and five mean ranges
exclude truth. These are post-selected descriptive counts, not a calibration test.
Some reference successes also substantially underestimate population spread.
Low spread alone therefore does not determine decision success.

The strongest isolated comparison is Below replicate10, case
27601905f976855dae2f. Its sample SD is .9954 of truth, versus saved posterior
median .1642; its posterior mean error is-.0695 true SD while the sample mean
error is+.0063. There is one observed remote-component value. The selected
action has stored joint feasibility .99871875 but actual content .8681000482.
This case motivates investigating how the fixed prior and lognormal mixture
represent an OBSERVED remote observation, separately from the seven samples
with no observed tail. It does not establish that prior shrinkage alone is
the causal explanation or that more mixing can be categorically excluded.

A specific mathematical mechanism to audit is the fixed-global prior's
conditional kernel-location shrinkage. For a SINGLETON positive-domain cluster,
with g=0, kappa=2, anchor1 and offset0, conditional on variance v and log observation
y, its location is N(y/3,v/3). Consequently its conditional posterior predictive
component mean is exp(y/3+2v/3), at most exp(y/3+2/3) because v<=1. This is a
conditional algebraic identity of the existing model, not a new estimator or
a claim that every saved draw has that singleton allocation. The observation
in the case above is28.8263; the singleton bound is5.9721. Other allocations,
weights and residual components also enter the actual population moments.
Inspect those before attributing the full failure to this mechanism. Do not
weaken the prior merely to make these already-seen results pass.

The next read-only dossier should evaluate, on the SAME selected interval, the
draw-wise mass q, retained first moment r, mean mu, SD sigma and
d=(r/q-mu)/sigma, along with relevant allocations and residual contributions.
Keep E[d] distinct from ratios of expectations. Compare successful and failed
cases without dropping backups or treating selected cases as a new validation
sample. Registered population/state checks and cross-bank agreement reduce
some computational concerns but cannot prove model adequacy or exclude every
unvisited posterior mode.

The portable replay script and JSON preserve source/input hashes and all19
case records. Its output matches exactly the original two-step saved-bank and
sample-moment extraction on all case records. This supplemental review is
delivered with the final receipts after the raw archive source commit; all of
its raw inputs are in that verified archive. The complete source/review release
is identified by the final Git commit, separately from archive packaging.

From a checkout of the final release, with the locked environment:

    export PYTHONPATH=/absolute/path/to/checkout
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    python research/bayesian_population/evidence/extended_dpm_v1/delivery/saved_bank_review.py --work /absolute/path/to/extracted/mti-extended-dpm-v1/work --output /fresh/path/review.json

Use a new output path. Scientific scores should match exactly in the same
locked environment; script path-independent source hashes and numerical case
records are the useful checks, not a byte-for-byte CPU-time receipt match.
