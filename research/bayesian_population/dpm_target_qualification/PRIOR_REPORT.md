# Analytical prior assessment

The stage establishes propriety and finite moments for a fully specified
analytical model. It **does not qualify a practical prior**. Independent physical
scale/tail elicitation and acceptable prior predictive ranges are absent, and
the author excluded all new stochastic qualification. Numerical finiteness is
not a plausibility threshold.

| Positive-domain prior, o=0,s=1 | E Y | E Y² | E Y⁴ | Interpretation |
|---|---:|---:|---:|---|
| Historical original, unchanged | 2.32783031 | 202.36879323 | 1.18362442e17 | Gaussian global location and large upper log variance permit enormous predictive fourth moment |
| Historical fixed, unchanged | 1.09895701 | 1.53394356 | 133.69482790 | Several restrictions changed together; smaller moment is not evidence of better calibration |
| Analytical A, new | 2.13423742 | 23.18410807 | 1,950,222.47471 | Smaller upper log variance controls existence, but this remains a broad/heavy predictive prior on its declared scale |

These are **unconditional base predictive** integrals after integrating the
global location. They are not posterior fitted moments, moments of an averaged
empirical law, medians of population moments or application plausibility claims.
The Gaussian global hierarchy itself substantially affects positive predictive
moments. No hyperparameter was changed after inspecting this table.

In the real domain original and A have E Y=0, E Y²=4.62385321,
E Y⁴=65.17431193 to displayed precision; the old positive lower variance cutoff
has negligible mass in these integrals. Fixed has E Y²=.18292683,
E Y⁴=.16463415. Identical displayed moments do not make the old and new priors
identical: allowing variances arbitrarily close to zero changes their support.

Machine-readable evidence contains all six priors' parameters/moments, nine
positive predictive tail-threshold rows with probabilities and first/second raw
contributions, and 24 conditional cluster rows (both domains, g=-1,+1,
observations -2,+2, sizes 1,2,10). Conditional occupied moments integrate the
updated restricted IG variance. A singleton weighs the global center .2,
compared with 2/3 for historical fixed kappa=2; that conditional algebra does
not isolate the cause of the old Below10 failure. Prior versions also differ
in global location and variance support.

Proved distinctions: finite prior predictive moments imply almost-sure
population moments; converse need not hold. The same implication applies to
posterior predictive moments, whose existence is proved for A by integrating
clusters first and bounding the marginal likelihood in g. No posterior moment
consistency or calibrated functional inference follows. A positive fixed lower
component variance prevents W2 density near narrow populations, and in the
positive domain imposes a nonzero minimum squared CV relative to the offset.
Removing that floor addresses this obstruction while introducing an open-zero
variance boundary; its conditional CDF and marginal integrals were checked
independently. Unbounded log-variance IG and log-t alternatives are unsuitable
for claiming finite positive predictive moments without further modification.

No full-hierarchy prior populations were simulated. Prior quantile/range,
random-population functional, residual-moment distribution and Monte Carlo
uncertainty qualification are **NOT RUN, R=0**. The deterministic quadrature
table cannot replace them. Likewise no measured physical plausibility bounds
were invented after seeing old outcomes or these integrals.

Alternative B was reviewed analytically only: normalized bulk/GPD splice,
threshold/tail-mass uncertainty and fourth-moment restrictions. No independent
threshold or tail-frequency evidence supports it. A finite remote mode does
not justify a GPD. It is not advanced. No additional structural proposals or
broad prior grids were searched. A is the sole analytical engineering reference,
with no permission to fit or claim a qualified scientific primary model.
