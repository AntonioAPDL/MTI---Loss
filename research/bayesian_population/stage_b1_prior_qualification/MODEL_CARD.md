# Frozen population priors and estimands

Design A (`target-analytical-A-v1`) is the sole analytical candidate. No
parameters were estimated, changed or screened in B.1. Original and fixed are
descriptive historical references, not replacement candidates. Exact definitions
come from the protected `dpm_target_qualification/model.py`, `engines.py` and
`extended_dpm/core.py`, with import SHA locks at registration.

| Prior | Domain | Shared g SD | kappa | IG shape/rate | v support | alpha |
|---|---|---:|---:|---|---|---:|
| A | real | 2 | .25 | 3 / .25 | (0,4] | 1 |
| A | positive | 1 | .25 | 3 / .25 | (0,.25] | 1 |
| Original | real | 2 | .25 | 3 / .25 | [.0009,4] | 1 |
| Original | positive | 1 | .25 | 3 / .25 | [.0009,1] | 1 |
| Fixed | both | 0 | 2 | 3 / .25 | [.0009,1] | 1 |

All global centers are zero. Given each population's single g, variance atoms
are restricted inverse gamma, theta|v,g is Normal(g,v/kappa), and the atom
measure is DP(alpha,H_g). Z|theta,v is Normal(theta,v). Real Y=o+s Z;
positive Y=o+s exp(Z). Here o=0,s=1 are declared generic coordinates.
The DP is over component parameters; the observation population is continuous.
Redrawing g for every atom is a different and incorrect implementation.

The Gaussian global hierarchy and bounded component variance give finite
predictive moments of every positive integer order, hence corresponding random
population moments almost surely. This is not a physical tail constraint,
posterior support/consistency theorem or proof of adequate prior uncertainty.
In particular, positive A's predictive fourth moment is about 1.95 million in
these coordinates. The original reference is much more extreme; fixed changes
several features together. Neither comparison chooses a winner.

Predictive Var(Y), Var_prior(mu_F), E_prior(sigma_F^2), distributions of
mu_F/sigma_F/CV_F, and prior quantiles of Y are separate objects. Tail mass is
different from its signed/absolute first moment and centered variance share.
The prior expectation of absence in n observations is E[(1-p_F)^n], not
(1-E p_F)^n. No samples or empirical fits are necessary for that calculation.
Effective DP components, if reported, are not posterior clusters.

Primary functional: c=.90, eta=.10; free/constrained width and paired price
refer to the same continuous prior F. Prefix normalization is explicit and its
residual is retained. Global quantile-cell lower bounds, strict feasibility and
residual moment diagnostics accompany approximations. Point floating kernels
do not constitute outward interval certificates. Selected endpoints need
additional isolation; exact contact/zero-price targets remain ambiguous.

Positive affine unit changes transport both o and s while retaining the joint
standardized law. Real reflection transforms g/theta/o and signed displacement;
positive reflection generally is outside the family. There is no sample-based
centering/scaling, new prior on tilt, calibration rule or BB/DP/DPM default.

Application qualification is NOT ESTABLISHED for both domains: external scale,
rare-frequency/separation and acceptable predictive-range probabilities are
missing. See ELICITATION.md. The population generator is opt-in prior-only;
there is no Design-A posterior sampler or adopted production model.
