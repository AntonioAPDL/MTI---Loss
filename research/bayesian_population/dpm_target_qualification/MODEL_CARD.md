# Analytical A: controlled hierarchical Gaussian/lognormal DP

Version: `target-analytical-A-v1`. Status: mathematical definition and deterministic
kernel engineering. **No production fitter, fitted population or scientifically
qualified model is supplied by this stage.** Old model APIs/defaults are unchanged.

The full hierarchy and normalized likelihood are derived in THEORY.tex §5.
For each domain, g~Normal(0,sg²), G|g~DP(1,Hg), v~IG(3,.25) conditional on
0<v<=vmax, theta|v,g~Normal(g,4v). Real observation y=o+s*z;
positive observation y=o+s*exp(z), z|theta,v~Normal(theta,v).
Real uses sg=2,vmax=4; positive uses sg=1,vmax=.25. Both use o=0,s=1 in
declared synthetic coordinates. Alpha=1 and kappa=.25 are fixed, not fitted.
No positivity floor on v; its zero limit is open and the IG density decays there.

Removing the floor addresses a proved support obstruction. Bounded upper log
variance and Gaussian g control predictive moments; kappa=.25 permits weaker
singleton shrinkage than fixed historical kappa=2. These facts explain the
analytical proposal, but they do not justify particular physical scale values.
For example the singleton posterior center weights the global location .2 and
its observation .8. This is a deterministic conditional identity, not causal
evidence about Below10 or a recommendation to isolate every observed outlier.

Transport a positive affine unit change y'=a+b*y by o'=a+b*o,s'=b*s;
retain the standardized hierarchy. Positive log coordinates do not generally
admit reflection within the same support family. Real-domain reflection also
reflects theta,g,o. No true mean, SD, law label, tail membership or scientific
outcome is used to construct a prior. No empirical-Bayes scale algorithm was
introduced. Actual independent application scale/tail elicitation is absent.

Mathematical support includes arbitrary small positive component variances and
unbounded component locations; all predictive raw moments exist under this
hierarchy. Full unrestricted W2 support/KL support and posterior tail conditions
are **not proved**. Positive known lower endpoint and real full support aid
conditional geometry; they do not ensure unique width optimizers or endpoint
calibration. Model-specific posterior consistency remains open.

The alternative B is only an analytically reviewed normalized bulk/GPD splice.
No threshold, frequency, tail-shape or scale prior can be independently elicited
from the supplied information. A finite remote mode is not regular variation.
B is therefore not advanced. There is no third candidate, broad prior grid,
historical-outcome selection or winner search.

Adoption gate: practical design A is **NOT QUALIFIED (A)** for either domain
because independent plausibility bounds and stochastic prior checks are absent.
Computational population/MTI inference remains **UNRESOLVED (B)**. The author
also explicitly prohibits stochastic qualification in this stage. Neither fact
establishes impossibility of a well-elicited future model.
