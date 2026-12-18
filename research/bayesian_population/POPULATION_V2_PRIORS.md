# Predata priors and interpretation

Primary DP: alpha1, Normal(0,2²) in real measurement units or Lognormal(0,1)
with external positive anchor1. These are proper unit-anchored engineering
priors. No sample center/scale, oracle or hidden multiplier changes them.
Sensitivity is five DISTINCT specs: alpha .25/1/4 at fixed base and alpha1
with real SD1/2/4 or positive logSD .5/1/1.5. No factorial or outcome-selected
primary. At n100 the corresponding base weights are .002494/.009901/.038462;
at n500 .000500/.001996/.007937. Exact posterior linear expectations show
what these weights contribute; nonlinear endpoints/tails need separate checks.

For lognormal anchor1/logSD s, G0(Y^j)=exp(j²s²/2). For a threshold T>0,
G0(Y>T)=Phi(-log(T)/s), and G0[Y^j 1(Y>T)]=exp(j²s²/2)
Phi(js-log(T)/s). These analytic tails matter even if a small predictive bank
misses them. The high-scale logSD1.5 fourth moment is exp18; positivity and
finite moments do not establish plausibility. Proper DP cannot recover a
missing detailed tail from data that contain none. Report all prior variants,
including adverse influence, and keep BB as the data-only reference.

Known unit changes transform the WHOLE base: positive scaling multiplies anchor;
real affine units transform offset and anchor. Positive nonzero offset is
explicitly unsupported by this direct-DP base, not silently fitted from data.
Changing units without transforming a fixed prior is a sensitivity experiment,
not prior invariance. Physical application elicitation remains an owner/coauthor
task; no unavailable external calibration has been invented.

The one new mixture model fixes external global center0 (no global random
location), k0=2, IG shape3/scale.25 on variance[.0009,1], alpha1, K20 then K40
only after state/target gates. This supports component log-SD up to1 and
conditional location SD up to .707. It removes empty-component feedback through
a shared random global location and reduces exponential predictive moments.
It does not guarantee mixing or tail recovery; narrower kernel bounds may
require more components or exclude adequate tail representation. Independent
analytic/predictive audit precedes its four diagnostic fits. No alternate model
is introduced after looking at those fits. Scientific priors remain unelicited.

All numerical prior results, empirical posterior influence and state diagnostics
are in the versioned evidence tables. Proper Bayes, qualified computation and
scientific adoption are separate gates. No pilot result can select a prior for
confirmation without a new independent preregistration.
