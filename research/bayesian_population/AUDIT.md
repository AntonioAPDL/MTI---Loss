# Source and mathematical audit

The live baseline includes the completed manuscript revision and two later
Overleaf commits. The only later frozen-tree difference is build.sh's file
mode; its bytes still match frozen.sha. The extension preserves that baseline.
The prior proof review remains internal; none of the new population algorithms
depends on treating the contact theorem as externally established.

Pinned reference source and byte hashes are in provenance.json. The MIT
reference is read-only. Its application/R/rqr_dpm_fit.R has a real Gaussian
response likelihood and a blocked truncated-stick sampler, fixed alpha by
default, and separate deterministic ECM. Normal-Gamma component updates and
Beta(1+n_j,alpha+sum later n) stick conditionals are the algorithmic reference.
The default m0 is the sample mean and b0 the sample variance, so those defaults
are empirical Bayes. Their unbounded IG log variance would not supply finite
lognormal prior predictive exponential moments. We do not inherit them.
The original quantile code clips probabilities and locally refines a grid;
neither behavior supplies the required global MTI optimization. Its short
18-iteration/two-draw content-only tests are wiring checks, not convergence or
joint retained-mean validation. The content-only hybrid uses a separate scan
guard; it does not validate the new functional. Compatibility exports remain
unchanged, and no old package namespace is built or modified.

The successor is a NumPy/SciPy/C++ research harness. The new posterior code is
Python to share analytic mixture arrays, fixed-unit transformations and vector
quantiles without repeated R crossings or a new package. R's installed
posterior package is called once per diagnostic array for independently
maintained rank split Rhat and bulk/tail ESS. This choice avoids installing or
altering the legacy package. No MAP or ECM mode is substituted for a posterior
draw. Existing R package checks are not claimed for this Python extension.

For component variance v, prior m|v,g ~ N(g,v/k0), v ~ IG(a0,b0) restricted to
[vmin,vmax]. Given n_j allocated observations, let k=k0+n_j, xbar their mean
and S their centered sum of squares. Then

    mbar=(k0*g+n_j*xbar)/k
    a=a0+n_j/2
    b=b0+S/2+k0*n_j*(xbar-g)^2/(2*k).

Draw v from IG(a,b) on the SAME bounds, then m|v ~ N(mbar,v/k). Integrating
the Gaussian location yields that IG shape; updating v conditional on an old
m would instead require a different conditional. The prior truncation
normalizer is constant in g. With g~N(g0,s0²), its full conditional precision
is s0^-2+k0*sum(1/v_j), canonical mean g0/s0²+k0*sum(m_j/v_j).
Alpha is fixed, so no omitted hyperparameter-normalizer correction arises.
Precision inversion uses Gamma CDF/SF where representable and an independent
log-concave tail rejection construction when those probabilities underflow.
Finite last-stick closure remains an approximation to an infinite DPM.

For positive data X=anchor*exp(Z), log likelihood includes the Jacobian
1/X when reporting density; this factor is constant in mixture parameters
for a fixed observation. Conditional normal allocations are therefore valid.
Prior predictive jth raw moment is

    anchor^j exp(j*g0+j²*s0²/2)
      * E_v exp{j²*v*(1+1/k0)/2}.

It is finite for j=1,2,4 under bounded v. Finiteness alone does not make a
prior scientifically reasonable: analytic moments and simulated tail summaries
must both be reported, including sensitivity to the declared location/variance
span. Real-valued prior moments follow by conditioning a normal on v. External
anchors are fixed before data; a correct prior transformation is distinct from
robustness to a hidden random multiplier. No oracle scale reaches a fitter.

The proper direct DP uses posterior decomposition Dir(kappa,1,...,1), with an
independent prior-DP remainder. Conditional omitted mass r has expected omitted
absolute first and second moments r E|Y| and r E Y². Two Markov bounds allocate
half the configured per-draw numerical risk to each moment. Closed-action
feasibility carries conservative mass/moment brackets and an unresolved flag;
discarded mass is not called exact or placed at an arbitrary atom. The sum of
these risks is reported for a check bank. Fractional optimizers of normalized
retained atoms still require refinement studies before inferential acceptance.

The fixed-shift score gradients are c-p and pm-c(mu+delta). Along a continuous
quantile slice M'(u)=[Q(u+c)-Q(u)]/c>0. Neither implies a unimodal width curve.
The global search brackets feasible starts and compares all remaining cells
using w(u)>=max(0,Q(a+c)-Q(b)). Numerical inversions mean the reported gap is
numerical, not a formal interval-arithmetic certificate. Unresolved caps cannot
be silently passed. The discrete wrapper reuses frozen C++ after affine
preconditioning and snaps endpoint returns to ORIGINAL atom bit patterns;
otherwise closed mass can change by a whole boundary atom after one-ulp error.
The independently enumerated LP test exposed and corrected this wrapper issue.

Stage10/15 numerical claims supplied in the author brief are historical
context only. Stage15_Report.pdf was not found in the supplied inputs, inspected
scratch or reference source listings; its stated figures have not been
independently reverified here. No old study is rerun or pooled. Current frozen
results and the Stage17 crosswalk remain the record for those studies.
