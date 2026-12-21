# Estimator-specific conditional inference

The frozen target, invariance proof, physical likelihood, variance support and
independent oracles are inherited verbatim from B2 MODEL_AND_THEORY.md. The
prior is unchanged: alpha1,a3,b.25,kappa.25; real sg2/vmax4, positive sg1/vmax.25,
o0/s1. Normalized cluster denominator is b_m**a_m. No second sampler.

Given partition, actual g and occupied variances v_j, theta_j has Gaussian
mean (kappa*g+n_j*zbar_j)/(kappa+n_j) and variance v_j/(kappa+n_j).
For linear observation-population targets, convolving that Gaussian with the
Gaussian observation kernel replaces theta by its conditional mean and kernel
variance by v_j*(1+1/(kappa+n_j)). Thus conditional occupied contributions to
mu,M2,tail mass/M1/M2,content,A are computed analytically, with existing same-g
H_g contribution and weights n_j/(n+alpha). This is an expectation estimator,
not a functional posterior draw. Independent physical integrals verify it.
No data-conditioned independence between g and shape is assumed. Further
integration over v is not implemented: the inexpensive conditional-theta
extension suffices to test the specific bottleneck without a second engine.

Inner theorem: conditional on the complete outer states S_1,...,S_N and any
occupied atoms shared by a group, write U_ij=r(S_i)+epsilon_ij. Conditional
errors have mean0, independent groups and iid replicates within each group.
Then E[epsilon_ij epsilon_kl|S]=0 unless (i,j)=(k,l). Conditional variance of
the mean is sum_i v(S_i)/(N^2*m); total variance is Var(mean r(S_i)) plus its
expectation. Under stationarity E v(S_i)=B this gives exactly
Var(mean r)+B/(N*m). Finite variance and these independence assumptions are
needed. A Markov CLT with finite long-run variance A gives approximately
(A+B/m)/N; it is not guaranteed for arbitrary chains. Nonstationary warmup
does not acquire the stationary formula by assertion.

At cost C=N(c0+m*c1), the variance proxy is
(A+B/m)*(c0+m*c1)/C. Differentiation gives m*=sqrt(B*c0/(A*c1)), for positive
A,B,c0,c1; clip at1 and nearby integers. A=0 favors more conditional replication
only within finite cost/outer-exploration needs; B=0 favors m1. Uncertain pilot
A/B and multiple targets make this a guide, not a proven run-time optimum.
The old B2 raw/RB MCSE projection is illustrative engineering only. B2's old
gate remains UNRESOLVED; fresh IDs and locked estimand criteria follow profiling.

Our inner groups hold regenerated occupied theta/v fixed and draw four new
Dirichlet/residual populations from independent streams. The primary linear
RB additionally integrates theta conditional on v. Its conditioning differs
from the shared-atom r(S): do not identify their variance A without accounting
for the removed theta noise. Raw/RB_atoms paired means isolate the inner
component; RB versus RB_atoms shows additional theta integration descriptively.
All group means and CDF/event indicators are diagnosed across outer states,
never by flattening N*m into independent observations or outer ESS. Marginal
quantiles use all equally weighted inner draws, with grouped-indicator MCSE
and value bands at CDF level +/-2MCSE. These are practical MC diagnostics, not
exact frequentist intervals near jumps. SBC uses only designated first-inner
genuine joint populations, with numerical rank sets and fresh tie RNG.

Numerical risk is newly allocated over40 million potential full-population
outputs (qualification/science/oracle/truth/software/profiling), orders1/2 and
K64/K128, total .001. Output-count bound exceeds the explicit maximal design
and does not reuse historical risk. Residual mass is retained, not normalized
away. Signed moments and positive ratios propagate residual plus declared
ordinary floating margins; conditional L1 checks are not outward L2 proofs.
Constant events and missing chains cannot supply a convergence pass. q is
separately qualified for approvals; it does not block unrelated rank targets
when predeclared as optional. SD and D are computed on each same joint F;
posterior expectation of SD is not predictive SD or sqrt(E M2-(E mu)^2).

All fixed integer prior moments exist because variance is bounded and g/atoms
are Gaussian, but that does not imply practical tail adequacy. The frozen
model cannot exactly represent a law with infinite fourth moment and finite
second moment. There is no new W2 consistency theorem, no application prior
justification and no superiority claim. Singleton conditional location retains
.8 of its deviation from g, a conditional identity rather than a causal
explanation of any scientific outcome.
