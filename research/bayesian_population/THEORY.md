# Population interval geometry and numerical consequences

Computational validation v1, 17 December 2026. These are conditional properties
of a population law, not finite-sample coverage or posterior calibration claims.
The manuscript, its attribution and its independent proof-review caveats remain
unchanged. Classical shape results are not claimed as new.

## Continuous exact-content reduction

Assume an absolutely continuous F with continuous positive density on the
interior (a,b) of connected support, finite mean and positive finite variance.
Let Q be its continuous strictly increasing inverse, extended by one-sided
limits. Fix 0<c<1. Write H(u)=integral_0^u Q(v)dv,
M(u)=(H(u+c)-H(u))/c, d(u)=M(u)-mu, t(u)=d(u)/sigma and
w(u)=Q(u+c)-Q(u), for 0<=u<=1-c. Infinite endpoint widths are extended objectives.

For any interval of mass p>=c, use its quantile coordinates [v,v+p]. The mean
of its first length-c slice is at most the mean of the whole block: the
remaining upper values have at least that mean. Applying the reverse argument
to its final length-c slice gives the opposite inequality. Sliding slice means
are continuous by integrability of Q. The intermediate value theorem therefore
finds a contained exact-c subinterval with the same mean and weakly smaller
physical width. Hence exact-c windows suffice for the continuous closed >=c
target. This argument does not identify fractional and closed targets for atoms;
gaps also require separate treatment of inverse discontinuities.

M is continuous on the closed start interval, strictly increasing, and in its
interior M'=w/c>0. The first slice mean is strictly below mu and the last is
strictly above it (nondegeneracy and positive density). Zero shift has a unique
interior root and finite width. Every allowable displacement band cuts out a
closed start interval, obtainable by monotone inversion, with natural limits
when a threshold is unattainable. The extended width is lower semicontinuous;
compactness and the finite zero-shift incumbent give an attained finite minimum.
Eta=0 is a singleton feasible start; infinity is the whole domain, not a finite
parameter at which to differentiate.

Where differentiable, Q'=1/f(Q), so w'=1/f(U)-1/f(L), with sign f(L)-f(U).
Along the window curve, dw/dt=c*sigma*(log w)' and dw/dd=c*(log w)'.
For specified d0, Newton gives u_new=u-c*(d(u)-d0)/w(u). Physical brackets,
finite objectives and a bisection fallback are necessary. In L=x coordinates,
U=Q(F(x)+c), dw/dx=f(x)/f(U)-1 and dd/dx=f(x)*(U-x)/c. This alternative is
analytically valid but is not automatically more stable in extreme tails.

At a differentiable interior constrained minimizer, stationarity is
w'+(lambda_plus-lambda_minus)*w/c=0, with nonnegative multipliers and
complementary slackness for d-allow<=0 and -d-allow<=0. Natural start endpoints
add normal-cone terms. At zero allowance the equality formulation is appropriate.
KKT is a local necessary condition, not a global-search certificate.

## Width shape and clipping

Suppose f is nondecreasing to a mode and nonincreasing thereafter. If both
window endpoints are left of the mode then w'<=0; on the right w'>=0. While
straddling, f(L) increases weakly and f(U) decreases weakly, so their difference
can cross zero only from negative to positive. Combining the regions proves
w is quasiconvex: nonincreasing then nondecreasing, with an interval of minima.
Strict monotonicity on either side gives strict signs outside the unique
crossing and a unique minimum; a boundary mode gives a one-sided minimum.
An interior unconstrained optimum has equal endpoint densities. Boundary
optima need not. A uniform law has constant width and nonunique optima.

Since t is strictly increasing, the same shape holds in attainable tilt.
For a unique unconstrained t0, t_eta=clip(t0,-eta,eta) is optimal, and the
critical allowance is abs(t0). Price is strictly positive below that value and
zero at and above it. Under weak quasiconvexity, clipping any chosen minimum
gives one optimum but not the entire optimizer set. Unknown or separated
basins do not justify clipping. The decreasing-density example
Q(u)=2u+u^2/2-u^3/6 has Q'>0 increasing and w''=-c: unimodality of width does
not imply convexity of width in start probability. A single c does not imply
density unimodality. Conversely, if w_c is quasiconvex for a sequence c->0,
then w_c/c->Q' pointwise on the interior. Quasiconvex inequalities survive
pointwise limits; reciprocal positive Q' is quasiconcave. Thus f(Q(u)) and,
by increasing coordinate change, f(x) are quasiconcave, hence unimodal on the
connected support. The limit hypotheses, rather than a finite grid, are essential.

If a posterior is supported on such strictly unimodal laws, clipping pushes its
t0 distribution onto atoms at -eta and +eta: probabilities Pr(t0<=-eta) and
Pr(t0>=eta), including equality, for eta>0. Eta=0 is a single degenerate value.
Pr(price=0)=Pr(abs(t0)<=eta). These assertions are conditional on the support
restriction and uniqueness; general DPM draws do not inherit it. None concerns
unimodality or convexity of the posterior joint action probability q.

## Log-concavity and stronger conclusions

For a nonatomic law with strictly increasing CDF on connected support,
log-concavity is equivalent to concavity of h(u)=f(Q(u))>0. The published
Saumard--Wellner review states this as Proposition 2.21(c), not the author's
requested Proposition 2.22 (which is a Gaussian example in that version):
https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/ ; DOI 10.1214/14-SS107.
It attributes the characterization to Bobkov (1996). Only this characterization
is imported here; the consequences below follow by calculation.

Since log h is concave, q=1/h is log-convex. For u_lambda=lambda*u1+(1-lambda)*u2,
pointwise log-convexity bounds q(u_lambda+r) by q(u1+r)^lambda*q(u2+r)^(1-lambda).
Integration and Holder's inequality show w(u_lambda)<=w(u1)^lambda*w(u2)^(1-lambda).
Thus log w and w are convex. Since dw/dt=c*sigma*(log w)' and t increases,
width is convex in tilt. When second derivatives exist,
d2w/dt2=c^2*sigma^2*(log w)''/w>=0. Sufficient smooth strict conditions are
f>0,C2 and (log f)''<0 throughout the support; then h''<0, -log h strictly
convex and the preceding integral inequality is strict. Strict versions do
not follow merely from weak log-concavity (uniform counterexample).

The value min_{abs(t)<=eta} width(t) is convex in finite eta>=0: interpolate
any two feasible minimizers and their bounds, apply width convexity, then take
the infimum. It is nonincreasing by inclusion and becomes constant at the
critical allowance. Subtracting its unconstrained minimum preserves convexity.
On an active smooth branch, derivative in eta is sign(t0)*c*sigma*(log w)' at
t_eta. An interior transition may have zero derivative; a boundary transition
can kink. A lognormal may be strictly unimodal without log-concavity of its
measurement density; log-scale log-concavity alone does not justify this
measurement-width convexity conclusion.

## Proven mixture dispatch and numerical bounds

For a Gaussian mixture with EXACTLY equal within-component variance s^2,
(log f)''=-1/s^2+Var_r(m_k)/s^4, where r are the responsibilities. The bounded
range variance inequality gives Var_r(m_k)<=diameter(m)^2/4. Diameter<2s
therefore suffices for strict log-concavity; equality is deliberately not a
strict certificate. Exact common centers with arbitrary positive variances
imply strict real-scale unimodality, as every component derivative has the
sign of center-x. A single Gaussian is covered. Zero weights may be removed
exactly; tiny positive weights may not be discarded or variances declared equal
by tolerance. Unknown mixtures use general search.

For X=offset+scale*exp(Z), physical log density in z is log g(z)-z-log scale.
Strict log-concavity of g makes this strictly concave in z; its derivative has
one crossing, giving strict unimodality in X. This certifies a single lognormal
or a common-log-variance mixture satisfying the same diameter bound. Equal
log centers with arbitrary variances alone are NOT certified. Every individual
Gaussian/lognormal derivative changes sign at its physical mode, so any
stationary point of the positive mixture lies within the component-mode hull.
That localization is not uniqueness or a stationary-root count certificate.

For a start cell [a,b], monotonicity gives w(u)>=max(0,Q(a+c)-Q(b)). Conservative
lower/upper quantile brackets give the corresponding lower bound. Component
densities are unimodal, so interval minima are attained at endpoints and maxima
at an endpoint or the mode. Positive weighted sums of these component extrema
enclose mixture density. If fL_min>fU_max, w is increasing throughout the cell;
if fL_max<fU_min it is decreasing. Otherwise, positive density bounds enclose
w' in [1/fU_max-1/fL_min,1/fU_min-1/fL_max]. Integrating from either endpoint
gives additional lower bounds w(a)+min(0,lo*(b-a)) and
w(b)-max(0,hi*(b-a)). The maximum of valid lower bounds is valid. Zero lower
density, tails, overlapping bounds and underflow disable derivative division,
not general search. Finite density samples alone are never certificates.

Each eta needs its own feasible start interval and lower bounds; a cell pruned
for one allowance cannot be pruned for another. Per-draw immutable caches reuse
exact probability bit keys across separate per-eta searches; this simple shared
cache retains the global argument without a complicated union search. Width-only
nodes need no partial moments. Moments locate feasible boundaries and audit final
answers. All implemented brackets/enclosures are floating-point numerical guards,
not outward-rounded interval arithmetic; the status is a numerical objective gap,
independently tightened in tests. Near-ties and ill conditioning remain explicit.

## Discrete law and separate closed action

For sorted distinct atoms use exactly normalized input floating masses, exact
cumulative sums and centered first moments. Candidate breakpoints are {P_i} and
{P_i-c} on [0,1-c]. On an open cell tight support is constant, M affine with
slope width/c. Evaluate breakpoint tight supports separately: zero assigned
boundary mass is excluded, even if neighboring open cells include the atom.
Intersection only at an excluded endpoint does not make an open cell feasible.
An exhaustive sweep of cells and points is therefore exact for a finite-law
fractional target. Rational arithmetic provides an independent oracle; finite
long-double arithmetic alone cannot decide arbitrary degeneracy. Preserve exact
support IDs, all tied supports/attainable tilt ranges and closed-hull statistics.
Small missing DP moments do not prove continuity of argmin under refinement.

For fixed closed actions, include lower endpoint mass through F(L-) and H(L-).
Joint success is a same-draw intersection, never a product of marginals. Caching
these endpoint quantities does not require optimizing a window. Fixed-action
DP residual bounds and mixing/MC error remain separate. Under a correctly
specified ordinary Bayesian model, exact conditional assurance implies a
model-averaged assurance among selected reports by iterated expectation; fallback,
approximate q and model misspecification require qualifications. This is not a
uniform fixed-F or distribution-free guarantee. The historical operational
validation gate is not relaxed in this amendment.

Literature context retained: Rubin (1981) BB; Ferguson (1973) DP; Fong et al.
(2019) posterior DP decomposition/truncation; Bissiri et al. (2016) and Lyddon
et al. (2019) distinguish loss updates and regular functional asymptotics;
Escobar--West and Ishwaran--James motivate blocked computation. Exact sources
and scope limits remain in evidence/related_methods.csv. The targeted additional
search located classical shortest-interval/equal-density treatments, not a
priority proof for a novel MTI shape theorem. The equal-density stationarity
is derived above; no new shortest-interval or BNP priority claim is made.
The separate main-paper source retains its verified residual-product attribution.

## Universal inactive allowances and defined constants

For any retained fraction a(Y) in [0,1] with mean p, the centered covariance
identity p*delta=E[(Y-mu)(a-p)] and Cauchy--Schwarz give
p^2*delta^2<=sigma^2*Var(a)<=sigma^2*p*(1-p). This covers both fractional
retention and closed indicators. Hence abs(delta)/sigma<=sqrt((1-p)/p), and
eta^2*c>=1-c makes the mean restriction redundant for all content-feasible
selections. Price is then identically zero, regardless of density shape. At
zero allowance, the target displacement and standardized tilt are identically
zero by definition. Those constants have no Rhat/ESS, but numerical residuals
must still pass. DETERMINISTIC_TARGETS_V1.md records the explicit diagnostic
exception; empirical constants at smaller eta and fixed-action rare indicators
remain unresolved. No finite-sample protection follows merely from this bound.

Attribution: the protected main paper already states this covariance bound and
the sufficient zero-price threshold in `paper/manuscript.tex`, equation `eq:cs`
(lines 138–142 at the preserved checkpoint), and `paper/supp-rank.tex`
(lines 14–17). This amendment extends the same argument to fractional retention
and uses the established result to label diagnostic constants. It does not
introduce a new MTI theorem or change the manuscript.
