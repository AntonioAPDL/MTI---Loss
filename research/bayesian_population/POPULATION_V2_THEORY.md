# Direct-DP interval inference and fixed-action probability

The estimand is unchanged: fractional exact-c quantile slices for discrete
population draws; closed observed intervals are a separate decision target.
Stage16 and its manuscript remain unchanged. This note derives the v2 algorithms;
it does not claim priority for DP conjugacy, neutrality, covariance inequalities,
shortest intervals or confidence bounds. See THEORY.md for continuous hypotheses.

## Exact finite-input computation

Read each stored binary64 support and positive weight as a dyadic rational. Choose
common powers of two Xs,Ws with x_i=X_i/Xs and w_i=W_i/Ws. Normalize by S=sum W_i
EXACTLY, not by a rounded floating sum. For c=C/D let T=S D and h=C S. The raw
start s=u T ranges from0 to T-h. Prefix masses P_i=D sum_{j<=i} W_j and centered
moments H_i=D sum W_j Z_j, Z_i=X_i-X_0, define integrated raw quantile A(s).
At integer breakpoints P_i and P_i-h the integrated moment is integer. Their
ordered merge partitions all starts, with no epsilon or small-mass deletion.
Natural endpoints0,T-h are members. On each open cell tight supports are fixed:
lower uses right search at its left endpoint, upper left search at its right
endpoint+h. Breakpoints have their OWN tight hull excluding zero allocation.

Write M=sum W_i Z_i, M2=sum W_i Z_i², V=S M2-M²>0 and
N(s)=S[A(s+h)-A(s)]-h M. Then displacement=N/(h S Xs),
sigma²=V/(S² Xs²). N is affine on each cell with nonnegative slope, strictly
positive unless its support is a single atom. For eta=E/F, standardized feasibility
is N² F²<=E² h² V. Absolute allowance epsilon=E/F instead has right side
E²(h S Xs)². These are arbitrary precision INTEGER comparisons at cell endpoints.
Zero allowance, zero displacement, subnormal positive weights and exact physical
width ties require no floating tolerance. Overflow cannot occur in Python ints;
large bitlength consumes resource budget and is recorded, never silently cast.

A point is feasible by <=. A flat open cell is feasible by <=. A cell crossing
zero strictly is feasible. Otherwise its minimal absolute displacement is an
unattained endpoint infimum and requires STRICT < unless the allowance is free.
This proves the enumeration covers all feasible starts and excludes spurious
boundary supports. Sort by integer physical width, atom IDs, start and point/open
flag as the preserved rational implementation. Keep ALL feasible equal-width
support cells, their rational original start bounds, unrestricted displacement
bounds and squared allowance intersection. These constraints exactly specify the
attainable union, including open/closed boundaries; they are not a convex-hull
summary that fills gaps. A selected representative follows the rational policy:
point, zero-crossing root, flat midpoint or successive exact midpoints approaching
the feasible edge. A finite positive slack reaches feasibility; a4096 step guard
can return unresolved rather than fabricate a representative. Prefix moment
reconstruction and tight-support assertion replace O(n) assigned-mass vectors.
Closed mass/mean include FULL boundary atoms and are reported separately.

Construction is O(n log n) from physical-width sorting after O(n) breakpoint
merge (searches O(log n)); E scans O(n E). Rational arithmetic remains an
independent implementation. The exhaustive support-pair oracle instead checks
interior capacity and positive endpoint allocations, including open extrema.
Native compilation/filtering is unnecessary unless actual matched timing warrants
its extra maintenance. Exactness is conditional on the FINITE stored law and c,
not an infinite-DP posterior, decimal ideal or optimizer continuity theorem.

## Proper DP, Bayesian bootstrap and coupling

For a finite partition, prior cell probabilities are Dirichlet(alpha G0(A_j)).
Multiplying by multinomial likelihood adds observed counts, giving posterior
DP(A,H), A=n+alpha, A H=alpha G0+sum delta_x. Refining partitions yields the
random-measure posterior. Repeated observations aggregate their counts, rather
than inventing independent distinct values. The population draw is discrete a.s.;
it is not a density estimate or literally a continuous-data likelihood model.

Independent Gamma(alpha,1), Gamma(1,1),...,Gamma(1,1), normalized jointly,
give Dir(alpha,1,...,1). Gamma aggregation/neutrality makes the base coefficient
V0~Beta(alpha,n) independent of the observed normalized weights W~Dir(1,...,1).
The normalized remaining prior measure G~DP(alpha,G0) is independent. Therefore
F=(1-V0)sum W_i delta_xi+V0 G. V2 uses independent per-draw stream coordinates
for W,V0,sticks,atoms and explicitly shares W with BB when seeds match. This
coupling has the correct marginal laws; paired models are not independent samples.
Independent draw indices remain independent. Historical streams are unchanged.
Alpha0 is BB's data-only distribution, not a proper DP prior. Large alpha is not
chosen to manufacture a difference. Expected base weight alpha/(n+alpha) is small
at n500, but says nothing uniform about argmins or rare unseen tails.

For a fixed action B, F(B)~Beta(AH(B),A[1-H(B)]) including degenerate zero shapes.
For square-integrable g, E Fg=Hg and Var(Fg)=[Hg²-(Hg)²]/(A+1); cross-covariance
follows by polarization. Finite partitions and L² approximation prove these
identities. First integrability alone does not imply the variance formula.
E mu=HY; E raw second=HY²; E sigma²=A Var_H(Y)/(A+1).
E Fg-empirical(g)=alpha/A [G0g-empirical(g)]. Tests use bounded Hoeffding/grid-CDF
checks and conservative Chebyshev with known finite fourth moments for unbounded
linear moments; empirical high-tail moment agreement is not a plausibility test.

Stopping depends only on generated stick prefix/residual mass, not unseen atom
values. At this stopping time the normalized residual still has independent
DP(alpha,G0) law: condition on each stopping index and its prefix. Conditional
Markov bounds for omitted absolute first/second contributions are2r E|Y|/rho
and2r EY²/rho, with union failure<=rho. Retained normalization is explicit.
Refined draws share top mass, observed weights and ordered stick/atom prefixes.
Failures from finite representability/atom cap are unavailable draws, never zeros.

If F=(1-r)F_K+r R on the moment good event, sup CDF error<=r and
W1(F,F_K)<=r E_K|Y|+m1 by retained coupling plus an independent residual bridge.
Consequently |mu-mu_K|<=W1 and uniformly in fractional start u,
|d_F(u)-d_K(u)|<=(1+1/c)W1, by the integrated-quantile W1 identity.
Raw second intervals and mean intervals bound variance by subtracting maximum/
minimum squared mean; SD uses nonnegative square roots. Interior generalized
quantile brackets at p±r follow the two CDF inequalities, with the appropriate
one-sided tight support conventions. p0/1 may be unbounded. These are NOT uniform
width/endpoint or optimizer stability results. A robust width certificate would
need all possible starts and conservative feasible incumbents; not implemented.
Zero allowance especially may have no robust feasible incumbent. Archive replay
and fresh coupled refinements are numerical gates, not a universal theorem.

## Conditional partition calculation of joint q

For a fixed closed I conditional on data, put a=k+alpha G0(I),
b=n-k+alpha G0(Ic). Separate the Gamma random measure into independent inside/
outside blocks. Normalizing each block is independent of its total Gamma mass,
so p~Beta(a,b) is independent of F_in~DP(a,H|I) and F_out~DP(b,H|Ic), themselves
independent. This follows for every finite refinement then by consistency.
The conditional group posterior has observed restricted atoms plus PRIOR
concentration alpha G0(group), with restricted G0. It does NOT use alpha in each
group, and can be a pure prior group with no observations or a data-only group
with exactly zero prior mass. Zero shapes and deterministic p0/1 need separate
valid-variance handling; the diagnostic refuses ambiguous p1 variance cases.
Complement base sampling mixes the two truncated tails by their correct masses.
Normal/lognormal restricted moments follow shifted normal integration, and tail
probabilities use CDF/SF differences. Underflow is unresolved, never clipped.

Let D=m_in-m_out and v_in,v_out>=0. Then
d=(1-p)D and sigma²=p v_in+(1-p)v_out+p(1-p)D². With standardized eta,
G(p)=D²(1-p)²-eta²[p v_in+(1-p)v_out+p(1-p)D²]. Its quadratic coefficient
(1+eta²)D²>=0, and G(1)=-eta² v_in<=0. Thus its sublevel on[0,1] is an interval
containing1 (possibly singleton/all). If G(c)>0, sign-preserving bisection on[c,1]
finds its lower root without assuming G itself is monotone; otherwise c suffices.
Conditional joint probability is BetaSF(max(c,p_min);a,b). For absolute epsilon,
p_min=max(0,1-epsilon/|D|) if D!=0, otherwise0. Eta0,D!=0 implies q0 under a,b>0;
D0 and positive variance needs content only. D0,v_in=v_out=0 invalid standardized.
Taking expectation over independent groups gives q. This integrates p out of the
same-draw joint indicator, not a product of marginal probabilities. Total variance
proves Var(E[Z|groups])<=Var(Z). That inequality does not imply faster computation.

For group moment enclosures, D² lies between squared interval distance to0 and
maximum squared difference; variance enclosures come from retained/raw moments.
For p>=1/(1+eta²), the D² coefficient in G is nonpositive and feasibility holds
for every nondegenerate law. Below it the coefficient is positive, so high D²/
low variances is sufficient and low D²/high variances necessary. Their quadratic
sublevels give nested Beta tails h_lo<=h<=h_hi on the residual good event.
Degenerate/ambiguous variance never falsely certifies success. The implementation
pads floating moment arithmetic and brackets the root, but SciPy Beta SF and
restricted moments are NOT formally outward-rounded. Therefore RB remains a
NUMERICAL DIAGNOSTIC, not an approval backend, even if all independent comparisons
pass. A future validated interval Beta/moment kernel would be needed for that
stronger certificate. No research novelty is claimed for this derived identity.

The covariance bound |d|/sigma<=sqrt((1-p)/p), from the protected manuscript eq:cs,
gives exact mathematical redundancy at eta>=sqrt((1-c)/c), c.9 threshold1/3.
Then q=BetaSF(c) under valid-variance posterior assumptions; q is always bounded
above by that content probability. Empirical all-success q is not a proof.
Exact screening can alter the random legacy policy; it is an opt-in new policy,
not bitwise parity or shortest-action proof when shorter actions unresolved.

## Numerical decision confidence and scientific meaning

The unchanged reference searches .99/.997 on an independent bank, then checks
q>=.95 with a binomial tail and global residual union risk. B768 requires744
successes under the actual configuration, verified from binomial inversion.
A proposed finite-look policy has two PRESELECTED candidates and four looks.
Spend .015/(2*4) per acceptance event, reserve .005 for residual events. Condition
on data/search, apply fixed-look binomial/Clopper-Pearson bounds to iid lower/
upper Bernoulli indicators. Union over attempts/looks bounds numerical false
acceptance by .02 including residual risk. Candidate selection using checks
would require a new bank or simultaneous coverage; this implementation's low-level
API requires fixed candidates and cannot verify caller independence from a seed
alone. Rejection uses its separate .015 budget. Global omitted moment events
cover every candidate for the same population; count unique draws, not multiply
by menu length. With RB bounded h use Hoeffding exp(-2B eps²), NOT a binomial bound.
All-success and all-failure bounds remain nontrivial. No MCMC confidence assertion.

Numerical false approval of posterior q, posterior failure1-q, and repeated-sample
fixed-law failure are three separate probabilities. Correct Bayesian assurance
is model-averaged among approved reports by iterated expectation; Range backup,
misspecification, approximated q and finite pilot size require separate reporting.
Neither ordinary Bayes nor a common posterior floor proves distribution-free
protection, fixed-law calibration, width superiority or matched reliability.

## Fixed-global model and verified sources

The ONE new mixture model fixes external g0=0, k0=2, v~IG(3,.25) truncated
[.0009,1], alpha1. Component posterior conditional on labels has k=k0+n,
m=(k0 g0+sum y)/k, a=3+n/2, b=.25+SS/2+k0*n*(ybar-g0)²/(2k).
Draw v from that truncated IG then m~N(m_post,v/k). Independent allocation and
stick Beta(1+n_k,alpha+sum later counts) steps preserve the finite-K posterior.
All empty components retain proper priors. No sampled global feedback exists.
Fixed g has N/A diagnostics by proof; occupancy and empty/tail summaries remain.
Positive predictive jth moment is exp(j g0) E exp[j² v(1+1/k0)/2], anchor^j;
real predictive moments follow centered normal integration. Prior audit precedes
fits; finiteness is not scientific elicitation, bounded variance may miss tails.

Primary sources checked on17 December2026 (no claim of new MTI theorem):

- Ferguson (1973), *A Bayesian Analysis of Some Nonparametric Problems*, Ann.
  Statist.1:209–230, DOI10.1214/aos/1176342360. Primary paper accessed through
  https://people.eecs.berkeley.edu/~jordan/courses/281B-spring04/readings/ferguson.pdf .
  Partition definition and conjugacy underpin the derivation above.
- Rubin (1981), *The Bayesian Bootstrap*, Ann. Statist.9:130–134,
  https://doi.org/10.1214/aos/1176345338 (publisher/Crossref metadata verified).
  Data-only Dirichlet weights; no assumption-free coverage claim imported.
- Fong, Lyddon & Holmes (2019), PMLR97:1952–1962,
  https://proceedings.mlr.press/v97/fong19a.html . Posterior-bootstrap context;
  not a license to call truncated finite draws exactly infinite-DP functionals.
- James, Lijoi & Prünster (2006), *Conjugacy as a Distinctive Feature of the
  Dirichlet Process*, Scand.J.Statist.33:105–120,
  https://doi.org/10.1111/j.1467-9469.2005.00486.x . Author-hosted primary PDF
  verified at https://didattica.unibocconi.it/mypage/dwload.php?nomefile=3620160412102755.pdf .
  Conjugacy context only; the joint-q derivation is given explicitly above.
- Ishwaran & James (2001), *Gibbs Sampling Methods for Stick-Breaking Priors*,
  JASA96:161–173, https://doi.org/10.1198/016214501750332758 ; primary PDF at
  https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/DirichletProc/IshwaranJamesJASA2001.pdf .
  Blocked finite approximation context, not proof of mixing in this experiment.
- Vehtari et al. (2021), rank normalization/folding/localization,
  https://doi.org/10.1214/20-BA1221 . Actual R posterior diagnostics retained;
  no diagnostic threshold relaxation after outcomes.

## Exact closed-action enclosures and small-concentration representation

`population_validation_v2/closed.py` computes finite normalized input moments with
integer prefixes and rational intervals. Center at a stored atom a. With omitted
physical first/second moment bounds m1,m2, the centered omitted bounds are
m1+r|a| and m2+2|a|m1+r a². Multiply retained mass/moments by1-r, then add signed
first-moment and nonnegative second-moment intervals. The retained conditional
mean is enclosed by the four signed numerator/positive denominator quotients;
subtract the global mean interval. Global variance subtracts the appropriate
maximum/minimum squared mean. Compare squared displacement directly with eta²
variance. If the lower retained mass is0, do not divide by a tiny surrogate:
return unresolved upper success when content remains possible. This is an
exact-arithmetic enclosure for the finite retained law plus the specified
residual good event; the DP sampler's floating representation and probabilistic
residual approximation are still separate. Each approved primary pilot action
must also pass this independent exact finite-input candidate recheck with the
unchanged binomial threshold. The search policy is unchanged.

Tiny conditional prior concentrations can round a Beta(1,alpha) stick to1 even
while a useful residual bound is needed. V2 uses 1-V=U^(1/alpha) in log coordinates
for alpha<.5, with independent uniform stream2. It keeps a positive representable
UPPER bound on omitted mass, including the smallest subnormal when exp(log r)
underflows; log r is retained. No positive atom is dropped by an epsilon, and
underflow is not falsely reported as exact zero. Historical and primary alpha1
streams are unchanged. Restricted-base probabilities compute inside and outside
tails separately, avoiding 1-h cancellation; nonempty but unrepresentable base
probabilities are unresolved. This numerical representation remains an
approximate sampler, not a formal bit-level infinite-DP certificate.

The .02 numerical acceptance risk is PER dataset/model decision. Reusing global
residual events within a bank avoids multiplying by menu size. There is no
simultaneous .02 certificate across all pilot decisions; a union across datasets
is separate. Pilot confidence intervals are exploratory and pointwise. A future
confirmation design must specify its scientific family and numerical risk
allocation prospectively. These qualifications do not change the frozen policy.
