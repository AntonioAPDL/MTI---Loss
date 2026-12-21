# Frozen analytical-A posterior: target, transitions and uncertainty

The prior is exactly `dpm_target_qualification.model.design_a(domain)` at
0a6ed27. It has a=3, b=.25, kappa=.25, alpha=1, v in (0,vmax], Gaussian
global g of mean0 and SD2 real/SD1 positive, vmax4 real/.25 positive. Offset0
and scale1 are generic fixed units. No practical application qualification.
All formulas below are standard conjugacy/Dirichlet identities applied to this
hierarchy, not novel general theorems or posterior-consistency claims.

## Likelihood, support and collapsed target

For real observations z=(y-o)/s the likelihood Jacobian is s^-n. For positive
observations z=log((y-o)/s), y>o, it is product (y_i-o)^-1. These factors are
constant across allocations/g at fixed data/units but required for physical
likelihoods and affine comparisons. A given model-scale kernel remains Gaussian.

An occupied cluster of m points with mean zbar and centered scatter S has
kappa_m=kappa+m, location mean M=(kappa*g+m*zbar)/kappa_m,
a_m=a+m/2 and b_m=b+[S+kappa*m*(zbar-g)^2/kappa_m]/2. Its marginal is

    (2*pi)^(-m/2) sqrt(kappa/kappa_m)
    b^a / Gamma(a) * Gamma(a_m) / b_m^a_m
    * Q(a_m,b_m/vmax) / Q(a,b/vmax).

Q is the upper regularized Gamma tail. The empty cluster is exactly1. The
author brief's b_m^a denominator is a typo; using it would change allocation
probabilities. Independent physical-V integration and 60-digit incomplete-Gamma
calculations verify the implemented exponent and normalization, including
singletons, tight groups and large separations. S is evaluated with centered
deviations and updated with Welford removal/addition, with only signed-roundoff
structural intersections logged/refused where needed. There is no variance floor.

For an unlabelled set partition lambda,

    pi(lambda,g|z) proportional Normal(g|g0,sg^2)
       alpha^K Gamma(alpha)/Gamma(alpha+n)
       product_j Gamma(n_j) m(C_j|g).

Cluster permutations are not separate partitions. Independent enumeration gives
Bell counts 1,2,5,15,52,203,877 for n1..7. Integrated partition references use
one-dimensional g quadrature and independent cluster algebra; their twelve-prior-
SD truncation is a practical numerical reference, not an outward posterior bound.
At fixed g the allocation heatbath preserves the EPPF-weighted target. Existing
cluster probability is n_j times the marginal ratio; new is alpha*m(singleton).

## Conditional laws and actual transition order

With theta integrated, v_j | lambda,g,z is IG(a_m,b_m) truncated to its ORIGINAL
support. Then theta_j | v_j,lambda,g,z is Normal(M,v_j/kappa_m).
With theta fixed instead, variance shape is a+(m+1)/2 and rate
b+[sum(z_i-theta)^2+kappa(theta-g)^2]/2; these are different conditionals.
The normalizing denominator for a truncated conditional is not silently omitted.

After integrating all occupied theta, conditional g precision is

    1/sg^2 + sum_j kappa*n_j / [v_j*(kappa+n_j)],

and canonical mean term is g0/sg^2 plus
sum kappa*n_j*zbar_j/[v_j*(kappa+n_j)]. If theta is conditioned on, precision
would instead be 1/sg^2+sum kappa/v_j with weighted theta, and is NOT used here.

The actual chain state is (lambda,g). Each sweep is (1) a complete random-order
allocation sweep conditional on g with all v/theta integrated; (2) fresh occupied
v conditional on current lambda/g; (3) fresh g conditional on lambda/v with theta
integrated; (4) discard auxiliary v. Steps2/3 are a data-augmentation Gibbs kernel
preserving pi(g|lambda,z); composition with step1 preserves pi(lambda,g|z).
No old atom enters the next collapsed allocation. At output, regenerate v/theta
conditional on current lambda/g using an independent output RNG; this leaves
the Markov chain untouched and gives correctly joint posterior auxiliary output.
Independent fixed-g finite heatbath stationarity and checkpoint/stream tests
supplement this invariance argument; they do not prove finite-run exploration.

## Restricted variance arithmetic

If T=b_m/v, T~Gamma(a_m,1) conditional T>=b_m/vmax. Survival inversion samples
Q^-1(a_m,u*Q(a_m,b_m/vmax)); V=b_m/T reverses order. Representable tails use
SciPy inversion; very small tails use the existing repaired log-mass/bracket
inversion. Overflow/invalid values fail explicitly. Legacy seven narrow-coordinate
limitations remain in their original evidence and are not claimed universally
fixed. Posterior A removes the lower cutoff but retains the bounded upper support.

## Conditional population and Rao–Blackwell estimands

Given occupied atoms xi_j, counts and actual current g,

    weights ~ Dirichlet(n_1,...,n_K,alpha),
    residual G0 ~ DP(alpha,H_g), independent of weights,
    G = sum weights_j delta_xi_j + weight_res G0.

For a linear observation-population target T_h=G ell_h, where ell_h(xi) is a
kernel expectation, conditional mean is [sum n_j ell_h(xi_j)+alpha H_g ell_h]/
(n+alpha). Covariance of T_h,T_k is
[H_post(ell_h ell_k)-H_post ell_h H_post ell_k]/(n+alpha+1).
The same atom appears in ell_h*ell_k: this is not H_post ell_(h*k).
For positive kernels, ell_r=exp(r*theta+r^2*v/2); integrating theta in H_g gives
exp(r*g)*E_v exp[r^2*(1+1/kappa)*v/2], conditional on this actual g. Products
use exponent [(r+s)^2/kappa+r^2+s^2]*v/2 and global exp((r+s)*g).
Real moments follow the Gaussian polynomial identities. The code checks first/
second-moment conditional covariance separately from predictive variance.

Partial positive moment r over log bounds [L,U] equals
exp(r*theta+r^2*v/2) times the Gaussian probability between
(L-theta-r*v)/sqrt(v) and (U-theta-r*v)/sqrt(v). Physical offsets/scales expand
by binomial identities; primary calculations here are exclusively o0/s1.
Real partial moments use closed normal formulas. Same-tail probabilities use
log survival/CDF differences with expm1, not cancellation near1. H_g integration
uses prepartitioned physical-variance quadrature checked by independent methods.

RB estimates posterior EXPECTATIONS of linear targets. SD, ratios, retained
means, tail variance shares and q are evaluated on full joint population draws.
E SD is not sqrt(E M2-(E mu)^2), nor is q an event at the mean distribution.
Prior g/shape independence is not posterior independence. No prior g integration
is substituted for the posterior conditional.

## Residual, nonlinear event and numerical qualification

K64/K128 are predetermined. Conditional omitted absolute moment expectation is
remaining mass times H_g E|Y|^r. Markov bounds use that g and actual residual
weight. The registered family allocates total risk .001 across two orders,
two checkpoints and at most3,000,000 full population outputs (truth included).
No per-draw risk is called a deterministic or independent certificate. Failure
or inability to refine remains unresolved. The original B.1R risk is not reused.

For a fixed interval retain C, A, mu, M2 with their errors. Content lies between
retained content and retained content+r. Signed A/mu use absolute first-moment
bounds; M2 has a nonnegative residual contribution. Interval square algebra
gives variance bounds; ratio and displacement bounds use positive content.
Definite success requires lower content>=c and maximum displacement squared
<=eta^2 times LOWER variance. Possible success uses upper content and minimum
displacement versus UPPER variance. Tiny/zero content never receives a spurious
retained mean. Ordinary floating-kernel margins and residual probabilistic
exceptions are separate. These are conditional L1 checks, not L2 certificates.

## Scope and interpretation

A has finite fixed-integer raw moments almost surely, yet its positive centered
shape can have huge moment variance. It is not an unrestricted polynomial-tail
model; density support alone does not establish moment/W2 posterior consistency.
Singleton conditional location retains 1/(1+kappa)=.8 of a deviation from g,
compared with 1/3 for historical fixed kappa2 (historical original also .25).
That location identity is not predictive tail mass or a causal explanation of
old posterior suppression. No new prior, model search or main-paper claim.

Own-model CRP/conditional-G simulation is the disintegration of the exact DP
model: generating latent atoms/observations then G conditional on those atoms
has the same joint law as G first. Stored finite truths would carry residual
uncertainty; posterior fitter receives observations only. Calibration requires
qualified independent-chain draws, tie/rank handling, test sensitivity and
numerical precision, not merely a nonsignificant uniformity test. A fixed-bin
data-dependent predictive score avoids pretending residual mass bounds its
arbitrarily sharp point density. Missing-tail and observed-tail mechanisms
remain different questions, and no B.2 result by itself proves MTI reliability.

## Primary references and actual access

- Neal (2000), JCGS9,249–265, DOI10.1080/10618600.2000.10474879:
  author abstract/associated reference page verified
  https://glizen.com/radfordneal/mixmc.abstract.html . Princeton PDF access
  failed in the browser tool; not represented as a newly read full article.
- Vehtari et al. (2021), Bayesian Analysis16,667–718, DOI10.1214/20-BA1221:
  primary v5 introduction/recommendations read
  https://arxiv.org/html/1903.08008v5 . Diagnostics are screens, not proofs.
- Modrak et al. (2023), DOI10.1214/23-BA1404: coauthor-hosted primary PDF
  introduction and data-dependent-test discussion verified
  https://paulbuerkner.com/publications/pdf/2023__Modrak_et_al__Bayesian_Analysis.pdf .
  Marginal checks alone can miss an algorithm ignoring the data.
- Ferguson/Sethuraman/Talts/Li–Lin–Dunson primary access/assumption records in
  protected B.1/B.1R are inherited explicitly. No new tail consistency theorem
  or application support is claimed. Split-merge is NOT used, so a new Jain–Neal
  implementation/validation is unnecessary. No copyrighted PDFs redistributed.
