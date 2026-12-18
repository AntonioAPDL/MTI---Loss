# Mathematical target, kernels and computational review

This extension changes no MTI definition. x=(y-offset)/anchor, followed by log
for positive responses. Kernel y|m,v is normal (lognormal after transformation).
The Jacobian is allocation/parameter independent and cancels from these kernels.
Conditional on g, H_g is restricted normal-inverse-gamma: v~IG(a,b) on[l,u],
m|v,g~N(g,v/k). g is fixed or has its declared proper Gaussian prior. Alpha1
is fixed. Infinite target G~DP(alpha,H_g); y_i|theta_i~kernel(theta_i).

## Integrated likelihood and partition posterior

For a cluster with n, mean xbar and centered SSE, let k_n=k+n,
a_n=a+n/2, b_n=b+SSE/2+k*n*(xbar-g)^2/(2*k_n). Define
Z(a,b)=P(b/u<=Gamma(a,1)<=b/l). Then

 m(X|g)=(2pi)^(-n/2) sqrt(k/k_n) b^a Gamma(a_n)
          Z(a_n,b_n)/(Gamma(a) b_n^a_n Z(a,b)).

Empty m=1 exactly. Keeping Z(a_n,b_n) is essential; ordinary untruncated
Student predictive probabilities target a different model. Completing the
normal square and integrating v proves the identity. Independent multivariate
normal plus scalar variance quadrature checks it for every registered base.
For an unlabeled partition C, pi(C,g|x) is proportional to

 p(g) alpha^|C| product_{c in C} Gamma(n_c) m(X_c|g).

Single-site Gibbs probabilities are n_c m(X_c+x_i)/m(X_c) for existing clusters
and alpha m(x_i) for a new cluster. Integrating G and all occupied parameters
removes empty-component feedback from the allocation chain. It does not ensure
rapid mixing between partitions or infer unobserved tails without prior support.

## Split/merge and global update

Choose an ordered pair of distinct observations uniformly. If they share a
cluster, seed two proposed groups with the anchors and allocate all other members
in deterministic index order, using restricted count times predictive weights.
Record q(S|M), the product of these normalized probabilities. Accept split with
min(1,pi(S)/(pi(M)q(S|M))). For different anchor clusters, propose deterministic
merge and evaluate the reverse sequential split probability of the CURRENT two
groups. Accept min(1,pi(M)q(S|M)/pi(S)). The ordered-pair probability is identical
in both directions. Conditional-pair detailed balance implies the mixture kernel
is invariant. This is a deliberately simple sequential-allocation MH proposal,
informed by Jain-Neal; it is not their full multi-scan launch-state algorithm.
All partitions and anchor pairs for n4 are enumerated in the independent balance
test, including every binary proposed split and self-transition.

For random g, univariate stepping-out/shrinkage slice sampling targets
log p(g)+sum log m(X_c|g). Fixed width equals prior SD, randomized finite64-step
stepping-out budget and shrink cap10000. Exhaustion is a numerical failure.
No empirical adaptation is selected from outcomes. Fresh component parameters
are drawn only AFTER the collapsed state, using the same restricted NIG posterior.

## Reconstructing the random mixing distribution

Given distinct occupied theta_j and counts n_j, G|theta,g,x is
DP(alpha+n,(alpha H_g+sum n_j delta_theta_j)/(alpha+n)). Therefore sample
(w_1,...,w_J,r)~Dirichlet(n_1,...,n_J,alpha), independently G0~DP(alpha,H_g),
then G=sum w_j delta_theta_j+r G0. Its induced population is a continuous
normal/lognormal density even though G itself is discrete. Posterior reconstruction
uses a separate per-iteration stream and cannot change allocation-chain prefixes.

The residual base is stick-broken until r<=1e-12 and omitted first/second kernel
moments have conditional Markov bounds<=1e-8 with total risk1e-8/draw (half to
each moment). Use analytic bounded-v envelopes, not optimistic empirical prior
moments or rounded numerical quadrature: for real kernels E Y^2<=g^2+(1+1/k)u
and E|Y|<=sqrt(EY^2); positive moments<=exp(jg+j^2(1+1/k)u/2).
Weights are retained then normalized by the existing MixtureDraw representation.
Factor2 allocates the Markov risk between two omitted raw moments. Consumers
must ALSO account for normalization: either rescale retained moments by1-r and
add omitted-moment bounds, as the closed-action code does, or add r times the
retained absolute/second moments to errors about the normalized representation.
Coupled100x refinement tests input,
moments and MTI outputs. This supports tested numerical stability, not a theorem
that endpoint argmins are continuous under moment convergence.

The finite blocked K20/K40 sampler retains last stick=1 and the existing
m-integrated v/g block, followed by fresh m. This is a finite approximation to
the same infinite model, not exactly the same posterior as the CRP sampler.
Cross-sampler comparisons require numerical/truncation qualification, not only
apparent density agreement. No missing residual moment bound is inferred from
small terminal weight alone.

## Why these approaches and what was deferred

Neal's marginal/auxiliary allocation approaches motivate collapsing. The bounded
NIG base remains analytically integrable; no auxiliary approximation is needed.
Split/merge may move between isolated allocation modes but costs extra predictive
evaluations and can have low acceptance. Blocking remains a useful fast reference.
Slice and retrospective samplers avoid a fixed global truncation but add
slice/stick auxiliary dependence; they are not automatically better for these
population moments. Gradient methods require a finite marginalized likelihood,
geometry care and additional machinery; finite symmetric mixtures also change
the model. This bounded investigation selects the conjugate marginal route and
keeps these alternatives as documented future options, not an indiscriminate menu.

Scalar rank-normalized split Rhat, bulk/tailESS and target MCSE are complementary
checks. Passing them is evidence, not proof of exploration. Occupancy is
label invariant; a failure cannot be silently removed because density looks
stable. Fixed alpha/g are excluded only by mathematical constancy. MCMC event
MCSE uses dependence-aware diagnostics; IID binomial approval is forbidden.

## Primary sources reviewed

- [Neal (2000), Markov chain sampling methods for DPMs](https://glizen.com/radfordneal/mixmc.abstract.html).
- [Jain and Neal (2004), split-merge DPM sampling](https://glizen.com/radfordneal/mixsplit.abstract.html).
- [Papaspiliopoulos and Roberts (2008), retrospective MCMC](https://arxiv.org/abs/0710.4228).
- [Kalli, Griffin and Walker (2011), slice sampling mixture models](https://kclpure.kcl.ac.uk/portal/en/publications/slice-sampling-mixture-models/), extending Walker(2007), doi10.1080/03610910601096262.
- [van Dyk and Park (2008), partially collapsed Gibbs](https://www.ma.imperial.ac.uk/~dvandyk/Research/08-jasa-pcg.pdf).
- [Vehtari et al. (2021), rank normalization, folding and localization](https://arxiv.org/abs/1903.08008).

These established identities/kernels are not claimed as new MTI theory. Any
scientific contribution must come from qualified inference and measured utility.
