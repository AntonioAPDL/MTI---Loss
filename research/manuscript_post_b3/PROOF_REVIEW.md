# Targeted proof review

Disposition: the three principal statements remain **PROVED UNDER STATED
ASSUMPTIONS**, in the sense of this internal re-derivation. No substantive
proof correction or new theorem was needed. This is not independent human
review or a novelty certificate. The statements below refer to the actual
canonical equations, not earlier pass labels. The empirical study is not
used to prove an asymptotic assertion.

## Theorem 1: smooth positive contact

The inherited population proposition assumes a continuous strictly increasing
quantile, finite positive variance, a unique global interior free start,
twice continuously differentiable local width, positive curvature K and
positive true contact allowance. The inference theorem adds iid sampling,
finite fourth moment, and a positive C1 density around the whole target
interval. The weights are constant or independent unit exponentials,
independent of the observations. The allowance is fixed at true contact.
Fractional probability-window optimization is distinct from whole-observation
closed reporting. None of these hypotheses is supplied by numerical agreement.

| Step | Rechecked argument | Disposition and boundary |
|---|---|---|
| Marked empirical process | Centered indicator sums, conditional signed-partial-sum maximal bound and normalization give uniform root-n error. Exponential marks have all required moments; largest normalized jump is O_p(log n/n). | PROVED UNDER STATED ASSUMPTIONS; mark second moment is 1 or 2, not mark variance in the joint local process. |
| Local quantile remainder | A mesh n^-3 has O(n^6) possible interval pairs. Marked Bernstein plus nonnegative bracketing gives modulus O_p(n^-3/4 sqrt(log n)+n^-1(log n)^2) at window length O(n^-1/2). Inverse Taylor adds O_p(n^-1). | The entire remainder is o_p(n^-2/3); adjacent order-statistic gaps are also negligible under positive local density. No fixed numerical tolerance is substituted for these rates. |
| Feasible boundary | The exact integrated empirical quantile is continuous, piecewise affine. Its displacement derivative is width/(c SD), bounded below locally. Weighted moments and SD are root-n under the fourth moment. | b_n-u0=O_p(n^-1/2). The other signed boundary remains separated because eta0>0. |
| Moving comparator | At b_n, population drift is O_p(n^-1), local CDF fluctuation is O_p(n^-3/4 sqrt(log n)+n^-1(log n)^2), and coefficient error is O_p(n^-1). | The actual feasible comparator differs in objective by o_p(n^-2/3). The proof does not assume the fixed free start is feasible. |
| Global and cube-root localization | Quantile traps at probability boundaries and lower-semicontinuous extended width separate the unique optimum. On shells rho=2^j M n^-1/3, expected stochastic increments are O(sqrt(rho/n)), versus quadratic drift. | Summed shell probability is O(M^-3/2). The remainder is negligible already on the smallest shell; exterior control uses global consistency. |
| Brownian coefficient | The two separated endpoint neighborhoods produce independent local motions. Each has second-moment multiplier nu. Equal endpoint densities give sqrt(2 nu)/f0. | The joint sampling-and-mark process uses nu=E[A^2], hence 2 for exponential marks. |
| Functional tightness and de-Poissonization | Centered compound-Poisson increments have variance nu h, vanishing maximal scaled jump and fourth cumulant n^-2/3 E[A^4]h. Coupling O_p(sqrt n) extra observations gives expected O(n^1/6) local marks, vanishing after n^-1/3 scaling. | Normalization contributes O_p(n^-1/6). These are process arguments, not merely finite-dimensional normal calculations. |
| Argmins and minima | Coercivity localizes Brownian-plus-quadratic minima. Compact slope perturbation and equivalent drifted Brownian laws give uniqueness. Near-zero oscillation gives a strictly interior half-line minimizer. | Joint convergence includes constrained/free minima over a moving feasible domain. The constrained argmin is not generally projection of the free argmin. |
| Paired price | Subtract the two minima from the same criterion. The limit is nonnegative and zero exactly when the free minimum lies on the feasible half-line. | n^-2/3 price scale and a half-mass zero atom. This alone does not identify finite-sample zero-event probabilities or conditional price coverage. |
| Finite zero event | Positive distinct support widths are almost surely unequal under independent atomless observations. The free support's fractional-start range is at most the largest normalized atom. | Boundary/tie corrections vanish on the cube-root scale; free-start sign is a continuity event. This supplies Pr(P_n>0)->1/2 separately from weak convergence. |
| Width versus endpoints | A common cube-root displacement moves both endpoints; its first-order width effect cancels. Objective improvement is O_p(n^-2/3). The fixed-window indicator supplies the root-n width term. | Endpoint scale n^-1/3, width n^-1/2 and paired price n^-2/3 remain distinct. |
| Conditional BB endpoint failure | Joint directional convergence makes the expected wrong-side posterior probability vanish. Conditional expectation and Markov transfer this to sampling probability. A fixed-B union bound handles percentile draws. | Pointwise failure of the specified equal-tail endpoint intervals at exact positive contact; not every credible set, nearby law or Bayesian model. |
| Conditional BB width | Subtract empirical and exponential-weight width expansions. Conditional Lindeberg applies to bounded centered indicators with independent marks. Jointly negligible remainders are conditionally negligible in probability. | Conditional variance c(1-c)/f0^2, versus doubled joint variance. Ideal quantile inversion gives nominal pointwise coverage; fixed-B quantile error is separate. |

The source edit makes the fixed-allowance qualification explicit. Estimating the
contact allowance, a local-to-contact experiment, zero contact, ties, support
gaps and fixed solver error require different arguments. The existing normal
and lognormal contact checks were rerun using probability and independent
endpoint coordinates, including reflection and the quadratic coefficient.
The frozen finite-size endpoint and width undercoverage remains visible.

## Theorem 2: sharp unrestricted joint reliability

For n>=1, c in (0,1), eta>=0, the quantifiers are sup over measurable finite
reports, then inf over atomless finite-positive-variance laws. Randomization
must be independent, and no unknown-law endpoint/mean/variance/support oracle
is provided. Abstention, invalid intervals and zero retained mass fail.

The lower construction is data-only: choose an external fixed finite anchor,
take the largest observed absolute distance, and report the symmetric radius
interval. Its radius CDF is continuous even when F has support gaps, so the
PIT gives the maximum of n independent uniforms. Content at least
rho=max(c,1/(1+eta^2)) suffices by the standardized covariance bound.
This gives joint success at least 1-rho^n, not equality at every F.

For the upper bound, fix the reporting rule first. Under a body/remote uniform
mixture, conditional on all observations being body draws, the sample and
auxiliary randomness have a fixed law independent of separation M. Finite
body-law reports eventually exclude the remote support almost surely. Their
positive retained means remain in [0,1], whereas standardized displacement
approaches -sqrt(e/(1-e)). Choosing e>1-rho gives a strict mass or mean
obstruction. Dominated convergence is taken on this fixed conditional space;
only afterward does e decrease to 1-rho, and only then is the supremum over
rules taken. No common endpoint bound or invalid supremum/limit exchange is
needed. At eta=0, arbitrarily small fixed contamination gives minimax zero.

Exact rational arithmetic retains 1-(100/101)^301 < .95 and
1-(100/101)^302 > .95. The range's separate observed-rank lower bound is not
the unrestricted equality. Smooth normal mixtures preserve the upper argument
because each fixed report's retained mean stays between finite endpoints.
For finite absolute tolerance, take separation to infinity before contamination
decreases to zero. A known common support or quantitative tail restriction
changes the class. No assertion covers dependent, censored or weighted
inventory sampling. No width requirement or width-efficiency consequence is
hidden in the lower construction. Its fixed anchor can give arbitrarily wide
reports and need not be translation equivariant.

Disposition: **PROVED UNDER STATED ASSUMPTIONS**. Classical content tolerance
and mean-contamination ingredients remain attributed; specific priority of the
combined equality remains a coauthor/expert question.

## Proposition S4.2: compact recovery and value continuity

Rechecked independently as a liminf/limsup argument. W2 convergence controls
mean, SD and same-window displacement; it does not itself control extreme
endpoint quantiles. Uniform endpoint-quantile convergence on common compact K
gives uniform width convergence. Outer limits of feasible starts are feasible.
For eta>0, strict monotonicity and a strictly feasible point allow boundary
starts to move inward, producing diagonal recovery. For eta=0, a strict
interior sign bracket plus continuity gives roots, rather than invoking
nonexistent strict feasibility.

Recovery of an optimal point bounds the limsup of values. Compact subsequences
of near-minimizers and outer feasibility give the opposite bound. Apply this
to free and constrained values on the same localized domain before subtracting
to obtain price continuity. Without uniqueness only outer optimizer consistency
is claimed. Selected endpoints additionally need an isolated unique optimum
and the stated quantile control. Artificial boundaries, gaps, whole atoms and
critical feasibility need explicit recovery rather than automatic promotion.

The increasing-density perturbation of a uniform law and remote exponential
mixture counterexamples retain their role: stable values need not imply stable
selectors/contact events, and density convergence need not control moments.
Their independent integral/transport regression checks were rerun. Posterior
mapping additionally needs separately established W2 concentration and all
deterministic hypotheses; finite per-draw moments or a predictive average do
not establish them. No optimizer BvM, rate or universal coverage result follows.

Disposition: **PROVED UNDER STATED ASSUMPTIONS**. No generic DP/DPM consistency
claim is adopted. The added sentence only clarifies predictive averaging versus
the random population whose functional is pushed forward.

## Crosscutting dependencies and human review

The centered risk is integrable under a first moment by the Lipschitz bound
|sx-v|; convexity is in the coefficient plane, not the real distinct-root
domain. Scores use one common fractional endpoint allocation. Closed whole-unit
reporting can break fractional mean feasibility, as the new exact rational
counterexample demonstrates. Degenerate zero width is separate. Exact-content
reduction uses continuous strictly increasing quantiles. Endpoint influence
derivatives exclude boundary contamination unless differentiability is supplied.
Regular scalar covariance matching requires V=H/lambda, and the augmentation
identity is in the residual, not a normalized response likelihood. Existing
calculation, convex-order, rank and transport checks cover these unchanged
dependencies; no sampler suite was needed.

Human review should concentrate on moving-domain localization/conditional BB
inversion, the unrestricted theorem's quantifiers and width caveat, and compact
recovery/global localization. The internal review found no unresolved fatal
gap; it does not claim that Bruno, Raquel or Thanos reviewed or endorsed it.
