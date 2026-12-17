# Optional conditional calculation for a fixed interval

This nonproduction note concerns numerical integration of the existing
Bayesian-bootstrap probability, not a new reporting procedure. It is not used
by Strict, the manuscript's displays, or the frozen validation. No population
simulation, fitted dataset, learning-rate search or threshold change is made.

For a fixed candidate with k of n observed units, 0<k<n, Dirichlet aggregation
gives p=F*(I) ~ Beta(k,n-k). Grouped parameters count original observations;
tied values do not each receive parameter one. To see the independence, form
the weights from independent Gamma variables with those multiplicity shapes.
The two group totals have shapes k and n-k, and each group's normalized vector
is independent of its total. Their ratio gives p, independently of both
normalized group vectors. With their means
mI,mO, population variances vI,vO and D=(mI-mO)^2, the total mean and variance are

    mu = p mI + (1-p) mO
    sigma² = p vI + (1-p) vO + p(1-p) D.

The retained mean differs from mu by (1-p)(mI-mO). Multiplying its squared
standardized constraint by (1+t)^2, t=(1-p)/p, gives

    A t² - B t - C <= 0,
    A = D - eta² vO, B = eta²(vI+vO+D), C = eta² vI.

For A<=0 this holds for every t>=0. For A>0 there is one nonnegative upper
root; rationalization gives the lower acceptable mass

    pmin = 2A / (2A+B+sqrt(B²+4AC)).

Conditional success is Beta.sf(max(c,pmin),k,n-k). Its expectation over the
independent group Dirichlet laws is exactly q_x(I). If Y is the original
binary success indicator and H its conditional expectation, then

    Var(Y) = Var(H) + E[H(1-H)] >= Var(H).

This is a fixed-candidate integration identity. Search-bank selection can be
conditioned on, but a subsequent checking bank must be independent. Neither
the identity nor lower conditional variance establishes sampling reliability,
greater speed, or better adaptive search. Deterministic fixture banks used in
the checks are arithmetic inputs, not posterior draws or population evidence.

`rb_probability.py` provides centered group moments and conditional values;
the caller supplies normalized positive within/outside weights. It generates
no draws and performs no search. For tied observations the caller must use
Dirichlet parameters equal to multiplicities. k=0 fails and k=n succeeds for
nondegenerate observed data; full-range posterior success does not imply an
unknown-population guarantee. Zero total variance is rejected because the
standardized target assumes positive variance. eta=0, D=0, singleton groups,
zero group variances and point-mass groups are handled without division by
eta or variance. Centered moments avoid subtraction of raw second moments;
scaled coefficients and a hypot discriminant limit numerical cancellation.
Threshold rounding still limits accuracy extremely near p=1.

Run from the repository root with the existing NumPy/SciPy environment:

```bash
python research/rb_decision/check.py
python paper/revision/convex_order_check.py
```

The first script compares direct feasibility over a deterministic grid and
independent numerical Beta integration, checks ties/degeneracies, and reports
an illustrative timing for four fixed n=500 candidates with 768 conditional
rows. Timing is not an end-to-end speed comparison. The second independently
minimizes stop-loss convex expectations over fractional selections by linear
programming; neither script imports production code or uses a random generator.

Strict's original independent Bernoulli check (744/768, two candidates) retains
its exact binomial certificate. Continuous conditional values cannot inherit
that certificate. For a hypothetical independent bounded-value check at q0=.95,
two-candidate KL union bounds are about .07669 at 744/768 and .01443 at 747/768;
the original binary bound at 744 is about .01504. The script reproduces these
analytical numbers only. No replacement threshold is recommended or used.

Decision: retain the identity and helper as an optional research resource.
Do not integrate it into production or enlarge the main article. A later
procedure change would require a separate development/validation protocol.
