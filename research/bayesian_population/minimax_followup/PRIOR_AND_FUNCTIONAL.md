# Prior, scale and functional uncertainty: decision report

The actual checkpoints demonstrate a real shrinkage mechanism. They do not provide a controlled prior intervention. A replacement prior is **not justified for stochastic qualification in this stage**, and qualification is **NOT RUN**. No replacement has been tried, screened or selected using the192 outcomes.

## Exact specifications and mathematical findings

The fixed candidate used in the scientific comparison has alpha1, g=0, kappa2, variance~IG(shape3,scale.25) restricted to [.0009,1], measurement offset0 and anchor1. The historical prior has kappa.25, Gaussian g with mean0 and SD2 for real responses or SD1 for positive responses; upper variance4 for real and1 for positive. Other parameters agree. The fixed candidate changed several features together; the comparison cannot identify a global-location effect alone.

The editable theory report derives arbitrary-cluster conditional location/predictive moments, the singleton bound, prior integrability, DP linear-functional moments and measurement transport. For m log observations, conditional location mean is (kappa*g+sum(log x))/(kappa+m), variance v/(kappa+m). The conditional predictive pth raw moment is exp(p*location_mean + p²*v*(1+1/(kappa+m))/2). Integrate v under its *restricted posterior*, not the prior. Under g0,kappa2,v<=1 a singleton conditional predictive expectation is bounded by exp(2/3)*x^(1/3). This is not a deterministic upper bound on every sampled component location or on the entire random population mean.

Independent80-digit quadrature agrees with all12 prior predictive moments to relative error below2e-15:

| Prior/domain | E X | E X² | E X⁴ |
|---|---:|---:|---:|
| Original, real | 0 | 4.623853211 | 65.174311927 |
| Fixed, real | 0 | .182926829 | .164634146 |
| Original, positive | 2.327830310 | 202.368793231 | 1.183624418e17 |
| Fixed, positive | 1.098957013 | 1.533943558 | 133.694827904 |

All are on anchor1/offset0 scales. Bounded variance makes these finite but does not make them application-plausible. Weak kappa reduces location shrinkage and exponentially enlarges positive-scale moments; an unbounded inverse-Gamma variance gives infinite positive original-scale moments. Adding an unexamined diffuse hierarchy would not solve this issue automatically. DP predictive second moments differ from squared population-mean moments; the latter use DP covariance plus any global hierarchy's total variance.

For Y=o+sX, s>0, the population functional transports exactly: endpoints by o+s times the original endpoints, widths/prices by s, standardized displacement unchanged. The same numerical hyperparameters after changing units define a different statistical procedure. A transported model must push forward its anchor/offset consistently. A sample-estimated location/scale would be explicitly empirical Bayes and require fresh validation. DGP truth was used only for scoring and retrospective comparison, never fitting-scale specification.

## Actual tail representation

Below10's remote point28.8263416263 was observed. Of256 saved post-warmup partitions,61 isolate it as a singleton and50 put all100 observations together; other checkpoints range from size2 to99. These are correlated, sparsely saved checkpoints, not proportions over every retained allocation. Check and search banks each contribute128.

Its containing cluster's conditional predictive mean given the saved variance has checkpoint2.5%,50%,97.5% quantiles [.30547,.36462,5.77210]; the actual sampled kernel mean has [.28519,.37355,7.79939]. Their difference matters: posterior location uncertainty must not be replaced by its conditional expectation. The posterior SD suppression and tail-moment deficit are visible in actual populations, not solely in a singleton bound. When the point joins the body, its broad component also contributes low mean, gap mass and variance within the component. The checkpoint trace supports shrinkage and broad-cluster absorption as mechanisms. It does not prove which change of prior would restore reliable decisions.

## Candidate gate

| Requirement before a new-prior fit | Assessment |
|---|---|
| Diagnosed mechanism | Yes: observed-tail shrinkage/representation, with several competing effects |
| External physical anchor/global scale | Missing: no independent measurement-scale or tail-recovery information supplied |
| Predictive tail moments with plausible magnitudes | Existing original and fixed priors illustrate a severe trade-off; no proposed replacement justified by external information |
| Updated residual control | Existing bounded-v envelope is valid for unchanged priors; no justified replacement has a registered envelope |
| Reliable affordable inference | Six arithmetic defects repaired locally; narrow coordinate stress limits disclosed; v2 Python remains much slower than existing native v1 |
| Application-level benefit independent of prior scientific outcomes | Not established by these post hoc banks |
| Decision | No candidate advanced; stochastic qualification, own-model candidate SBC and new comparison NOT RUN |

This is the plan's authorized stopping branch, not a failed hidden search. Missing physical calibration and a defensible fully specified model would be prerequisites for a future proposal. Existing direct-DP/BB results remain comparators, not inferior methods by assumption. No new broad or confirmatory study is justified now.

## Meaningful functional targets

The theory report defines set-valued optima, every/some boundary/interior events, an optional predeclared leftmost-start selector, zero-price probability, positive-price conditional magnitude, expected price and endpoint uncertainty. `geometry.py` implements the bookkeeping for genuine numerical enclosures, explicit unresolved classifications, price bounds and growth/separation-to-location bounds. It does not turn the current floating-point solver into an interval-arithmetic certifier.

Verified growth w(u)-w* >= lambda*distance(u,argmin)^q plus a separately verified global separation gives a location radius (objective_gap/lambda)^(1/q). Without both facts, keep near-optimal sets. Endpoint conversion also requires a positive density lower bound at the relevant quantiles. Constant root residual traces are not random tilts. Exact zero price requires a structural/shared-minimizer witness, not a chosen equality tolerance.

Deterministic checks read172 saved functional arrays:5,504,000 stored slots,5,503,879 finite,123 arrays completely finite. Only84 cases carry the previous functional-available flag, and **zero** were globally functionally qualified. Numerical finite-slot counts do not change those flags. The old error bars identify4,573,201 strictly positive price lower bounds, subject to their original floating-gap limitations; the rest have zero-containing intervals and remain unresolved without a structural witness. None is retroactively qualified.

For prospective posterior estimation, diagnose both lower/upper event-indicator series, independent-bank agreement, Rhat<=1.01, bulk/tail ESS>=400, mean/quantile MC precision and residual bounds using the existing standards. A numerical enclosure gap is additional to Monte Carlo error. Conditional positive-price magnitudes require enough positive draws; expected price needs integrability/tail control. No such new posterior qualification is claimed here.
