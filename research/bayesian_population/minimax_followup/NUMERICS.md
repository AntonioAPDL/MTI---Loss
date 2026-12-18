# Restricted-Gamma v2 engineering report

The six demonstrated initialization underflows are repaired in the opt-in Python kernel. The mathematical restricted-NIG posterior, priors, transition proposals and production defaults are unchanged. Historical failed fits are retained as failures. This is engineering validation, not a newly qualified scientific DPM.

`gamma.py` evaluates log Pr(lo<T<hi), T~Gamma(a,1). It uses lower-CDF or survival subtraction only when the mass is representable and subtraction is sufficiently separated. Otherwise it integrates a scaled density with a controlled peak on a compact transformed domain, splitting near a. The left transformation is x=hi*exp(-s*u); the right is x=lo+s*u; u=t/(1-t). Log prefactors are retained separately. This treats both tails and positive masses far below binary64 probability range. No finite positive interval probability is deliberately replaced by zero; negligible quadrature integrand underflow is distinct from mass underflow. Quadrature failure raises an explicit unresolved error.

Conditional inversion solves the conditional log-CDF with a bracket, then chooses the best nearby representable coordinate. Ordinary conditional draws retain the existing inverse-CDF/survival branch and uniform stream. The old sampler already contained a tail-rejection fallback for some truncated conditional draws; the demonstrated fatal defect was its integrated allocation normalizer. The new inversion is independently checked rather than credited with fixing an unobserved failure.

`sampler.py` is an isolated derivative of the frozen collapsed/split-merge and blocked implementations. It substitutes only restricted-Gamma evaluation and conditional draws. Native=True is rejected because the old C++ normalizer remains frozen; no mixed-version execution is permitted. No new sampler family or C++ development was introduced.

## Evidence and limits

| Check | Outcome |
|---|---|
| Six saved log-mass fixtures | All finite; maximum error about4.55e-13 versus100-digit reference; original log masses range about-786 to-2745 |
| Registered44 shape/interval cases | Maximum log-mass error4.55e-13; maximum same-interval shape-ratio error1.03e-12, below1e-10 and2e-10 targets |
| Independent physical-coordinate density quadrature | Four checks, including both extreme tails, passed |
| Conditional inversion | 308 quantile checks:301 meet2e-10 CDF target; seven narrow stress coordinates are explicitly resolution-limited, not declared tolerance passes |
| Registered six actual failures'42 quantiles | All meet target; maximum CDF error below3.6e-13 |
| Narrow stress interval | a3, [1000,1000.000001]; nearest binary64 coordinate leaves CDF errors up to4.58e-8. Independent adjacent-float CDF brackets contain each target. The requested scalar CDF tolerance is NOT MET here. |
| Ordinary branch | Bitwise conditional-draw parity for8 seed fixtures; ordinary collapsed/split-merge allocation parity passed |
| Restricted likelihoods and transitions | Independent Gaussian-variance integration,15-state n4 posterior enumeration, Gibbs stationarity, exhaustive split-merge detailed balance and all six previously failing initial allocation sweeps checked |
| Reproducibility | v2 checkpoint continuation and four-seed serial/process-parallel state identity passed |
| Frozen suites |91 distinct existing tests covered; initial89 passes plus two missing-native-prerequisite errors, both passed after an explicit scratch build of the unchanged weighted engine |

The seven resolution cases were retained after discovery; neither the target nor the earlier failures was erased. Generic binary64 quantiles cannot attain arbitrary CDF accuracy in sufficiently narrow intervals. Production promotion would need a stated supported precision domain or higher-precision/coordinate-enclosure API, with prospective validation. This stage does not claim universal sampler certification outside its tested domain. The new implementation refuses unresolved numerical integrals rather than removing posterior states.

High-precision references use100-digit incomplete-Gamma tails chosen to avoid cancellation; four checks also use independent direct scaled density quadrature. An initial reference that subtracted near-unit lower incomplete-Gamma values produced a false zero in a far tail; the reference was corrected to upper-tail subtraction and the initial failed log preserved. Subsequent narrow-coordinate failures motivated nearest-representable refinement and explicit resolution classifications. Tests and all failed-attempt resource charges remain available.

## Profile and decision

On deterministic n100 observations,20 sweeps took2.623CPU seconds for old Python, .03786 for old native and3.032 for v2 Python. The timings are short engineering profiles, not throughput estimates for long fits. The new Python kernel is about16% slower than old Python and about80 times slower than old native here. The n4 equivalents were .1021,.0284,.1125 seconds. Additional C++ work would be needed before practical large qualification with v2, but no defensible new prior passed the scientific gate; optimizing a non-advanced model is not justified in this stage.

The public permanent fixture file records the six old failures. Detailed oracles, transition logs, source/config hashes and attempt histories are included in compact stage evidence; original observations and populations remain in the historical archive/server tree. No sealed v1 outcome, sampler default or scientific result was corrected retroactively.
