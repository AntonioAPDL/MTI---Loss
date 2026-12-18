# Statements, applicability and second proof review

All theorem numbering refers to THEORY.pdf. “Proved” means the argument is
included in this research note; it is not a claim of independent coauthor review.

| Statement | Assumptions and proof | Candidate applicability | Limitations/adversarial check | Fixture / priority |
|---|---|---|---|---|
| Exact-content reduction (§1), proved | Continuous strictly increasing quantile; sliding retained mean brackets original mean | Continuous real/positive mixtures with finite moments | Whole atoms/whole inventory units need separate closed reevaluation | Partial moments and endpoint ties; standard trimming argument |
| Theorem 1, proved | Finite second moments, positive SD; centered Hilbert projection and Cauchy–Schwarz | Every mathematical design-A population a.s. | No uniform standardized bound near zero SD | Exact transport versus independent LP; coupling is second proof route; standard W2 facts plus centered MTI refinement |
| Theorem 2, proved | Uniform endpoint quantiles on compact starts, strictly increasing limit M, feasible recovery; eta=0 strict root bracket | Conditional if posterior W2 concentration and localization separately established | Gaps, artificial root boundary, ties and atoms require explicit qualifications; no global assertion without localization | Uniform tie law; sequential compactness versus Hausdorff sandwich; classical argmin tools assembled for MTI |
| Boundary/localization (§3), proved | Full real support/coercivity, or common known finite support endpoint plus continuous limit Q | Gaussian full-real and common-offset lognormal geometries | No W2 control of arbitrary extreme quantiles; no quantitative inverse density bound near lognormal lower endpoint | Exponential boundary optimum; analytic proof, not grid certification |
| Proposition 3, proved conditional bound | Verified objective sup error, Hausdorff feasible error, continuity modulus, growth and outside separation | Available only when such certificates actually exist | Estimated grid curvature is insufficient; code reports UNRESOLVED if separation fails | `location_bound` failure/success fixtures; value sandwich is independent route |
| Example 4, proved counterexample | Density 1+epsilon(2x-1) on [0,1], unique perturbed free optimum | Applies even to regular compact continuous limits | Argmin inner/Hausdorff, selector tilt, eta0 and zero indicator fail; width/price still converge | Registered epsilon sequence; closed-form inverse plus quadrature |
| Example 5, proved counterexample | Continuous-CDF separated exponentials with two separation rates | Demonstrates missing uniform-integrability problem | TV/density consistency insufficient; no new sampled failures | Analytic crossing exclusion and increasing-width body oracle; classical remote contamination adapted to actual MTI price |
| Conditional posterior mapping (§4), proved implication | Posterior concentration in W2 plus all deterministic hypotheses with high posterior probability | **Not established for A** | No BvM, root-n rate, frequentist credible-set calibration or discontinuous-event consistency | Chae et al. assumptions checked, not inherited |
| Physical moments (§5), derived | Finite Gaussian/lognormal components; correct support and Jacobian | New query functions, exact analytical formulas | Floating kernel implementation not outward rounded; extreme cancellation unqualified | Independent density quadrature, high-precision tail probability, affine/Jacobian checks; standard identities |
| Restricted hierarchy/Proposition 6, proved | Proper global Gaussian, kappa,a,b>0, bounded upper v, lower limit 0 | Analytical design A in each domain | Mathematical propriety/all moments do not imply practical adequacy or asymptotic posterior tail tightness | Independent multivariate-normal marginal quadrature; 60-digit moment integrals; inverse CDF |
| Positive variance floor obstruction (§5), proved | v>=vmin>0 in Gaussian/lognormal mixture | Applies to historical restrictions; removed in A | Removing obstruction is not proof of full KL/W2 posterior consistency | CV inequality and SD/W2 lower bound; Jensen plus standard moment bounds |
| Residual interval/event bounds (§6), proved | Actual posterior residual decomposition, valid retained enclosures and omitted first/second bounds | Exact algebra utility only; no posterior draws generated | Does not turn point floats into certificates; low-mass division unresolved | Exact rational finite-law oracle, negative first moments, ties, zero-mass rejection |
| Posterior residual risk (§6), derived | Actual occupied Dirichlet reconstruction, globals conditioned, prefix stopping independent of unseen atoms | Future infinite-DP reconstruction, not finite blocked last-stick=1 | Prior expected stick mass is not arbitrary posterior control; Markov bounds may be costly | Mathematical derivation; no per-draw stochastic claim |
| Proposition 7, proved | Finite positive variance, eta>0, c<1 | Width/price/endpoints posterior first moments under finite predictive second moment | eta=0 width/SD envelope false; no endpoint uniqueness | Chebyshev plus indicator covariance; explicit separated-uniform counterexample |
| Alternative B (§7), derived, not advanced | Normalized bulk/GPD splice; shape below 1/4 with margin, tail scale/threshold integrability | No implemented/fitted candidate B | No justified independent threshold/tail-frequency prior or regular-variation application | Beta-integral moment formula; Cabras/Fuquene/Tokdar precedents |

Independent second routes completed in-session: projection/coupling; compact
subsequence/value sandwich; integrated cluster target/multivariate Gaussian
quadrature; moment recurrence/direct physical density quadrature; full partition
target/conditional CRP ratios. Exact n=4 enumeration checks stationary random-scan
transition and detailed balance without drawing a chain. No independently
calibrated production sampler, continuous global optimizer certificate or SBC is
claimed. Human review is still a scientific publication step.

Failed attempts retained: the first software run lacked a fresh test-output
directory for two old tests; an exact flat-uniform objective was evaluated by
subtraction and produced -1.11e-16 price. The runner now creates prerequisites
and the exactly flat law uses its analytical width c. No test tolerance or
scientific result was changed. Logs and CPU charge are retained.
