# Stage B.1 advisor report and decision

The registered generic prior characterization is complete. **No application
prior is justified in either domain.** Independent scale, plausible population
variation, rare-frequency/separation, measurement error, tail-contribution bounds
and acceptable prior exceedance probabilities remain unknown. This is an
elicitation gap, not a rejection of A on arbitrary numerical cutoffs.
The main MTI paper and frozen Stage A work can proceed independently.

## Executive results

| Item | Actual result |
|---|---|
| Independent prior populations | 6,144: 2 domains × 3 frozen priors × 2 banks × 512 |
| Separate timing pilot | 32 populations; never pooled with the banks |
| Registered functional subset | 768; 764 refined approximations, 4 unresolved |
| Population failures / residual tolerance failures | 0 / 0; all IDs retained |
| Conditional constrained/free width gap criterion | 14 / 768; **not a price-precision qualification** |
| Formal numerical certificates | 0; endpoints, contact and exact-zero events unqualified |
| Conservative mean precision checks | 0 / 60 met registered meaningful-scale criterion |
| Deterministic conditional grid | 1,008 rows: 882 valid, 126 inapplicable singleton-scatter cases |
| Conditional contrasts | 36 rows: 6 baseline, 3 no-change controls, 27 substantive one-factor changes |
| Hypothetical frequency/separation rows | 12, deterministic algebra only |
| Fresh distinct tests | 82 passing: 57 new, 25 applicable historical checks |
| Posterior fits, MCMC, SBC, stochastic mechanisms, scientific pilot/confirmation | All zero; scientific R=0 |

The candidate is unchanged target-analytical-A-v1. Original and fixed are
descriptive historical references, never candidates in an output-driven search.
Every population has one shared g, independent conditional atoms and infinite
DP sticks with a visible remainder. Prefix refinements are the same population,
not new independent draws. Coordinates are generic o=0,s=1; no application
reference scale was inferred from old results.

## What the prior implies

| Domain / prior | Predictive E[Y²] | Predictive E[Y⁴] | E[within-population variance] |
|---|---:|---:|---:|
| Real A | 4.623853 | 65.174312 | .374312 |
| Real original | 4.623853 | 65.174312 | .374312 |
| Real fixed | .182927 | .164634 | .152439 |
| Positive A | 23.184108 | 1,950,222.475 | 6.800575 |
| Positive original | 202.368793 | 1.1836244e17 | 144.424914 |
| Positive fixed | 1.533944 | 133.694828 | .276505 |

All polynomial predictive moments are finite under the actual bounded-variance,
Gaussian-global hierarchy. This also implies almost-sure population moment
finiteness. It does not establish external plausibility, posterior consistency,
sampling reliability or superiority. The predictive distribution averages over
unknown populations; it is different from a typical within-population
distribution. Real A's predictive variance 4.624 and expected population variance
.374 answer different questions.

The positive fourth moment is especially sensitive to rare populations. For A,
the two bank arithmetic estimates were 4,582 and 388,151 against the analytic
expectation 1,950,222. For original they were 4.12 million and 1.70 million
against 1.18e17. Exponential tilting of the global Normal shows why: the fourth
moment reweights positive A's global center toward four global SDs above zero.
Large finite moments, and smaller moments under fixed, are not independent
elicitation evidence. Raw moments are also unit-dependent.

Conservative, multiplicity-adjusted mean intervals use analytic moments through
order eight and a stopping-safe expected-prefix-bias bound. All 60 registered
mean criteria remain unresolved at the chosen precision. This is a statement
about these bounds and this fixed budget; it is not an impossibility claim.
Exact-rank quantile intervals and bounded-query tail/absence intervals are
reported separately for every prior/domain/bank. Pooled plots are descriptive.
No post-output sample-size expansion was performed.

Tail probability, signed first, absolute first, raw second and centered variance
shares are distinct. E[(1-p_F)^n] for n=100,500 is evaluated over populations;
it is not (1-E[p_F])^n. Small mass alone does not control omitted moments.
Per-population conditional Markov risk is 1e-4 across registered checkpoints
and moment orders; it is not a simultaneous guarantee over all 6,144 draws.
Outer uncertainty accounts for that exception allowance. Ordinary floating
kernel evaluations still prevent formal outward certificates.

## Numerical honesty and retained failures

The first complete summary correctly refused 48 reversed quantile brackets
and two unordered bounded tail-ratio intervals. Another 134 raw quantile
points lay outside their tiny original brackets. All original records remain
unchanged. A deterministic review of all 49,152 queries on exactly the same
prefixes used the already registered 2e-12 CDF budget: no new populations,
priors or tolerances. Maximum checked inversion residual was 2.021e-14;
no reviewed quantile remained unresolved. This is conditional numerical
accuracy, not a proof of a uniform CDF evaluation error bound.

The two ratio cases use the entire structural [0,1] interval in summaries.
Their original point values slightly above one remain visible; no narrow
clipped interval or precise pass was substituted. Four selected functional
records remain unresolved. Objective precision does not imply accurate
endpoints or contact/zero-event classification.

The first independent eighth-moment quadrature missed a sharp historical
positive boundary layer. Analytic stationary points and derivative-scale
partitions repaired the independent Gamma-coordinate oracle before bank
launch, without changing priors or tolerances. A test fixture omission later
caused one error; the complete fixture passed. Failed logs and resource charges
remain. Initial historical regression tests created four new diagnostic
directories in an old default namespace; their exact new files were relocated
with SHA receipts into B.1, and environment routing was fixed before import.
No pre-existing research file was overwritten. See TEST_REPORT.md.

## Gate and model decisions

| Gate | Verdict | Scope / next permitted action |
|---|---|---|
| G0 | PASS | Registered isolated additions, allocation and protected baseline |
| G1 | PASS | Mathematical/generator fixtures under stated assumptions; human proof review remains appropriate |
| G2 | NOT ESTABLISHED | Obtain independent application facts before claiming a candidate |
| G3 | UNRESOLVED, target-specific | Full generic banks complete; all 60 conservative mean precision checks unresolved |
| G4 | UNRESOLVED | 764 approximations, 4 unresolved; 14 width-gap checks, zero formal certificates |
| G5 | PASS, limited scope | Conditional algebra and prospective rationale only; B.2/B.3 NOT RUN |
| G6 | Separate delivery receipt | Delivery verifier checks tests, PDFs, preservation, resources; exact remote readback recorded after push |

**Both domains: GENERIC MATHEMATICAL CHARACTERIZATION COMPLETE /
APPLICATION UNJUSTIFIED**, with numerical and Monte Carlo limitations above.
There is no uncertainty-qualified rejection against elicited bounds because no
such application bounds exist. There is also no application-ready candidate.
No posterior or comparative scientific result was produced here.

The conditional NIG singleton global weight is .2 for A versus 2/3 for fixed.
This is conditional on a hypothetical cluster and g. It cannot diagnose
marginal allocations, posterior global location, cluster weight, exploration
or the cause of an old failure. Historical reference differences change several
features at once. An extreme can be legitimate material or error; preserving
each extreme is not an automatic objective.

## Decision and next session

Recommendation (i): obtain the expert information in ELICITATION.md and retain
this generic characterization. Do not tune to historical outcomes, simulate
replacement priors, increase N after seeing results, or start posterior jobs.
If independent domain facts support one frozen candidate, propose a separate
B.2 protocol: numerical targets, sampler correctness, independent precision,
own-model SBC, controlled mechanisms and external checking, in that order.
The later B.3 comparison requires a new paired pilot and independently powered
confirmation. MECHANISM_DESIGN.md specifies prospective cells, gates and limits.
No posterior ETA can be inferred from prior-generation timing.

The advisor PDF is artifacts/PRIOR_REPORT.pdf; the proof note is
artifacts/PRIOR_THEORY.pdf. README.md supplies exact replay and handoff commands.
The compact evidence package contains all population IDs and target summaries,
separate bank uncertainty, analytic/conditional tables, tests and delivery
receipts. Raw checkpoints remain private at the stated run root.
