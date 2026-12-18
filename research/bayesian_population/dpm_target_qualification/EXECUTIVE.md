# Target-aware population research: completed theory and engineering

The useful result is a clearer mathematical account of which MTI targets can
be inferred stably, with tested analytical building blocks for a future model.
There is **no new evidence of DPM benefit or underperformance**: the author
explicitly limited this stage to theory and engineering, and all new stochastic
phases have zero datasets. The main article, Stage16, BB defaults and all previous
research remain unchanged. Engineering integration does not adopt a new method.

## What was learned

**Width and price need weaker assumptions than endpoint and contact inference.**
The proof note establishes W2 bounds for mean, SD and fractional retained means,
including a sharper centered-displacement bound. On a properly localized start
domain, continuous strict quantiles and feasible recovery give convergence of
constrained minimum width and paired price. A unique isolated optimum gives
endpoint consistency. Positive known lower support boundaries and full-real
tail coercivity are handled explicitly; exact zero allowance requires a root
bracket. Support gaps, atoms and whole-unit reports need separate treatment.

These are conditional results. They do not prove posterior W2 concentration for
a new DPM, establish BvM/credible-set calibration or remove first-contact
nonregularity. The source/assumption/fixture table and independent second proof
routes make those limits reviewable. The general Wasserstein and argmin tools
are classical; no broad novelty claim is made.

**Several tempting stronger claims are false.** Perturb a uniform density on
[0,1] to 1+epsilon(2x-1). Width and price converge, while the free-optimal set
collapses to its rightmost member. At c=.9 the critical allowance approaches
.173205 even though the limiting uniform law's critical allowance is zero.
An arbitrary selected signed tilt can jump, and the zero-price indicator is
discontinuous. A second continuous-law example has vanishing density/TV error
but nonvanishing moment/MTI-price error from remote mass. These are actual
analytic MTI profiles, not simulated illustrations or hypothetical optimizer
surrogates. The supplied figure and exact global body-window exclusion show
the distinction.

**The earlier lower variance cutoff restricts the approximation class.**
Gaussian mixtures whose component variances are at least vmin cannot approximate
populations with smaller variance in W2. Positive lognormal mixtures inherit a
minimum squared CV of exp(vmin)-1 relative to the known offset. Analytical
design A therefore removes the positive lower cutoff, retains a proper
inverse-gamma density near zero and bounds upper component variance.

The new hierarchy has Gaussian global location and weaker singleton shrinkage
than historical fixed kappa=2. Propriety and finite predictive/population moments
are proved and checked with independent integration. This is a mathematical
proposal on declared model coordinates, not independently elicited physical
knowledge. Positive A has E Y²=23.1841 and E Y⁴ about **1.95 million**. This is
finite, but cannot be declared plausible without external scale/tail constraints.
Historical priors remain unchanged; no outcome-based tuning or new ablation study
was conducted. No new sampler or production fitter was introduced.

**Residual mass alone is inadequate.** The note derives first/second moment,
variance, retained mean and nonlinear success-event bounds for the actual
posterior residual population, and an associated W2 bound. Code uses exact
rational enclosure algebra conditional on valid input bounds. It does not
mislabel floating kernel values as outward-rounded certificates. The prior
expected stick residual is not a generic posterior blocked-sampler error bound.
Occupied Dirichlet weights and conditional residual DP must be treated correctly.

## Evidence and progress

| Workstream | Completed outcome | Scientific limitation |
|---|---|---|
| Stability/negative examples | Editable TeX/PDF, proof review, theorem matrix, deterministic figure | Conditional mapping; prior-specific consistency and human priority review open |
| Design A | Full real/positive hierarchy, normalized target/moments, conditional algebra and model card | No external plausibility gate; not practically qualified |
| Alternative B | Normalized bulk/GPD splice and moment restrictions reviewed | Not advanced: no independent threshold/tail-frequency justification |
| Software | Independent transport/density/high-precision/partition oracles and required regressions | Finite fixtures do not establish MCMC mixing or statistical adequacy |
| Stochastic qualification, SBC, mechanisms | **NOT RUN, R=0** | Explicit author restriction |
| Pilot and confirmation | **NOT RUN, R=0 in all 12 anchor cells** | No reliability, width or calibration claim from this stage |
| Preservation | 562 tracked files' bytes/modes, Stage16, both companions, 62,920 manifests / 210,834 payloads verified; prior archive hashes verified | Previous adverse outcomes and unqualified targets retained |
| Delivery | Separate opt-in namespace, evidence, private incremental archive with offline Git recovery | No raw archive duplication, public raw data or copyrighted source PDFs |

The final checks comprise 104 existing and 26 new top-level tests. Initial failed
attempts and prerequisites are retained in evidence. The host's missing ASan
runtime is reported explicitly, along with the separate UBSan outcome. Proof,
main manuscript and supplement compile in scratch; protected sources/PDFs remain
byte-identical. Test counts are software evidence, not an argument for model
adequacy or favorable posterior coverage.

Historical evidence still matters. The old 192 datasets contain 16 per cell;
16/16 successes has a two-sided 95% exact lower bound only .7941. The four
approved n100 split decisions failed the mean condition; backups succeeded.
Below10 had an observed remote point but severely suppressed posterior SD and
remote mass, so a missing-tail sampling argument alone cannot explain it.
Multiple model features changed together previously, and causal attribution
remains unresolved. Millions of correlated represented posterior draws add no
independent dataset precision. Full-functional inference stays unqualified.

## Decision and useful next work

Under the brief's A–F scheme, practical model A is **A: unjustified for current
application qualification**, while population/functional computation is **B:
unresolved**. Neither classification says all DPMs fail. There is no qualified
pilot/confirmation and no C–F scientific claim. Stop at the author-specified
boundary with zero active/queued scientific workers. The exact engineering CPU
total, commit/archive paths, hashes and environment are in the final evidence
receipts and HANDOFF; the cap is 2 CPU-hours and stochastic allocation is zero.

Proceed with coauthor review of the main article and of this separate proof
note. Further fitting should wait for a genuinely supported physical domain and
prior predictive bounds. If those cannot be supplied, closing the opt-in DPM
track is scientifically reasonable and should not delay the article. If they
can, a separately authorized project must first validate a correct posterior
sampler, own-model SBC and residual/functional accuracy, then run a new paired
pilot and power a genuinely independent confirmation. Do not reuse old outcomes
to select a winner, relax numerical gates, pool difficult laws away, or infer
matched reliability from a common floor.
