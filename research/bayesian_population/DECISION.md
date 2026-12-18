> Historical first engineering decision, retained without erasing failures.
> The bounded follow-up is VALIDATION_DECISION.md and VALIDATION_REPORT.md.
> Its exact-support audit narrows the archived DP endpoint diagnosis; original
> defaults and scientific gates are unchanged.

# Engineering delivery and scientific decision — 17 December 2026

**Core engineering checks: PASS (21 tests). Study-grade engineering gate:
UNRESOLVED. Scientific verdict: NOT EVALUATED for every target and law.**

The author selected “Finish engineering and document the resource gate.”
Development and confirmation remain unrun. No confirmation lock exists, no
production allocation is approved, and nothing is promoted into the main paper.

1. **Is this a correct proper Bayesian population implementation?** The fixed
   predata DP and bounded-variance Gaussian/lognormal mixture constructions
   are proper, their conditional algebra and small independent checks pass,
   and actual population draws are retained. This supports the implemented
   mathematical contract. It does not establish trustworthy K20 posterior
   functionals: two n100 state gates fail after 8,000 draws per chain; K40
   target stability is unresolved; the direct-DP optimized paths fail tighter
   truncation checks. Thus a study-ready BNP implementation is not yet verified.
2. **Are there regular or nonregular inference gains?** Not evaluated. Every
   functional law has R=0. No width, endpoint, price, coverage or interval-length
   advantage over BB or direct DP is supported. Contact and tied optima remain
   distinct inferential problems, without a new calibration theorem.
3. **Do the results justify the priors and mixture assumptions?** Not yet.
   Bounded variance guarantees finite first/second/fourth prior predictive
   moments, but the positive primary fourth moment is about 1.18e17. The
   prior-draw tail summaries and stronger/weaker alternatives are engineering
   evidence; posterior sensitivity and remote-tail recovery are untested.
   Increasing K does not itself demonstrate adequate mixing or stable targets.
4. **Does joint reporting improve at compatible reliability?** Not evaluated.
   All 42 method-law rows have R=0. DPM-common versus BB-common, DP-common,
   Strict and Dense comparisons are all unavailable. A common .95 reliability
   floor, paired width reduction and paired reliability noninferiority would
   require separate evidence. No frozen adverse result has been replaced.
5. **Is the computational burden acceptable?** Undecided and substantial.
   Four measured fixtures project 1.31–5.65 serial hours per full 4,000-draw,
   13-solve-per-draw path, from 16 timed solves per fixture. Those are forecasts,
   not measured complete runs or bounds for unmeasured populations. A naive
   range for 512 DPM development fits is roughly 670–2,900 CPU-hours, before
   chain extension, other models and operational fits. No CPU allocation or
   concurrency budget has been approved; expansion is closed.
6. **Optional engine, primary default, or defer?** Retain as an experimental
   optional engineering implementation and defer scientific adoption. No
   supported gain and no default recommendation. Main-paper coauthor readiness
   from the prior revision is unchanged; this extension is not ready for paper
   integration. No proposed adoption paragraph is supplied.

The code, protocol and audit are reviewable now. REPORT.md and report.tex give
scope and algorithms; evidence/claim_evidence.csv maps claims to records;
evidence/test_matrix.csv separates passed tests from unresolved gates.
ARTIFACTS.md identifies exact replay/build commands and archived parameters.

A later session should first independently diagnose the DP tiny-mass optimizer
instability and mixture state mixing, without tuning for study outcomes. It
would then need trustworthy full W/price/q diagnostics, K/tolerance/prior
sensitivity and a measured resource decision. Only an explicit new approval
could open the complete registered development panel, followed by a committed
confirmation lock and an affordable prespecified tier. The current handoff
contains no automatic command that bypasses those requirements. Gamma kernels,
finite mixtures and continuous decision menus remain deferred alternatives.
