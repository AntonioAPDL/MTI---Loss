# Development amendments

No confirmation lock or confirmatory observations exist.

1. The independent closed-mass/LP test exposed one-ulp endpoint conversion in
the new affine wrapper. The wrapper now returns the exact original atom value.
The frozen kernel, original outputs and source bytes were not changed.

2. The installed posterior diagnostic summary did not include MCSE by default.
The R adapter now requests rhat, bulk/tail ESS and mcse_mean explicitly. Initial
benchmark evidence is retained rather than treated as a passing diagnostic.

3. Initial proper positive reference prior (global SD 2, v_max 4) has analytic
prior predictive E X²=2.23844e15 and E X⁴=1.78154e77. Finiteness is insufficient
for a sensible unit-anchored reference. Before any development or confirmation,
make one prior-predictive amendment for positive support: global SD 1, v_max 1;
other parameters unchanged. Real-support primary prior is unchanged. Prespecified
positive sensitivity spans are weaker (SD 2, v_max 4, the original reference)
and stronger (SD .75, v_max .64). The change uses analytic prior behavior, not
coverage or decision success; no such study outcomes have been generated.
These are development priors, not elicited scientific priors or a promoted
default. Bounded within-component variance may require more components for
broad log-scale densities and can affect unseen-tail inference. The original
seed/protocol commit and original prior/benchmark artifacts are retained.

4. Profiling motivated batched safeguarded Newton quantile inversion with
CDF/SF tail evaluation and deterministic global-cell refinement. Independent
quadrature, dense-grid/multiple-basin and tolerance checks are rerun. A numerical
gap is never promoted to a formal exact certificate.

5. DP refinement now uses a separate deterministic stream per draw, preserving
its top weights and atom prefix under tighter stopping tolerances. The 1,000-
draw signed-fixture rehearsal still fails the functional refinement gate:
maximum scaled L/U/W/price change 0.4961605194 versus tolerance 1e-6. Small
omitted mass/moments do not certify optimizer stability. The frozen kernel
uses fixed floating-point breakpoint tolerances; no claim of an exact new
DP-functional posterior survives this failure. Root cause and a compatible
high-precision weighted solver remain unresolved. No frozen code is changed,
no atom deletion or tolerance relaxation is used to manufacture a pass.

6. Delivery review added explicit terminal-stick gating and stale source/config
scoring rejection. Guard unit tests use a clearly identified diagnostic stub
to isolate the terminal guard; this is not posterior convergence evidence.
The full suite and independent posterior diagnostics remain separate records.

7. The author selected “Finish engineering and document the resource gate.”
No development or confirmation datasets are authorized in this delivery.
The registered schedules remain dry runs, confirmation tier unselected and
lock absent. This is an engineering delivery with an unresolved study gate,
not completion of the proposed scientific experiment.

## Computational validation v1, 17 December 2026

The author authorized bounded theory, profiling, compiled opt-in solvers and
diagnostic repeats, plus a safe engineering-only main release. The prospective
VALIDATION_PROTOCOL_V1.md and computational-validation-v1.json preserve all
original evidence and streams. PRIOR_SENSITIVITY_V1.md and COLLAPSED_BLOCK_V1.md
predeclare the only added prior/transition diagnostics; no favorable model was
selected or promoted. DETERMINISTIC_TARGETS_V1.md uses the existing manuscript
equation eq:cs to distinguish mathematical constants from failed empirical
ESS. The diagnostic exceptions change no stochastic target or scientific gate.

The exact weighted audit separates endpoint tie selection from objective error,
without replacing the historical default. The resource governor and immutable
block/schema records make expansion explicit. One original regression attempt
aborted inside the LP dependency; the rerun pins HiGHS to one thread to honor
the existing resource ceiling. Failed logs are retained. New report/decision
files supersede only the engineering assessment, not PROTOCOL.md or config.json.
No manuscript, Stage16 checkpoint, companion source or original evidence is
rewritten. Development/confirmation remain R=0 and E5 is deferred.

The initial full native extraction exposed eight over-wide local root brackets,
not failed original-unit constraints. ROOT_BRACKET_V2.md retains both sign checks
and all tolerances while shrinking those brackets adaptively. Registered-accuracy
replay passes; four extreme 100x-tightening calls remain unresolved. Both corrected
4,000-population banks pass numerical extraction and fail posterior diagnostics.
Two cost-export attempts exposed nonfinite unconstrained control metadata; portable
JSON now encodes infinity explicitly and still rejects unexplained NaN. All failed
logs and first runs remain in the versioned raw record. No failed draw is dropped.
