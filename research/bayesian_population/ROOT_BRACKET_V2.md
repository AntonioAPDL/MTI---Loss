# Native shift-root bracket correction

The first full numerical-only heavy n500 extraction retained eight failed draws
(1412, 1625, 1656, 2003, 2075, 3140, 3784, 3895). Independent references solve
all eight. Instrumented original C++ shows the shift residual already satisfies
the registered 2e-13 SD tolerance, but a fixed probability-radius 1e-13 bracket
near u=1-c gives an overly wide physical endpoint enclosure. For draw1412,
u=.099999064307284, residual=6.37e-17, while the fixed-radius width variation is
about 2.48e-6. The routine exhausts iterations rather than returning a false pass.

Correction: try successively smaller local radii, checking actual displacement
signs on BOTH bracket endpoints each time. Accept only when the original shift
residual and original physical width-error bound both pass. No content, mean,
objective, quantile, resource or posterior tolerance is relaxed. If shrinking
loses the sign bracket, keep iterating or fail explicitly. General search,
original priors/sampler/defaults and independent original-unit audits remain.
This is a numerical bracketing correction, not stochastic procedure tuning.

The old 4,000-draw failed extraction and sensitivity records stay immutable.
Require replay of every failed population against stored references, a tighter
tolerance subset, native/core regressions, and a new separately identified full
bank extraction before reporting a numerical fix. Even a numerical pass cannot
qualify the already failing DPM posterior. No extra data or chains are generated.

The first correction replay passes its ordinary numerical call but stops at
the 100-times tighter call. The next adjudication records these as separate
gates: original-standard success may be reported only if all saved reference
checks pass; tighter-call errors remain UNRESOLVED and are never called a pass.
No further tolerances or kernels are tuned to pass the tighter experiment.
