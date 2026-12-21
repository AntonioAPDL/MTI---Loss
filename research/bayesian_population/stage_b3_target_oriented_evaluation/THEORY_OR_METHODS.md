# Notation, source and claim crosswalk

Frozen hierarchy and invariance proof: ../stage_b2_posterior_tail_diagnosis/
MODEL_AND_THEORY.md; conditional-theta RB proof: ../stage_b2r_precision_tail_diagnosis/
THEORY_ADDENDUM.md. The B3 emissions module directly imports that implementation;
no second sampler or estimator. B2 posterior.Sampler is the same source object.
Known-partition oracle fixes allocation and updates g by the same valid auxiliary
v/g conditional composition; constant partition count is structural.

mu=E_FY, M2=E_FY², SD=sqrt(M2-mu²). In emissions.LINEAR order is
mu,M2,tail_mass,tail_M1,tail_M2,C,A. Tail inclusion Y>t, interval inclusion
L<=Y<=U in physical units; positive values are actual lognormal moments.
FULL order includes SD and standardized D=(A/C-mu)/SD, centered tail-variance
share, definite/possible q indicators and mean-log data-bin score. Event is
C>=.9 and abs(D)<=.1 from ONE coherent F. Raw displacement=SD*D where reported.
Zero content/variance or nonfinite arithmetic fails explicitly, never clipped.

RB integrates theta conditional on occupied v,partition,actual g; same-g base
expectation and counts weighted n_j/(n+alpha). Nonlinear SD/D/q, quantiles,
score and ranks use actual full-population draws. Four inner populations share
occupied atoms but independent group/inner RNG; grouped means and indicators
are diagnosed over outer time, not4 times as many independent states. Prior
g-shape independence does not survive data conditioning. Old inner variance
proof and risk formulas reused without a new theorem.

For missing/ambiguous rank intervals [l,u], ECDF lower=#(u<=t)/N and
upper=#(l<=t)/N. Evaluate both sides of jumps. The inherited ks_bounds function
returns conservative lower KS and exact maximum over interval choices; tests
independently enumerate finite-grid toys. Compare both with same N32 reference.
Uniform finite-rank jitter assumes exchangeability; MCMC spacing does not prove
it. Data-dependent score uses model bins z_i+/- .1 identically for truth and draw.

Working chain/block MC bands, event3MCSE, ordinary floating margins and
conditional residual L1 bounds are computational assessments, not exact
probability/coverage certificates. State warning attaches to conditional target
qualification; no full posterior convergence, practical prior adequacy or
frequentist reliability follows. Fixed actions have fixed widths: no optimized
width/tilt, endpoint/contact UQ or superiority inference. No new W2/L2 result.
