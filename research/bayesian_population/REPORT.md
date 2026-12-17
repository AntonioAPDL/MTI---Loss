# Bayesian population models and MTI functional inference

Engineering report, 17 December 2026. This document concerns the isolated
`research/mti-bayesian-population` branch. The exact engine commit, source
hashes, configuration digest and independent seed schedule are recorded in
`evidence/provenance.json`. The source/protocol commit is `4f1cc33`; the engine
commit is `cad6646`. The manuscript baseline is
`00abac6d46cbd809d3f3a461167c74785f5d095d`.

**Verdict: 21 core engineering tests pass; the study-grade engineering gate is
unresolved. Development and confirmation are not evaluated (R=0).** The author
selected bounded engineering and a documented resource gate. No scientific
comparison, model promotion or new manuscript revision follows from this work.

## Question and scope

Does a proper Bayesian population model improve inference on the same
mean-constrained, exact-content interval functional, or improve a closed
reported action's joint content/mean reliability at a compatible width cost?
These are separate questions. A posterior on distributions, its pushforward
through an optimizer, an expected-loss Bayes action and a repeated-sampling
protection procedure need not have the same behavior. No extra interval loss
is multiplied into the population likelihood.

The baseline contains the completed Stage 17 revision and two later Overleaf
commits (one changes only run16/build.sh's mode). All 105 tracked paper/run16
files match the preflight byte map; frozen.sha passes; the baseline tree diff
is empty. RQR-GIBBS is read-only at 150a7b7d8da2ebba61fed66674c8a044e550c33d;
MTI-EXTENSIONS is read-only at 488d072507f977362ba6c2890e02692e81df9d72.
Their working trees remain clean. No old data, frozen seed stream or frozen
result was used to choose the new procedure. Historical Stage 10/15 numbers
in the author brief are context; the missing Stage15 report was not reverified.

## Mathematical and computational contract

For a draw F with finite mean mu and positive SD sigma, the target retains
content c=.9 and constrains the retained mean to mu plus/minus eta*sigma.
The registered eta grid is 0,.03,.05,.08,.10,.12,.15,.20,.25,.30,.40,1, with a
separate unconstrained solve at infinity. An absolute epsilon may be used
instead; callers cannot supply both. Each result returns L, U, width, signed
displacement, fractional mass, closed mass, feasible tilt, active/tie status,
objective gap, draw lineage and numerical status. Price is the width increase
over the unconstrained optimum on the SAME draw. Scalar posterior median width
is distinct from width of coordinate-median endpoints. Intervals are pointwise
scalar credible intervals, without simultaneous or nonregular calibration claims.

Weighted laws collapse exact ties and allow fractional boundary allocations.
Closed decisions include the entire endpoint atoms. The unchanged frozen C++
kernel supplies weighted solves through a new affine wrapper. Independent LP
enumeration exposed a one-ulp roundtrip that could exclude a whole boundary
atom; the wrapper now returns the original atom bit patterns. This fixes that
specific defect without amending frozen code. Very small DP weights expose a
separate unresolved stability issue; fixed breakpoint tolerances in the kernel
mean that extending an atom bank does not certify optimized endpoints.

For continuous mixtures, mass and first/second moments are analytic Gaussian
or affine lognormal expressions with CDF/SF tail subtraction. Quantiles use
bracketed inversion, without silently clipping probabilities. A slice starting
at u has endpoints Q(u), Q(u+c), and mean M(u). M'(u)=[Q(u+c)-Q(u)]/c>0 brackets
the feasible starts. The width curve can have multiple minima. Global cell
refinement uses w(u)>=max(0,Q(a+c)-Q(b)) for u in [a,b], rather than unimodal
local optimization. Reported gaps are floating-point numerical gaps, not formal
interval-arithmetic certificates. Budget exhaustion remains unresolved. Tests
compare multiple basins to an independent dense grid and local refinements.

BB uses independent normalized exponentials, following Rubin (1981; see the related-method table). The proper direct DP uses
Dirichlet(kappa,1,...,1) observed/base weights and independent fixed-base DP
sticks. Kappa=1; bases are Normal(0,2^2) for real support and Lognormal(0,1)
for positive support in declared units. For omitted actual mass r, Markov
bounds on absolute first and second omitted moments are 2r E|Y|/risk and
2r E[Y^2]/risk. Each draw uses risk 1e-8, mass tolerance 1e-12 and absolute
moment tolerance 1e-8. Retained atoms are normalized, explicitly approximately;
closed feasibility carries conservative moment/mass brackets. Summed risks
are reported for a check bank. Optimizers require a separate refinement test.

The DPM is a finite last-stick Gaussian mixture on the measurement or log
scale. It uses fixed alpha=1, K20, proper global location and bounded component
variance v. With k=k0+n_j, allocated mean xbar and sum S of squared centered
observations, the collapsed update is

    mbar=(k0*g+n_j*xbar)/k
    a=a0+n_j/2
    b=b0+S/2+k0*n_j*(xbar-g)^2/(2*k).

Draw v from IG(a,b) on the original bounds, then m|v from N(mbar,v/k). The
global g conditional has precision s0^-2+k0*sum(1/v_j) and canonical mean
constant g0/s0^2+k0*sum(m_j/v_j). Sticks use Beta(1+n_j,alpha+later counts).
Allocations use log-sum-exp, with actual parameter draws retained; no ECM/MAP
substitute. Positive densities include their Jacobian. This derives from the
MIT-licensed reference sampler, whose mean(y)/var(y) defaults are empirical
Bayes and whose unbounded log variance does not ensure finite exponential
prior moments. AUDIT.md and provenance.json identify source and license hashes.

## Priors and independent engineering evidence

Primary real prior: g~N(0,2^2), k0=.25, a0=3, b0=.25, v in [.0009,4]. Positive
primary: global SD 1 and upper variance 1, other parameters unchanged. Anchors
are one and offsets zero in declared units, without sample-based scale fitting.
The positive primary was amended once from SD2/vmax4 using analytic prior
predictive moments before development. Stronger SD.75/vmax.64 and weaker
SD2/vmax4 are sensitivity references; the weaker real prior equals its primary,
so these are only two distinct real prior specifications.

Bounded v makes analytic predictive moments 1,2,4 finite. For positive support,
the jth raw moment is anchor^j exp(j*g0+j^2*s0^2/2) times
E_v exp[j^2*v*(1+1/k0)/2]. Primary positive moments are 2.32783, 202.369 and
1.18362e17; original/weaker positive moments are 14.0658, 2.23844e15 and
1.78154e77. Finiteness is not elicitation or evidence of unseen-tail recovery.
There are 128 prior draws for each of six prior/domain rows (768 total).
The report plots analytic fourth moments alongside prior Q(.999) summaries;
a small prior sample can miss events driving very large moments.

The complete 21-test suite passes in 37.550 seconds. Its independent references
include enumerated boundary-allocation LPs, density quadrature, finite-difference
loss gradients, multimodal global optimization references, truncated-IG density
quadrature (including underflow cases), a one-component analytic posterior,
3,000 direct-DP fixed-interval Beta/moment identities, BB seed replay against
the frozen export and unchanged Strict/Dense/Trim1/Range action wiring. Guards
cover independent check banks, dependent-draw declarations, corrupt and stale
artifacts, terminal-stick rejection and no fitting during aggregation. The
terminal guard test isolates its logic with a diagnostic stub; it does not
supply convergence evidence. All 14 population oracles pass independent
mass/partial-moment quadrature checks. See test_matrix.csv and oracle_checks.csv.

A small exact-prior K1 diagnostic uses 12 datasets per support (24 total),
n=8, four chains, 200 warmup and 200 retained per chain. All 24 state checks
pass; 48 mean/CDF rank records are retained. Correlated draws and the small
panel prevent treating ranks as a general calibration certificate for K20.
No frequentist fixed-law inference conclusion follows from this prior check.

## Unresolved posterior and numerical gates

Four engineering fixtures use normal/heavy laws at n100/n500 with engineering
streams, four chains, 1,000 warmup and 1,000 retained draws each. Two n500
state checks pass. Both n100 state checks fail. The prescribed deterministic
doubling to 2,000, 4,000, 8,000 retained per chain still leaves normal population
SD Rhat=1.024788, bulk ESS=141.35, and heavy SD Rhat=1.047540, bulk ESS=57.90.
Thresholds are Rhat<=1.01 and both bulk/tail ESS>=400. Heavy mean also has
Rhat=1.017246. These are computational gates, not evidence against a model's
statistical performance. Full width/price/joint-q chains have not passed.

For n500, K20 maximum terminal weights are .00018537 (normal) and .00351971
(heavy); the latter exceeds .001. K40 reduces these to 6.70e-11 and 1.79e-8,
but its state gates still fail: normal CDF Rhat=1.012493; heavy SD/CDF
Rhat about 1.01328. Sixteen width timing draws per law cannot establish
posterior W/price/q stability. No K40 promotion follows from a smaller last stick.

Two full weighted-path rehearsals use a deterministic 21-point signed fixture,
not study samples. Each engine retains 1,000 draws with 12,000 path rows.
BB passes its numerical checks. DP fails 100-fold tighter moment-truncation
refinement: maximum scaled L/U/W/price changes .4961605194 (initial record) and
.3768949013 (sealed release record), compared with tolerance 1e-6. Per-draw
streams preserve atom prefixes under refinement. Small discarded moments
alone do not stabilize optimized atom endpoints. Its fixed-interval DP identity
checks remain useful, while study-ready optimized DP inference remains blocked.
No atom deletion or relaxed tolerance is used to claim success.

The end-to-end operational production runner has not passed the prescribed
development panel. Its common finite-menu and independent-bank helpers are
checked on engineering fixtures only. Mixture MCSE is explicitly approximate,
never an iid binomial certificate. Constant target chains with unestimable
Rhat/ESS remain unresolved. More engineering would require independent diagnosis
and a new authorized scope; this delivery does not keep tuning until a pass.

## Decisions, design and resource gate

Closed actions enumerate all observed spans containing at least 467 of 500
units: 595 candidates for distinct data, deduplicated under ties. Both content
and mean constraints are checked on the same F draw, rather than multiplying
marginal probabilities. Search thresholds .99/.997 use independent check banks.
For iid draws B768, the binomial rule plus residual risk requires at least 744
successes; mixture rechecks are approximate and gated by target diagnostics.
Range backup and pure posterior-only abstention are separate outputs. DP/DPM
Range posterior feasibility need not be one. Count protects content under its
assumptions; it does not establish a mean theorem. Frozen competitors stay
separate, freshly evaluated and unchanged if a study is ever approved.

The planned development panel has 512 functional datasets (8 laws x 2 sizes x
32) and 192 operational datasets (6 laws x 32), each with three population
models: 1,536 and 576 scheduled model jobs. All remain unrun. Confirmation tier
is unselected: functional R400/800 at n500 per law, operational R1500/3000 per
law. No development or confirmation shards, truth scores or lock exist.
All functional method/law rows and all 42 operational method/law rows are
explicitly NOT EVALUATED in CSV, with availability and denominator zero.
Coverage, error, length, reliability, width tails, contrasts, uncertainty and
fallback rates are absent rather than fabricated. Oracle/credible-band curves
and comparative success plots are not produced without those observations.

When affordable and independently authorized, primary functional screens are
10% regular-case width-MAE reduction and Normal/Box coverage improvement of
3 percentage points, with DPM coverage>=.90 and length ratio<=1.20. Contact,
left reflection, heavy tails, split support, ties, endpoints and price remain
visible adverse checks. Operational reporting requires simultaneous .95 joint
lower bounds over 42 bounded outcomes, paired >=5% width reduction, full
availability, and separate paired 1 percentage point reliability noninferiority
for stronger matched-reliability wording. The exact allocations and asymptotic
paired-Student caveats are in PROTOCOL.md/config.json/analysis.py. Common-floor
success alone does not prove matched reliability. These are prospective screens,
not results, and no experiment can be selected from the current timing fixtures.

Actual fit time is 9.56–15.55 seconds, while mixture-functional solving dominates.
Sixteen solves per fixture project full 4,000-draw paths of 5.65/4.53 hours
(normal n100/n500), 1.44/1.31 hours (heavy n100/n500). Peak process RSS is below
160,000 KiB; compressed parameters about 1.96 MB per initial fit. Projections
use the measured 90th-percentile solve cost x 13 solves x 4,000, plus fitting;
not all allowances or populations were timed. Naively extending the observed
range to 512 DPM development fits gives about 670–2,900 CPU-hours before
extensions, other models or operational work. This range is an illustration,
not a measured requirement or a cost bound. No scheduler/allocation was found;
we used a few bounded serial engineering tasks with single-thread BLAS.
The author chose to finish engineering and document this gate. No allocation,
concurrency expansion or reduced study tier is inferred from that decision.

## Interpretation, reproducibility and next-session boundary

No DPM-vs-BB, DPM-vs-proper-DP or DPM-vs-Strict/Dense scientific comparison can
be made. Neither regular nor contact coverage is known here. No failure under
unobserved remote tails has been measured, and a prior cannot manufacture
observations. The bounded-variance prior is computationally proper but can
strongly affect extrapolation. A hidden random unit multiplier remains a
scientific sensitivity question, distinct from transforming a prior correctly.
The general population-pushforward construction and DPM methodology are known;
no new BNP method or calibration theorem is claimed. Gamma kernels, sparse
finite mixtures and continuous menus remain deferred alternatives.

Source, tests, protocol, amendments, priors and compact evidence are committed.
The separate PDF, logs and raw arrays remain outside Git in a checksummed
engineering archive. ARTIFACTS.md gives portable unpack/rebuild/replay commands.
Prediction shards are immutable and hashed before scoring; the predictor accepts
no truth arguments. Aggregation lists missing records and never fits them.
Changed source/config scoring, incomplete diagnostics and absent confirmation
locks reject execution. The untouched main paper keeps its prior coauthor-review
status; the extension is an experimental optional implementation, deferred for
scientific adoption. DECISION.md answers the six adoption questions directly.

A later authorized session should independently investigate the DP tiny-mass
solver problem and mixture mixing, establish full target diagnostics/sensitivity,
and measure affordable costs before opening the complete development panel.
It must not pool old frozen results, tune thresholds against confirmation, or
merge this branch merely because it uses a generative Bayesian model.

## Related methods and claim boundaries

- [Ferguson (1973)](https://doi.org/10.1214/aos/1176342360): Direct DP conjugacy and discreteness; conjugacy also checked in Fong et al. Section 2.3. No continuous-density or MTI calibration theorem.
- [Rubin (1981)](https://doi.org/10.1214/aos/1176345338): Bayesian bootstrap; existing manuscript attribution retained. Independent random-weight law, not a protection guarantee.
- [Bissiri, Holmes and Walker (2016)](https://arxiv.org/abs/1306.6430): Ordinary population Bayes versus a loss-based update, equations 2 and 8. No second loss update is added here.
- [Lyddon, Holmes and Walker (2019)](https://doi.org/10.1093/biomet/asz006): Loss-likelihood bootstrap under stated regularity, Theorem 1 / Section 3. No transfer of regular sandwich results to contact/ties.
- [Fong, Lyddon and Holmes (2019)](https://proceedings.mlr.press/v97/fong19a.html): Posterior DP conjugacy, Section 2.3 equation 3; finite truncation Section 2.4. Truncation is approximate; no optimized-MTI guarantee.
- [Escobar and West (1995)](https://doi.org/10.1080/01621459.1995.10476550): Gaussian mixture posterior computation; new conditional algebra derived independently. New bounded prior differs from historical implementation.
- [Ishwaran and James (2001)](https://doi.org/10.1198/016214501750332758): Blocked stick-breaking sampler, Section 5. Finite last-stick closure still requires target sensitivity.
- [Li, Lin and Dunson (2019)](https://arxiv.org/abs/1511.02775): Tail-index consistency for specified kernel mixtures and priors. Tail index is not MTI coverage or a universal impossibility claim.
- [Bochkina and Rousseau (2017)](https://doi.org/10.1214/17-EJS1247): Gamma-mixture density contraction under assumptions. Gamma option deferred; no MTI contraction consequence asserted.
- [Fruehwirth-Schnatter and Malsiner-Walli (2019)](https://doi.org/10.1007/s11634-018-0329-y): Sparse finite versus DP mixtures in clustering. Finite-mixture alternative deferred; no MTI superiority evidence.
- [Vehtari et al. (2021)](https://doi.org/10.1214/20-BA1221): Rank-normalized split Rhat and bulk/tail ESS diagnostics. Necessary engineering checks, not proof of exact posterior sampling.

The existing paper retains its verified Pouplin et al. loss attribution and
original tolerance/companion crosswalk. Their proofs and bibliography are not
rewritten by this engineering extension. Primary statements were checked where
used; the new conditional algebra and moment formulas are independently derived
and tested. Published density/clustering/tail-index results are not substitutes
for the unrun MTI experiment.
