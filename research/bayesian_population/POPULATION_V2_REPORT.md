# Direct DP validation v2: decision and handoff

The bounded stage is complete. Proper direct DP is a useful optional ordinary
Bayesian reference for the **closed-action decision**, conditional on its fixed
engineering prior and registered numerical assumptions. Its full fractional
functional inference remains **unresolved** under the prospective Monte Carlo
precision gate. The exact weighted engine is fast and independently checked.
The one new continuous-mixture model fails qualification. Nothing is promoted
to a scientific default; Stage16, the manuscript and original study stay closed.

The independent operational pilot contains **24 datasets**, four per registered
law, with paired BB/DP and the frozen Strict/Dense/Trim1/Range comparators on the
same observations. There are48 primary and96 comparator attempts. Functional
pilot R=0 because P2 did not pass; this is distinct from the original development
and confirmation, which also remain R=0. No confirmation lock was created.

## Gates and evidence

| gate | status | denominator | evidence |
|---|---|---|---|
| P0 protection/provenance | PASS | 105 bytes/modes;2 archive whole/member manifests | protected_files.csv;historical_archives.json |
| P1 exact weighted/DP identities | PASS | 3000 signed draws across3 archived banks+128 positive draws; current deterministic suite;28+12 identity rows | performance.csv;identities.csv;current_parity.csv |
| P2 truncation refinement | PASS | 6 fixtures x1000 coupled pairs x13 paths; tolerance1e-6 dataSD;all max0 | refinement.csv |
| P2 full functional MC precision | UNRESOLVED | 0/6 full-grid passes at1000/2000/4000; means .01 dataSD;quantile uncertainty .1 dataSD; empirical constants unresolved | precision.csv |
| prior elicitation | UNRESOLVED | 5 DP specs x3 posterior fixtures;10 prior populations; fixed engineering units, not elicited | priors.csv;prior_populations.csv |
| P3 reference closed actions | PASS | 12 actions x768: exact bounds parity/refinement; Beta and binomial risk checks | fixed_action.csv;decision_risk.csv |
| RB identity/numerical diagnostic | PASS | 12 independent comparisons; formal outward-rounded kernel absent | fixed_action.csv |
| RB approval/adoption | UNRESOLVED | disabled; numerical-only Beta/restricted-moment kernel | fixed_action.csv |
| P4 affordability | PASS | measured full banks and reduced pilot; serial16 CPUh cap | resources.csv;performance.csv;full_BB.csv |
| P5 DPM posterior | FAIL | 4 new4x1000 fits;1 allowed4x2000 extension;0 qualified; no further extension | DPM_diagnostics.csv;DPM_summary.csv |
| DPM full targets/K40 | NOT RUN | 0 state/terminal-qualified cohorts | DPM_target_status.csv |
| actual parallel execution | NOT RUN | no allocation;1/2/4 serial grouping/resume/corruption tests only | test_matrix.csv |
| new weighted native/sanitizers | N/A | Python arbitrary integers; continuous native unchanged; old host sanitizer unavailability preserved | test_matrix.csv |
| P6 independent operational pilot | PASS | 24 paired datasets;48 primary+96 frozen comparator attempts;no calibration/superiority claim | pilot_cases.csv;pilot_summary.csv |
| P6 functional pilot | NOT RUN | R0;P2 failed full MC precision;no post-hoc target narrowing | pilot_R.csv |
| scientific default/confirmation | NOT RUN | no adoption; original512/192 development and all confirmation R0; no lock | pilot_R.csv |

See evidence/population_validation_v2/; table filenames above are relative to
that directory. claim_evidence.csv links exact raw records, rows and SHA256;
stage_provenance.json records execution HEADs and full source/config hashes.
The dedicated branch starts at9b9f1eb; the design/seeds were committed first at
91f4603. Old records/failed attempts and both original archives are preserved.
Safe Git publication is separate from all scientific qualification gates.

## Exact weighted computation and full banks

| fixture | draws | integer_CPU | rational_CPU | CPU_ratio | integer_wall | rational_wall |
|---|---|---|---|---|---|---|
| saved500-normal-BB | 64 | 0.400459 | 12.4411 | 31.0672 | 0.40268 | 12.4787 |
| saved500-normal-DP | 64 | 0.442418 | 14.1827 | 32.0572 | 0.444169 | 14.227 |
| saved500-heavy-BB | 64 | 0.520822 | 13.1836 | 25.3131 | 0.523516 | 13.2249 |
| saved500-heavy-DP | 64 | 0.485205 | 14.9609 | 30.8341 | 0.486577 | 15.0072 |

These are matched actual runs on identical64-draw n500 banks with13 solves per
draw and full support/tie/representative/closed-statistic equality. Median and
90th percentile CPU ratios across these four banks are
31 and
31.8. They are not universal
wall speedups. All1000 signed coarse/fine archive pairs and64 positive pairs
retain zero refined L/U/W/price change under exact ordering. The rational oracle,
independent strict endpoint-capacity oracle and frozen old kernel remain intact.
No C++ port is needed: arbitrary integers avoid overflow and already meet the
weighted speed target. No default backend changes. Continuous native code is
unchanged; the old four unresolved100x-tight tail calls remain unresolved.

Fresh full1000-draw coarse+fine extraction CPU seconds by fixture:
| fixture | fit_CPU_seconds | initial_paths_CPU_seconds | total_CPU_seconds |
|---|---|---|---|
| normal100 | 4.27755 | 7.66516 | 48.0638 |
| normal500 | 4.39636 | 13.6164 | 72.4505 |
| heavy100 | 4.36618 | 8.1044 | 50.1258 |
| heavy500 | 4.4574 | 15.067 | 78.7169 |
| remote100 | 4.41532 | 8.04858 | 50.0117 |
| lattice100 | 4.31628 | 5.59928 | 39.736 |

initial_paths includes BOTH1000-draw banks, every finite eta and free. Total
includes the prescribed2000/4000-draw precision assessments. full_BB.csv records
actual1000-draw BB banks separately. Earlier rational forecasts are not measured
full-bank timings. Current parity and all old regression suites are separate
records; actual parallel speed is NOT measured. Serial1/2/4 grouping, ordering,
interruption/resume, stale/corrupt/missing/duplicate shard checks pass.

## Posterior meaning, priors and precision

DP is random discrete ordinary Bayes, not continuous smoothing or a second Gibbs
loss. E(Fg)=Hg and the exact DP covariance identities are independently tested;
the top Beta coefficient and observed Dirichlet weights permit correct BB pairing.
The primary base contributes1/501 at n500; alpha .25/4 contributes about .00050/
.00794. This explains small regular differences, not uniform endpoint regularity
or knowledge of a missing tail. Five predata specifications and three engineering
fixtures are reported without selecting a winner. Unit anchor1 is external and
not calibrated with hidden simulated scales. Lognormal tails/moments are evaluated
analytically; underflowing real-tail probabilities are labeled, not exact zeros.
Prior prediction is engineering evidence, not application-specific elicitation.

Six fresh fixtures each have1000 paired100x truncation refinements: all original
scaled endpoint/width/price differences are zero. This does not prove general
optimizer continuity. All six full-grid MC precision gates remain unresolved at
4000 draws. Some order-statistic uncertainty brackets span discrete jumps; some
zero-price samples give an unresolved rare-event mean, not a proven constant.
In normal500 the primary eta.1 summaries can be precise while secondary rare
price events still block the registered full-grid gate. We did not narrow the
pilot target after seeing this. No further posterior draws were generated beyond
the registered cap. See precision.csv for every target, eta, stage and failure.

## Closed actions and conditional partition calculation

For fixed I, DP neutrality gives independent Beta mass and normalized inside/
outside DPs. Integrating the Beta mass yields the joint-event conditional mean;
it is not a product of content and mean marginals. Twelve independent fixed-action
comparisons include content probabilities near.95/.99 and adverse tail cases.
All agree within the registered bounded-MC comparison, with exact finite-input
closed lower/upper counts matching the reference and no incompatible tighter
coupled classifications. Exact candidate checks avoid denominator clamps/sqrt
rounding and accompany every primary pilot posterior approval.

RB takes about5.23–6.67
CPU seconds PER fixed action at768 draws. A shared full bank amortizes across the
menu; fixed_action.csv reports full sampling/query time and both MCSEs. Lower
variance per draw is not a universal CPU gain. The restricted-moment/Beta numerical
kernel lacks a formal outward-rounded certificate, so RB approval is disabled.
It remains an independent diagnostic and possible future candidate recheck.

The original .99/.997 search and independent768 check are retained;744 successes
are required for q>=.95 with two-attempt/residual risk accounting. Adaptive IID
finite-look code is separate and not the pilot policy. Its analytic acceptance
union bound is0.0173851221<.02, checked with60-digit
binomial tails. In4096 known-q experiments its acceptance rates atq=.95/.97/.99
were[0.00439453125, 1.0, 1.0]; these are numerical-policy power checks,
not scientific coverage. All-success bounds remain below1. No binomial claim is
applied to MCMC. Numerical false acceptance, posterior failure and fixed-law
frequentist failure remain separate. Range backup is separately named and scored.

## One bounded DPM reassessment

Fixed g0=0,k0=2,IG(3,.25) on[.0009,1],alpha1 replaces the moving-global prior
only for this candidate. Positive predictive E(Y²)=1.53394,E(Y⁴)=133.695: much
smaller than the old prior but neither elicited nor proof of density adequacy.
Normal/lognormal conditional algebra is independently checked, including direct
integration. Occupancy/empty-state diagnostics are retained; only fixed g is
mathematically N/A.

| fixture | retained | max_Rhat | min_bulk_tail_ESS |
|---|---|---|---|
| normal100 | 1000 | 1.39805 | 8.72424 |
| normal500 | 1000 | 1.05967 | 51.8852 |
| heavy100 | 1000 | 1.02645 | 244.437 |
| heavy500 | 1000 | 1.30263 | 10.5297 |
| heavy100 | 2000 | 1.01427 | 324.493 |

All four new cohorts fail. Heavy100 alone met the prespecified near-gate rule;
one2000-retained extension preserved the1000-draw prefix bitwise and still failed
occupancy Rhat/ESS. No further chains, K grid, model or prior search followed.
Full functionals/K40 and scientific DPM comparisons are NOT RUN because state
qualification is absent. This does not prove the model statistically incapable;
it makes further DPM work unjustified in this bounded stage.

## Independent descriptive pilot

| law | model | R | available | joint_success_mean | lower95 | upper95 | normalized_width_mean | posterior_approved | fallback |
|---|---|---|---|---|---|---|---|---|---|
| Exp | BB | 4 | 4 | 1 | 0.397635 | 1 | 3.9864 | 4 | 0 |
| Exp | DP | 4 | 4 | 1 | 0.397635 | 1 | 3.99925 | 4 | 0 |
| Stretch | BB | 4 | 4 | 1 | 0.397635 | 1 | 7.68562 | 4 | 0 |
| Stretch | DP | 4 | 4 | 1 | 0.397635 | 1 | 7.68563 | 4 | 0 |
| Below | BB | 4 | 4 | 1 | 0.397635 | 1 | 10.0427 | 4 | 0 |
| Below | DP | 4 | 4 | 1 | 0.397635 | 1 | 10.0427 | 4 | 0 |
| LN160 | BB | 4 | 4 | 1 | 0.397635 | 1 | 4.68022 | 4 | 0 |
| LN160 | DP | 4 | 4 | 1 | 0.397635 | 1 | 4.68022 | 4 | 0 |
| Mixture | BB | 4 | 4 | 1 | 0.397635 | 1 | 4.96851 | 4 | 0 |
| Mixture | DP | 4 | 4 | 1 | 0.397635 | 1 | 5.13245 | 4 | 0 |
| Diffuse | BB | 4 | 4 | 1 | 0.397635 | 1 | 8.5216 | 4 | 0 |
| Diffuse | DP | 4 | 4 | 1 | 0.397635 | 1 | 8.5216 | 4 | 0 |

All six methods and individual failures are in pilot_cases.csv/pilot_summary.csv.
Dense outcomes integrate its declared randomization; use bounded Hoeffding rather
than pretending fractional outcomes are Bernoulli. Paired DP-minus-BB widths and
reliability differences are in pilot_paired.csv. Variable width contrasts use
exploratory Student intervals; constant width samples remain unresolved.
Reliability uses a conservative exact discordance bound, so zero observed
differences do not imply a zero-width uncertainty interval.
R4 per law cannot establish a .95 floor, calibration, noninferiority, superiority
or matched reliability. Inspect content/mean failures, latent-tail strata and
backup rates before reading a width contrast. First two Below datasets have all
four additional DP priors; these descriptive differences do not select a default.
The numerical .02 risk is per dataset/model decision, with no simultaneous
.02 guarantee across all pilot decisions. All144 observed scores are1; this small
sample contains no observed content/mean failure and cannot erase earlier
unfavorable results or demonstrate a .95 fixed-law floor. The four frozen procedures run only on NEW pilot observations in a disposable
pinned Git export, never on the closed Stage16 schedule or protected tree.

## Resources, release and next step

At this export charged CPU=1378.426s (0.382896h), cap16h; final
archive/delivery usage is a separate receipt because packaging cannot include
its own completed ledger entry. Serial, one thread; no allocation or actual
multi-process execution. Process-tree CPU/RSS and new scratch caps are enforced.
The first identity attempt failed on NumPy boolean JSON encoding; its log and
same-seed replay remain in the archive. No statistical failures were rerun until
favorable. All deterministic suites, oracle results and clean integration checks
are separately reported. Both source/evidence and negative findings may safely
publish without promoting the model. Exact public refs are in the release receipt
and final response; a file cannot embed its own containing commit hash.

Recommendation: retain BB as the reference, proper DP as an optional qualified
closed-action research model, the new weighted engine opt-in, and defer DPM.
Do not launch the original studies or confirmation. A future independently
preregistered study would need externally defensible priors, target-specific
functional MC treatment including rare/atomic prices, adequate fixed-law power
and a real allocation. The disabled cost table is planning arithmetic, not an
approved budget or evidence of qualified functional inference. No main-paper
reconstruction, tuning or scientific adoption occurred in this stage.
