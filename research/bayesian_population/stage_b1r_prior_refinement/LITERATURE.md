# Focused primary-source scope and alternatives

This review supports definitions and limits. It does not justify A's numerical
hyperparameters, practical tail plausibility, posterior reliability or novelty.
No copyrighted primary PDF is redistributed.

Native regression resource control was also checked against the
[official HiGHS options](https://ergo-code.github.io/HiGHS/dev/options/definitions/#threads)
and the installed SciPy _linprog_highs bridge: threads=0 is automatic, whereas
threads=1 explicitly bounds its own pool. The bridge forwards native options
with a recorded warning. This is a deployment check, not statistical evidence.

| Source | Actual verification | Relevant scope and limit |
|---|---|---|
| Ferguson (1973), Annals of Statistics 1, 209–230, [DOI](https://doi.org/10.1214/aos/1176342360) | B.1 primary scan access and finite-partition/Beta calculations are preserved; corresponding prior derivation and independent covariance checks reused | DP test-function covariance needs integrability/second moments; not external elicitation |
| Sethuraman (1994), Statistica Sinica 4, 639–650, [publisher PDF](https://www3.stat.sinica.edu.tw/statistica/oldpdf/A4n216.pdf) | B.1 publisher scan §2 p.642 and source audit reused; exact frozen constructive generator freshly replayed | Independent sticks/conditional atoms support the scale factorization and residual law; adaptive finite stopping is a separate issue |
| Owen, *Monte Carlo Theory, Methods and Examples*, [Chapter 8](https://artowen.su.domains/mc/Ch-var-basic.pdf) | Primary chapter opened 20 December 2026, §8.7 pp.24–25, Theorem 8.1 | Conditioning reduces variance with finite second moment. It does not make a remaining heavy shape functional precise. No originality claim |
| Gelman et al., [Bayesian Workflow](https://arxiv.org/html/2011.01808v1) | Primary v1 HTML §2.4 freshly checked; guessed v3 HTML unavailable, not asserted read | Joint prior predictive implications and expert elicitation matter; checking output cannot invent missing physical facts |
| Talts et al., [SBC v2](https://arxiv.org/html/1804.06788v2) | Primary metadata/version and §§2,4.2,5.1 freshly read | Tests computation under a model; dependence affects rank diagnostics. No SBC was run, and it cannot establish external MTI reliability |
| Chae, De Blasi and Walker (2021), EJS 15, 3635–3677, DOI 10.1214/21-EJS1869 | Protected earlier primary text and B.1 theorem/access matrix reused | Wasserstein results require KL and moment/tail conditions beyond a proper prior; no candidate-specific posterior theorem proved |
| Li, Lin and Dunson (2019), DOI [10.3150/18-BEJ1043](https://doi.org/10.3150/18-BEJ1043), [primary v3](https://arxiv.org/abs/1511.02775v3) | Protected primary v3 and B.1 §4 theorem/access review reused | Tail-index inconsistency results depend on specified kernel/base-tail assumptions. They are not automatically a theorem about this positive lognormal hierarchy or a finite separated component |
| Tokdar, Jiang and Cunningham, *Heavy-tailed density estimation*, DOI [10.1080/01621459.2022.2104727](https://doi.org/10.1080/01621459.2022.2104727) | Protected primary v1 and B.1 §3 assumption review reused | A GPD/logistic-Gaussian family addresses regularly varying tails under its own restrictions; it does not qualify A or MTI moment recovery |
| Vego and Marks (2025), Sand Atlas, DOI [10.1002/gdj3.70008](https://doi.org/10.1002/gdj3.70008) | B.1 independent-source/access record reused, no new application analysis | Inventory and measurement context do not provide future-lot scale, support or tail bounds |

## Bounded alternatives review — no model implementation

| Mechanism | Assumptions/evidence needed | Moment and identification issues | Work required before an experiment |
|---|---|---|---|
| Explicit scale/shape separation | A already has an exact prior factorization; a different scale prior would need independent calibration | Conditional posterior dependence returns after observing data; normalizing an adaptively stopped prefix alone is insufficient | Derive actual posterior conditionals and qualify numerics/sampler; no new scale prior selected |
| Independently elicited tail component | Frequency, separation and measurement-error knowledge | A missing tail cannot be learned without information; allocation/frequency/separation can trade off | Freeze component interpretation and identifiable controls independently, then exact small-model checks |
| Body–tail splice | Scientific threshold and genuine tail regularity | A finite remote mode is not automatically a Pareto tail; tail index must support the required moments | Threshold/continuity assumptions and new integration/uncertainty checks, not historical-case tuning |
| Tail-adaptive kernels/base law | Known tail mechanism and finite required moments | Heavier tails can worsen second/fourth-moment precision or make them infinite | Derive prior moment/support conditions and target numerics before any sampler |
| Moment-controlled prior | Independent bounds on material tail contribution | A proper global moment may still be practically enormous; a physical cap needs evidence | Elicit predictive/population distinctions and exceedance probabilities; separate design from evaluation |

Observed remote-point suppression can arise from allocations, location,
variance, weights, exploration or numerical error. Absence of any remote
observation is a different identification problem. Prior-only factorization
does not identify the cause of an old posterior failure. Existing minimax
limitations remain relevant without implying that preventable model-specific
suppression is inevitable. No alternative is adopted or declared superior.
