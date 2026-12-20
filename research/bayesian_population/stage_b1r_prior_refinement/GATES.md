# B.1R readable gate matrix

The machine-readable GATES.json/CSV is per domain, prior and target; it includes
1,000+ rows with criteria, units/counts, assumptions, uncertainty, evidence hashes
and actual per-case CPU where applicable. The final private FINAL_GATES.json
adds observed publication/archive acceptance without a self-referential commit.

| Gate | Current scope | Verdict / limit |
|---|---|---|
| R0 | Integrity, old inputs, scope | PASS: 787 byte/filesystem/Git modes, 6,144 actual input objects, protected refs/companions |
| R1 | Mathematical identities and generator | PASS: exact prior factorization, DP moments, independent quadrature and frozen replay |
| R2a | Generic prior | PASS: unchanged frozen hierarchy, declared generic units and finite required moments |
| R2b | Real application prior | NOT ESTABLISHED: independent population/scale/tail/cost information missing |
| R2b | Positive application prior | NOT ESTABLISHED: same missing evidence; mathematical support is insufficient |
| R3 | Analytic moment expectations/covariance | PASS within ordinary numerical oracle scope; historical 60 raw MC failures remain |
| R3 | Event/quantile distributions | Target-specific PASS/UNRESOLVED; pointwise retrospective intervals, not a joint scientific claim |
| R3 | Fourth-moment arithmetic MC averages | Descriptive with potentially enormous uncertainty; no new MC precision pass claimed |
| R4a | Fixed-action mean/SD/content/displacement | PASS: 17 independent 70-digit checks plus applicable frozen kernel regressions |
| R4b | Primary c=.9,eta=.1 values | 321/321 conditional L1 width/price passes, including 256 A; zero L2 |
| R4b | Nonprimary real near-tie c=.45 | UNRESOLVED global gap under registered CDF budget; candidate agreement is insufficient |
| R4b | Eta=0 numerical target | UNRESOLVED; expected explicit deferral tested, allowance never widened |
| R4c | Selected endpoints/tilt/contact/zero | UNRESOLVED; near-optimal covers do not prove uniqueness or endpoint UQ |
| R5 | Delivery | See actual build/visual, archive recovery and final remote-readback receipts |

Generic consideration and practical application are separate decisions.
A qualified analytic expectation does not qualify its sample average,
a fixed action does not qualify optimized locations, and an L1 value gap
does not provide an L2 certificate. Failures/ambiguity remain in denominators.
The conditional next-stage recommendation is in DECISION.md; no job is launched.
