# B.2 posterior qualification: authorized stopping branch

The normalized frozen-A posterior implementation passed independent mathematical
checks, and 7/8 corrected four-chain fixtures passed the operational screens.
G2 remains **UNRESOLVED** because at least one required full-population target
misses precision after its single permitted extension. B.2b/B.2c were therefore
**NOT RUN**. This is category A: computational qualification incomplete. It is
not evidence that A cannot learn observed tails, nor evidence of DPM benefit.

| Fixture | n | Retained/chain | Status | CPU seconds | Unresolved primary targets |
|---|---:|---:|---|---:|---|
| R1-E-real-0 | 8 | 2048 | PASS | 120.8 | none |
| R1-E-real-1 | 12 | 6144 | PASS | 413.5 | none |
| R1-E-positive-0 | 8 | 6144 | UNRESOLVED | 326.1 | tail_M2 |
| R1-E-positive-1 | 12 | 6144 | PASS | 415.4 | none |
| R1-L-real-0 | 4 | 6144 | PASS | 256.0 | none |
| R1-L-real-1 | 25 | 6144 | PASS | 680.5 | none |
| R1-L-positive-0 | 4 | 6144 | PASS | 254.0 | none |
| R1-L-positive-1 | 25 | 6144 | PASS | 691.0 | none |

All corrected fits have four independently seeded overdispersed chains. Original
four engineering attempts remain unqualified/interrupted in a separate cohort;
their posterior states and CPU were retained. Two n50/32-sweep microprofiles
are separate timing runs, not qualified fits or scientific datasets.

## What was verified

The cluster normalizer uses b_m**a_m, correcting the author brief's exponent
typo. Allocation/g augmentation and fresh occupied/residual population draws
target the actual shared-g A hierarchy. Independent high-precision/physical
integrals, tiny unlabelled partitions and integrated posterior predictive mu/M2
checks support the implementation. Mean/variance/partial-moment numerics and
same-g conditional Dirichlet/RB identities have independent checks. References
and exact assumptions are in MODEL_AND_THEORY.md.

Initial quantile-tail ESS was inapplicable to binary q. Amendment01 preserves
the old unresolved attempts and registers fresh IDs/seeds with direct indicator
ESS/MCSE. Continuous ESS400, Rhat1.01 and all scientific precision margins remain
fixed. A constant event remains unresolved. There were no further statistical
threshold corrections or prior changes.

## The concrete remaining limit

For positive central n8, full-population tail-M2 mean is
0.888423, MCSE 0.027592
versus limit .020000. Conditional integration gives mean
0.887347, MCSE 0.007142.
The expectation estimates agree; the full-draw mean has higher variation. Its
Rhat is 1.000037, bulk ESS 19521.4,
tail ESS 23211.4. Good rank diagnostics do not imply the
required raw-mean precision. The q lower estimate is
0.932902, MCSE 0.001612.
These describe a deterministic engineering fixture, not true-law decision
performance. More iterations, relaxed margins or success-only domain selection
were not used to obtain a pass.

Tail first and interval retained first moments are also evaluated/diagnosed,
but no separate inferential MCSE margins were registered for these ingredients.
Their precision remains descriptive/unresolved; cohort screens do not qualify
them by implication. See TARGET_SCOPE_NOTE.md and AUXILIARY_TARGETS.json.

## Questions the stage does not answer

Own-model SBC has zero of64 registered outer datasets, and controlled mechanisms
zero of32 independent datasets (plus zero of8 planned paired oracle fits).
Thus calibration, observed-versus-absent-tail learning, allocation/shrinkage/weight
mechanisms and BB comparisons remain untested here. Two disjoint fixed-seed n5
CRP/data software fixtures and two n100 conditional-count generator checks are
not scientific SBC/mechanism replicates. Synthetic rank power/fault injection
only checks a testing pipeline. Its initial JSON scalar serialization failure
and exact fixed-stream replay are preserved separately.

No practical A prior, optimizer/contact/exact-zero UQ, B.3, posterior MTI
reliability or DPM superiority is established. R4c and the previous adverse
studies are unchanged. The main manuscript/supplement and all877 protected
paths remain unchanged; the main paper proceeds independently.

## Evidence and useful next decision

GATES.json/CSV give every target/domain denominator, diagnostic, tolerance,
cost reference and evidence SHA. Reports show all targets, not only the passing
ones. TEST_REPORT.md specifies 65 passing release tests,
their scope and retained attempts. All case state/chunk/diagnostic data are
private, recoverable and hashed; compact records and this report are in Git.
Final delivery, resources and actual remote readback are in HANDOFF.md pointers.
The current CPU snapshot is 1.2818 hours, before final build/recovery.

Stop scientific expansion under this protocol. If further work is worthwhile,
first review the distinction between RB precision for linear expectations and
full-population distribution/rank precision. Do not replace posterior functional
draws by RB means for SBC. A prospective follow-up could test a fixed amount of
conditional population replication or distribution-specific diagnostics while
preserving outer-chain ESS accounting, with fresh IDs and cost/power gates.
No such change is launched here; main-paper coauthor review need not wait.
