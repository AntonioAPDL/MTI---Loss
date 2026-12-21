# Verification evidence and distinct test counts

The release suite contains 120 distinct checks: the 99 inherited relevant
checks, 15 B.3 checks and six correction regressions. Focused reruns and
successive three/five/six-check correction receipts are not added together.
The final full-suite result is PASS: 120 checks, zero failures, zero errors, no skips.
Tested commit: a60cf57a38e2374500c3d7b8be3bd814e1611ca0.
The log paths, source digest map and result are in
FINAL_RELEASE_TESTS.json in compact evidence.

The six canonical correction checks already pass, including actual canonical
API wiring for severe-state precedence, direct-mean event ESS and robust rank
sets. The immutable-run preflight passed 114 checks; the final integrated
120-check suite also passes on the committed release candidate.

Preserved failures and corrections:

| Attempt | Outcome and correction |
|---|---|
| First 114-check preflight | One metadata failure in the descriptive g-MCSE flag; fixed before scientific launch. |
| Import/API smoke and launch metadata | A stale unused import and a 99-versus-114 receipt-selection mismatch were caught before launch; source 6312 and the explicit 114-check gate were frozen before fitting. |
| Derived classifier development | Successive three-, five- and six-check receipts pass; they extend coverage rather than count as independent suites. |
| First portable staging | An indented fallback matched a generic bootstrap replacement and failed syntax compilation. Partial staging and failure receipt remain; anchored replacements and subsequent staging compile. No sampling checkout was changed. |
| Release whitespace | An extra EOF blank line was caught; the local implementation commit remained preserved and a normal follow-up corrects it before the full release suite. No remote was updated. |
| Canonical release wiring | Six focused regressions pass against the public APIs. Final full release result is recorded separately. |

Numerical verification is not inflated into the 120 unit/regression count:

* 9,184 NPZ chunks across 113 fit directories were hash/source checked.
* First-output and checkpoint-successor replays use the recorded seeds/state;
  these are exact repeated coordinates, not new scientific populations.
* Seven representative independent saved-draw reductions and 684 all-case
  action/target checks pass.
* Independent physical integration covers eight law/action cases.
* At 21,504 designated states, both latent-membership and observed-threshold
  decompositions replay the same first population and pass their sum identities.
* The portable classifier has equal active function ASTs and equal results
  on all 113 actual qualification inputs; all 512 primary SBC ranks agree.

Historical g diagnostic rows were reproduced within 1e-10, distinct from
bitwise emission/checkpoint replay. All failures, logs, timings, source hashes,
original statuses and private outputs remain available. Tests establish
implemented-component correctness; they do not establish practical prior
adequacy, full posterior exploration or population reliability.
