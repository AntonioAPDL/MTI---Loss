# Verification and build report

The final canonical revision passes the relevant deterministic checks. No
scientific result was regenerated or changed, and no stochastic scientific
dataset, posterior fit, SBC or production simulation was launched.

| Check | Actual scope and outcome | Evidence |
|---|---|---|
| Existing Stage A validation | Nine commands all exit0: five proof/calculation/prose scripts, frozen display reproduction, embedded independent exact arithmetic, Stage A unit suite, transport regression suite | evidence/tests.json; evidence/logs/ |
| Unit tests | **19 distinct:** 9 inherited Stage A + 6 inherited transport + 4 new focused tests | Repeats are not counted as new tests; script assertions are not inflated into unit-test counts |
| New focused tests | Nonprojection counterexample, whole-unit/fractional feasibility counterexample, independent B.3 CSV/SBC cross-check, mathematical/title/authorship preservation across all20 canonical TeX inputs | checks.py; final focused log |
| Exact threshold and contact arithmetic | Existing rational/integer checks and independent normal/lognormal endpoint/probability-coordinate computations pass | Existing scripts and validation logs; these do not prove asymptotics |
| Numerical displays | 1,304 source-linked rows reproduce; five TeX tables byte-identical | evidence/inventory-reproduction.json; canonical claim ledger unchanged |
| Inventory originals | Both public original CSV digests match, four free/constrained comparisons and24 recorded c=.80 allowance rows reproduced | Raw data private; no claim to have rerun all144 historical grid rows |
| Microsphere descriptors | Public S1 re-read; .07 um mean difference, ~63.36% Span reduction and18.53 um central span checked deterministically | evidence/application-descriptors.json; not a fitted distribution or a recovery estimate |
| Canonical builds | Existing build.sh, three pdflatex passes/document; main20 pages, supplement19 | evidence/build.json; artifacts/ |
| Independent build | Second clean path gives identical text and identical PDF bytes for both documents | Reproduction receipt embedded in build.json |
| Final visual review | All39 final pages actually inspected at120dpi | evidence/visual-review.json, individual page render hashes |
| Logs | No overfull box, unresolved citation/reference, duplicate-label or remaining rerun warning. One underfull hbox, badness1019, in supplementary S8; S17 visually acceptable | Final log hashes and exact warning in build.json |
| Protection | 1,466 baseline paths immutable; four additional allowed sources unchanged: **1,470/1,475** old paths unchanged. Exactly five authorized source edits | evidence/preservation.json; bytes, filesystem and Git modes; frozen B.3 seal/companion readbacks private |
| Recovery and remote readback | Final committed payload has portable hash/mode verification and a small scoped handoff archive; exact post-commit/remote result recorded separately | verify.py, evidence/payload-manifest.json; private FINAL_RECOVERY.json and FINAL_REMOTE.json |

Two check defects were found and corrected, with failures retained:

1. The initial authorship regex also captured the authorized revision date.
   It was narrowed to the author field, preserving the date edit and all
   actual authorship checks.
2. While making that check portable, the loop used only the immutable-file
   list and omitted the nine explicitly editable sources. The count assertion
   caught this. The loop now includes both lists and compares all20 inputs;
   the substantive equation/theorem comparisons pass.

No canonical scientific source was changed to make a check pass. The initial
Stage A baseline pass and the post-edit final pass are separate receipts.
The final Stage A pass was retained when only the four-test check required
correction; unchanged expensive checks were not redundantly rerun.

The historical130-test sampler/kernel suite is inherited at cbc6217, not
rerun or counted here; no sampler code changed. Historical B.3 delivery
verification is commit-specific: its “only closeout after payload C” assertion
is not a valid check of a later manuscript HEAD. Old code and seals remain
unchanged. This review checks their recorded hashes and the protected tracked
payload rather than altering that historical predicate or restoring private
posterior banks.

PDF SHA256:

- Main: d055e91f8a1e01ef19a84c4a55819ab12a5ff45c5b74d12f31b056c56924613e
- Supplement: 563e9d0c5aee34aed90a62c4ccbe3553d3efb3d40de4e44c7b1db71d9a0285fd

The inherited SOURCE_DATE_EPOCH=1797595200 and FORCE_SOURCE_DATE=1 freeze
PDF metadata at18December2026; the printed revision date is21December2026.
This is deliberate reproducibility, not a claim that the revision was built
on the metadata date. Previous Stage A PDFs were not overwritten.
