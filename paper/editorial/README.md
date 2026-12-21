# Short Tolerance Intervals under a Retained-Mean Constraint

[Manuscript, 16 pages](artifacts/MTI_Manuscript.pdf) · [Supplement, 21 pages](artifacts/MTI_Supplement.pdf) · [Checks](verification.json) · [Preceding review](https://github.com/AntonioAPDL/MTI---Loss/tree/6f5583782ec8b144719b3ac6bb29d498a9ef6fd5/paper/editorial)

## Practical comparison

Relative to the reviewed version at 6f55837, Table 3 now compares Strict
with the interval obtained by dropping each sample extreme. Strict had
lower mean width and lower observed joint success in every population.
The reduction in mean width ranged from 0.54% on Below to 38.99% on
LN090. The rank interval has a distribution-free joint lower bound of
0.9585 at the study settings. Strict has simultaneous content protection
and a posterior check of joint feasibility. Its uniform joint reliability
remains unknown.

This descriptive comparison uses the same samples for both rules.
The prespecified paired width tests still concern Strict and Dense
(Table S2 and Figure S2). Below remains adverse and a few extreme paired
differences account for much of the gain on Stretch. No comparison
establishes superior efficiency at matched reliability.

Section 4.1 gives the general rank criterion. The range is the largest
eligible span, so its uniform spacing distribution determines feasibility
(S6). The posterior thresholds and positive-data implementation are
specific to the study. Section 7 distinguishes inventory selection,
reporting and functional inference. The sand examples describe measured
inventories only.

## Theory and independent review

All five propositions and proof environments match the preceding review.
At fixed positive contact, uniqueness and curvature localize the minimizer.
The fourth moment and local density conditions support a moving boundary
of order n^(-1/2), negligible on the cube-root scale. The classical shorth
process is restricted to a half-line. Its directional endpoint limit and
the conditional width expansion have different coverage implications.
The finite samples did not show the limiting endpoint collapse. Width
stability alone cannot establish stable contact or endpoints.

The unrestricted maximin argument uses the uniform transform of the anchor
radius and a remote mixture. The separation limit precedes the mass limit
for each fixed finite rule. At zero allowance uniform reliability is zero.
The 302 threshold permits arbitrarily wide reports. It does not validate
Strict. Classical tolerance and Bahadur–Savage arguments are credited
separately from the combined result.

Before submission, coauthors should independently check S3 localization,
the moving feasible set and conditional bootstrap step, S5 quantifiers and
boundary cases, and S6 containment directions. Review priority for the
coupled contact limits and combined reliability formula against the earlier
literature. No independent proof certification or novelty claim is implied.

## Verification

Both Stage 16 ZIP digests and the 34 frozen checks passed. For each of 15
archived pairs files, the joint indicator was checked against content and
absolute displacement. Means from columns 0 and 5 of Strict and Trim1
matched the width and success summaries in run16/out/protection.csv
within 1e-12. Summing paired width differences and dividing by total
Trim1 width reproduced every displayed percentage after rounding.
All 180,000 pairs were included. No new samples, fits or tuning were used.

All ten existing commands passed, including 17 unit tests, 1,304 ledger
rows and five original tables. The verifier retains its older structural
baseline d4578d5. Five figure PDFs, five current table files and the figure
inputs reproduced exactly. Both clean builds matched byte for byte.
All 37 pages were reviewed visually. All 43 labels resolve and bibliography
keys agree with citations. One inherited underfull line in S3 remains.
No overfull boxes or unresolved references remain.

Run from the repository root in a disposable copy with the existing
environment and a fresh output directory.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SOURCE_DATE_EPOCH=1797595200 FORCE_SOURCE_DATE=1
python paper/editorial/verify.py --output /fresh/checks
python paper/editorial/figures.py
bash paper/build.sh
```
