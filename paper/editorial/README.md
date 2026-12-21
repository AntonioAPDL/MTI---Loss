# Final focused editorial revision — 21 December 2026

The title is **Short Tolerance Intervals under a Retained-Mean Constraint**.
The requested seven-section outline and five descriptive proposition titles
are in place. Main and supplementary title pages, running titles, PDF metadata
and repository navigation agree. The manuscript is 16 pages; the supplement
is 20 pages. Font size, margins and line spacing are unchanged.

[Manuscript PDF](artifacts/MTI_Manuscript.pdf) ·
[Supplement PDF](artifacts/MTI_Supplement.pdf) ·
[Manuscript source](../manuscript.tex) · [Supplement source](../supplement.tex) ·
[Figure source](figures.py) · [Verification](verification.json).

## Title and byline update

The byline follows the RQR-GIBBS manuscript. The abstract, introduction,
Section 4.1 and discussion distinguish simultaneous content protection from
posterior joint feasibility. Both documents compiled without unresolved
references or overfull boxes. All 42 label numbers agree with the prior
version and the page map is updated. The scientific checks and hashes in
verification.json and the review below refer to the preceding version
at ca3f889. This update changed no statistical procedure or result.

## Prior revision

The reviewed baseline was `d4578d5d07d5c7bafe24fd8cad15a504372dcba5`, verified
against remote main before editing. The revision shortens the opening and
numerical narration, combines the empirical and Bayesian bootstrap description
in section 3.1, and uses conventional statistical headings throughout.
The supplementary contents list only the nine main sections. Complete coverage
and reporting tables each start on their own page. Earlier relocations and
attribution remain as recorded in the
[preceding revision report](https://github.com/AntonioAPDL/MTI---Loss/blob/d4578d5d07d5c7bafe24fd8cad15a504372dcba5/paper/editorial/README.md).
The Jewson/Wikle exposition principles discussed there were reused; no prose
was copied or new statistical method imported.

The population figure distinguishes capped endpoints, diamond markers for
retained means and the dotted population-mean line. Its horizontal coordinates
are in original units, while all width labels and the width profile use
population SD units. Independent endpoint equations and numerical first-moment
integration give:

| Selection | Lower endpoint | Upper endpoint | Retained mean | Geometric midpoint |
|---|---:|---:|---:|---:|
| Unconstrained shortest | 0.274069 | 1.723532 | 0.885479 | 0.998800 |
| Allowance .10 | 0.380753 | 1.974423 | 0.946706 | 1.177588 |
| Mean-preserving | 0.428360 | 2.334483 | 1.000000 | 1.381422 |

The population mean is 1 in all three rows. The plotted diamonds are these
retained means, not medians or midpoints. Maximum independent coordinate
discrepancy was below 4e-14.

In the reporting figure, circles and squares identify Strict and Dense
reliability estimates; caps identify their one-sided lower confidence bounds.
Paired-width circles identify mean differences and caps their one-sided upper
bounds. Filled versus open circles distinguish whether the existing common
reliability-floor criterion is met. Segments connect the actual estimates and
bounds; no estimate was centered or two-sided interval introduced. All 75
primary Chernoff lower bounds and 15 paired Student upper bounds were
independently recalculated, with discrepancies below 5e-13 and 3e-16.
The four table outputs and three other figure PDFs are unchanged.

One mathematical wording inconsistency was corrected in S5's smooth-density
argument: “positive retained mean” became “When the retained mass is positive,
its retained mean …”. Positivity is needed for the conditional mean to be
defined; the mean itself may have either sign. The argument still bounds that
mean between the finite report endpoints. No formula, assumption or reliability
bound changes. All proof-environment blocks remain identical to the baseline;
the surrounding S5 clarification is recorded explicitly in the evidence.
No substantive defect requiring a changed scientific result was identified.

## Validation

- All 10 existing verification commands passed, including 17 relevant unit tests.
- All five principal statements and assumptions match the reviewed baseline,
  apart from their descriptive titles. Proof dependencies and label references
  were reviewed; the updated map accounts for all 42 compiled labels.
- All 1,304 numerical-ledger rows and five original derived TeX tables reproduce
  byte for byte. All five current figure PDFs, four current tables and their
  input record reproduce byte for byte in a separate directory.
- Both final PDFs compile and match independent builds byte for byte. All 36
  final pages were inspected, including the revised figures, table layouts,
  references and equation breaks. No undefined reference, duplicate destination
  or overfull box remains. One inherited underfull-line warning in S3 is harmless
  in the rendered proof.
- Bibliography files are byte-identical, every cited key resolves, and neither
  document has unused entries. Prior source and priority audits are reused;
  this revision makes no new exhaustive literature-review claim.
- Stage 16's 34-file checksum verification passes. Original research, numerical
  inputs, archives, checkpoints and companion checkouts are unchanged. Previous
  draft PDFs remain preserved in Git and the reviewed worktree. No simulations,
  posterior fits, DPM investigations or calibration changes were made.

The full source hashes, PDF hashes, command outcomes, coordinate audit and
preservation checks are in `verification.json`. Reproduce from a disposable
checkout using the established numerical environment and TeX Live:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SOURCE_DATE_EPOCH=1797595200 FORCE_SOURCE_DATE=1
python paper/editorial/verify.py --output /fresh/exclusive/checks
python paper/editorial/figures.py
bash paper/build.sh
```

The checks output directory must not exist. Set `MTI_EDITORIAL_FIGURES` to
redirect display regeneration. The fixed epoch controls metadata; the printed
revision date is 21 December. The verified engine was pdfTeX 1.40.19.

## Coauthor review

This draft is ready for focused coauthor review. Before submission, independently
check the localization, moving boundary and conditional Bayesian bootstrap steps
in S3; the maximin quantifiers, contamination construction and boundary cases in
S5; and the rank containment directions in S6. Trace the contact and combined
reliability contributions against classical shorth, tolerance and contamination
results, including the source-access gaps recorded in the earlier priority
audits. These checks do not certify originality or replace independent proof
review. Journal format, authorship information, acknowledgments and disclosure
remain author decisions. No further research computation is needed for this
editorial delivery.
