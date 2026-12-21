# Coauthor revision — 21 December 2026

The article now develops the retained-mean minimum-width problem through five
principal propositions, followed by separate inference, reporting, simulation
and inventory sections. The manuscript is 16 pages, including references; the
supplement is 20 pages. Font size, margins and line spacing are unchanged.
The abstract, introduction, section leads, results and four-paragraph discussion
were rewritten for a reader without project history. This is a coauthor draft;
independent proof and attribution review remain necessary before submission.

Files: [manuscript PDF](artifacts/MTI_Manuscript.pdf),
[supplement PDF](artifacts/MTI_Supplement.pdf),
[canonical manuscript](../manuscript.tex), [canonical supplement](../supplement.tex),
[label map](label-map.json), [verification evidence](verification.json).

## Mathematical organization and scientific scope

| Previous result | Current location |
|---|---|
| Proposition 1: centered tilted loss | Proposition 1; explicit risk and distribution subscripts |
| Proposition 3: quantile-window minimum width | Proposition 2 |
| Proposition 4: smooth positive contact | Proposition 3; full coefficients retained |
| Theorem 1: contact inference | Proposition 4; full proof in S3 |
| Theorem 2: sharp unrestricted reliability | Proposition 5; compact proof in main, full proof in S5 |
| Proposition 2: fixed-mean convex order | S1, Proposition S1.1; attributed to established shadow geometry |
| Fixed-shift influence calculation | S2, following the weighted optimization calculation |
| Theorem 3: observed-rank bounds | S6, Proposition S6.1; practical containment consequences remain in main |
| Corollary 1: 302 observations | Unnumbered example after equation (8); detailed examples remain in S6 |
| Stability and recovery assumptions | S4, without deleting the isolation or recovery requirements |

The machine-readable map accounts for all 40 previous compiled labels, including
four retired labels, and identifies 42 current labels. The original full
functional table remains in `paper/revision/`; the main article uses a compact
width-error table, while full coverage and reporting tables remain in S8.
Unused Gibbs/ECM, width-penalty and covariance-matching material is preserved
verbatim in
[`fixed_shift_computation.tex`](../../research/manuscript_stage_a/editorial_archive/fixed_shift_computation.tex).
The varying-content entry-score argument is retained in
[`mpi_entry_score.tex`](../../research/manuscript_stage_a/editorial_archive/mpi_entry_score.tex).
The original `supp-legacy.tex` remains unchanged and is no longer compiled.

The five propositions retain their mathematical expressions and assumptions.
The contact notation now explicitly defines the weighted empirical distribution
and states the fixed true allowance. These clarify the existing experiment;
they do not introduce estimated-contact theory. The shared Brownian process,
half-line argmin, variance distinction, conditional width qualification and
uncalibrated additional-width limit remain explicit. The minimax statement
retains the exact atomless finite-positive-variance class, measurable finite
reports, optional independent randomization and absence of width control.
No substantive inconsistency was identified in this internal review. That is
not independent mathematical certification.

Finite width undercoverage, the failure of the numerical contact example to
show eventual endpoint collapse, and unfavorable Below and Stretch findings
remain visible. The comparison uses a common reliability floor, not matched
reliability. Sand selection remains a finite-inventory calculation with separate
number and volume weights, whole boundary grains and physical units. Hamburg's
5.51 micrometre width cost and Ottawa's zero cost are unchanged; no future-lot
or calibrated-sieve guarantee is inferred.

## Displays, prose and attribution

Five vector figures were regenerated using existing evidence or deterministic
population calculations. The main population figure uses the current mean-one
lognormal with log SD .50 and content .90 throughout. Independent CDF and first
moment calculations check all three displayed windows. The gap example is in
S7. Coverage panels retain Monte Carlo uncertainty; reporting panels show all
15 laws, adjusted reliability bounds and paired width upper limits. The sand
allowance plot uses actual recorded allowances with a separate unconstrained
reference. Four tables were recomposed without changing stored results.

During drafting, an incorrect interpretation of the saved `method=median` width
was caught: it is the width of median endpoints. The final posterior-median
width errors instead come from `coverage.csv`, key `W`, column `mae`, and are
checked against the original table. Safe outward rounding is used for the
rank bounds (.958555611472 becomes a lower bound .9585; .872386225051 becomes
an upper bound .8724). No simulation evidence was altered.

Selective source consultation used RQR-GIBBS `main.tex` at
`150a7b7d8da2ebba61fed66674c8a044e550c33d` and dissertation chapter 5 and the
advisor ledger at `4c8d7e343907882b3b329fbc1ee1c76ce1dace7a` in
[the dissertation repository](https://github.com/AntonioAPDL/UCSC-Dissertation-Antonio-Aguirre).
The adapted ideas are the explanation of three placement criteria and the
problem-before-formula organization. The old figure and its numerical settings
were not reused. Existing preliminary and companion-paper attribution remains;
no dissertation result or figure is presented as newly obtained here.

For writing, the openings and section sequences in
[Jewson and Rossell](https://rss.onlinelibrary.wiley.com/doi/10.1111/rssb.12553),
[Jewson, Smith and Holmes](https://www.mdpi.com/1099-4300/20/6/442),
[McDermott and Wikle](https://www.mdpi.com/1099-4300/21/2/184), and
[the deep echo-state paper](https://arxiv.org/html/1806.10728)
informed pacing: scientific question, target, method, then evidence. Their prose
was not copied, and they were not added as unrelated scientific citations.
The final paragraph review removed project-stage terminology, repeated caveats
and promotional language while retaining qualifications where they matter.

## Verification and reproduction

Baseline: `44cf402834ac021c012b39df50335ea7294739f1`.
The mathematical/prose revision is commit
`51c135ca68b93c737d4c79069f36070a56321b35`; the display sources and verification
helper are in `51cd0f378f7335b739b28ba894a728e0b4e6165c`.

| Check | Final outcome |
|---|---|
| Relevant existing checks | All 10 commands pass, including 17 existing unit tests |
| Numerical ledger and historical derived tables | All 1,304 rows and five original TeX tables reproduce byte for byte |
| New displays | Five PDFs, four tables and input-hash record reproduce byte for byte |
| PDF compilation | Both documents compile; independent builds are byte-identical |
| Cross-references and bibliography | Resolved; no missing or unused entries in either compiled document |
| Visual and editorial review | All 16 main and 20 supplementary pages reviewed |
| Preservation | 1,509 of 1,524 original files byte/mode-identical; only 15 original paper/build files changed |

No final undefined reference, duplicate label/destination or overfull box
remains. One harmless underfull line warning remains in the long S3 proof;
the rendered paragraph is readable. The former delivery's 19-test count is not
carried forward: the 17 retained unit tests cover the relevant mathematical
and interval counterexamples; structural relocation checks replace the old
fixed-layout assertions. No new scientific test or stochastic dataset was
created. Prior raw-inventory acquisition/audit is reused; current derived
reproduction and source digests were checked. Historical research, Stage 16,
old figures, archives, previous worktrees and both companion checkouts remain
unchanged. Six external B.3 receipt hashes were also checked unchanged.

From a disposable checkout with the established NumPy/SciPy/pandas/matplotlib
environment and TeX Live, use one numerical thread:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SOURCE_DATE_EPOCH=1797595200 FORCE_SOURCE_DATE=1
python paper/editorial/verify.py --output /fresh/exclusive/checks
python paper/editorial/figures.py
bash paper/build.sh
```

The output directory must not already exist. The figure generator can instead
write to a fresh directory using `MTI_EDITORIAL_FIGURES`. Compilation uses
main, supplement, then main passes to resolve external equation references.
The fixed epoch reproduces PDF metadata; the article's printed revision date
is 21 December. The verified TeX engine was pdfTeX 1.40.19.
Detailed hashes, command outcomes, page-review receipts and preservation
checks are in `verification.json`; private build logs remain at its recorded
Jerez evidence root.

## Focused coauthor review before submission

The existing [priority review](../../research/manuscript_stage_a/PRIORITY.md)
and [post-B.3 update](../../research/manuscript_post_b3/PRIORITY_UPDATE.md)
are reused, with their explicit original-text access limitations.

| Contribution / antecedent | Precise distinction and outstanding review |
|---|---|
| Loss / Pouplin et al., section 3.2, equation (1) | Residual-product loss is established; distinguish centering, fixed tilt and outer width minimization. Original equation review inherited. |
| Quantile geometry / Beiglböck–Juillet, Examples 2.5 and 4.7 | Fixed-mass/fixed-mean shadow is established; relaxed mean-constrained width is a different optimization. Original examples review inherited. |
| Contact / Kim–Pollard, Theorem 2.7 and Example 6.1; Einmahl et al., 2008 report section 3, Theorems 1–2 | Shorth rates are established. Coupled retained-mean half-line and conditional BB conclusions are candidates for extension. Einmahl's report and proof construction reread; Kim–Pollard original review inherited. |
| Reliability / Wilks, Robbins and Bahadur–Savage; Romano–Wolf sections 2 and 4 | Content tolerance and contamination are established. Exact combined equality needs specialist priority tracing, not a claim of first impossibility. Original-access limitations remain as recorded. |

Fresh author-PDF retrievals for Kim–Pollard, the shadow paper and RQR failed;
this report does not claim those originals were freshly obtained. Inherited
original reviews are distinguished from new reading. Some classical originals
remain inaccessible, and specialist citation tracing is incomplete. No
exhaustive novelty certificate is claimed.

Ask the coauthors to check: (1) localization, moving-boundary scale, shared
process and conditional posterior steps in S3, including endpoint-direction
probabilities; (2) the minimax quantifiers, remote-contamination argument,
randomization, boundary cases and rank containment directions in S5–S6;
(3) overlap and attribution against the original tolerance and shorth sources.
Then decide journal, author/affiliation information, acknowledgments, disclosure
and the intended application emphasis. No further computation is required for
this editorial delivery. It is ready for that focused coauthor review, not
declared submission-ready without it.
