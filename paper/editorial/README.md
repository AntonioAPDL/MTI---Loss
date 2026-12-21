# Short Tolerance Intervals under a Retained-Mean Constraint

[Manuscript, 16 pages](artifacts/MTI_Manuscript.pdf) · [Supplement, 22 pages](artifacts/MTI_Supplement.pdf) · [Checks](verification.json) · [Preceding review](https://github.com/AntonioAPDL/MTI---Loss/tree/613cb2731791be10d06510880b01b96efed49cb5/paper/editorial)

## Competitor and terminology amendment

Section 5.4 and Tables S3–S4 distinguish the new retrospective summaries
from the original five procedures and their multiplicity adjustment. At
n = 500, content .90 and allowance .10, Shortest attained content at least
98.55% of the time per law but joint success at most 0.10%. The empirical
constraint increased joint success to 44.6–83.1%. BB had higher joint success
and larger mean width than Empirical for every law. This compares complete
rules including the BB thresholds and fallback. It cannot isolate the effect
of posterior uncertainty alone.

BB was shorter on average than the once-trimmed range in all 15 populations,
with lower joint success throughout. Only the latter has the stated .9585
uniform joint lower bound. The primary paired tests against Randomized
remain unchanged. Below was adverse and extreme differences mattered on
Stretch. There is no matched-reliability superiority claim or extrapolation
to other reporting settings.

The critical mean allowance now names the boundary in Sections 2–3.
All five proposition statements and assumptions are preserved apart from
titles. Table 4 compares three bands for each inventory and weighting.
In Hamburg, volume-weighted displacement fell 60.4% for 1.2% more width
relative to the shortest band. The central band also satisfied the allowance.
Ottawa needed no extra volume-weighted width. These are inventory decisions.

## Reproduction

BB, Randomized, the once-trimmed range and Wilks correspond to Strict,
Dense, Trim1 and Ref463 in the archive. Central uses ranks 17 and 484.
The symmetric Wilks pair uses 19 and 482. The two-sided Young–Mathew
calculation follows the companion's tolerance 3.0.0 package call.
The archive identifiers, native code and results remain unchanged.

In a disposable checkout, set FITS to the extracted prediction archive's
run16/fits directory and GRAINS to the directory containing both original
inventory CSVs. The output directory must be fresh. No new seeds are used.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SOURCE_DATE_EPOCH=1797595200 FORCE_SOURCE_DATE=1
work=$(mktemp -d)
bash run16/build.sh
(cd run16 && python ../paper/editorial/replay.py "$FITS" "$work/replay")
Rscript paper/editorial/check_ym.R "$work/replay"
cmp "$work/replay/comparison.csv" paper/editorial/comparison.csv
python paper/editorial/inventory.py "$GRAINS" "$work/inventory.tex"
cmp "$work/inventory.tex" paper/editorial/inventory_rows.tex
python paper/editorial/verify.py --output "$work/checks"
python paper/editorial/figures.py
bash paper/build.sh
```

Both ZIP digests, 34 frozen checks and 1,800 reporting shard hashes passed.
The replay matched archived identifiers, randomization seeds and fixed
endpoints on all 180,000 samples. Floating point differences in scale
required relative tolerance 2e-15 and endpoint checks used 2e-13.
A tail-sum sweep and exhaustive prefix-sum search agreed. An independent
evaluation of generating-law moments reproduced the scores. Package calls
agreed for the first eight samples per law. Beta and binomial calculations
agreed. The raw inventories matched their hashes. Sorted weighted quantiles
and grouped masses gave identical central limits, and an independent
right-endpoint search recovered the archived shortest and constrained bands.

All ten checks including 17 tests and 1,304 original ledger rows passed.
The structural verifier retains baseline d4578d5. Displays reproduced, both
clean PDF builds matched byte for byte, and all 38 pages and 45 labels were
reviewed. One harmless underfull line remains in S3.

## Coauthor review

Independently check S3 localization, the moving feasible set and conditional
bootstrap step, S5 quantifiers and boundary cases, and S6 containment
directions. Review priority of the coupled critical-allowance limits and
combined reliability formula. The unrestricted maximin result has no width
restriction. No human proof certification or novelty determination is implied.
