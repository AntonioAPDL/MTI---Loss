# Application feasibility and decision

Keep Hamburg/Ottawa as a measured-inventory illustration. Microspheres are a
plausible process question with essential missing information. The existing
Berkeley exercise is a supplementary benchmark. **None currently justifies a
new Bayesian future-population study.** Defer the DPM extension; completion of
the main paper does not depend on manufacturing an application.

## Evidence and deterministic reproduction

Fresh official [Hamburg](https://sand-atlas.scigem.com/sands/hamburg-0000004/)
and [Ottawa](https://sand-atlas.scigem.com/sands/ottawa-0000009/) CSV bytes match
the historical SHA256 digests in paper/inventory/log: 8,037 and 3,367 grains,
respectively. Private raw paths, exact hashes and sources are in
evidence/inventory-reproduction.json and source-access.json. The original
[Vego–Marks paper](https://arxiv.org/html/2502.07235v1), §§2–4, and
[technical documentation](https://sand-atlas.scigem.com/about.html) were read.
These specimens have 11 and 7.3 micrometer voxel sizes, respectively; neither
is a known physical support bound. The paper describes CC Attribution access;
raw records are not redistributed here, and no exact license version is
inferred from a metadata icon.

Equivalent-volume diameter is (6V/pi)^(1/3), with V in cubic micrometers.
Maximum discrepancies from the supplied diameter column are below
4.4e-13 micrometers. Equal-grain and V/sum(V) weights define different laws.
Volume share becomes mass share only under an appropriate common-density
assumption; it is not packed-bed volume. Full solid volumes are 643.936 and
231.150 cubic millimeters. Distinct diameters are 7,672 and 3,330, so tied
boundary grains must be kept together.

The existing whole-grain solver/reference was rerun, including all **24**
c=.80 rows at the recorded allowances 1, 5, 10, 25, 50 and 2000 micrometers.
The entire historical 144-row grid was not rerun. The four main selections,
free minima, five displayed TeX tables and 1,304 numerical claim displays
reproduce. No newly favorable allowance was selected.

| Inventory / target law | Closed band (um) | Count retained (%) | Volume retained (%) | Signed mean change under target law (um) | Width / free width (um) | Extra width (um) | Selected volume SD (um) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hamburg / number | 205.14–750.12 | 80.005 | 62.071 | -10.00 | 544.98 / 510.82 | 34.16 | 125.64 |
| Hamburg / volume | 447.71–905.38 | 44.619 | 80.002 | +9.62 | 457.67 / 452.16 | 5.51 | 116.54 |
| Ottawa / number | 450.87–561.44 | 80.012 | 83.087 | +9.86 | 110.57 / 107.47 | 3.10 | 26.74 |
| Ottawa / volume | 476.13–568.74 | 73.478 | 80.000 | +8.38 | 92.61 / 92.61 | 0.00 | 23.48 |

All four satisfy their actual unrounded content/absolute-mean constraints.
Hamburg number selection changes the **volume** mean by -102.959 um despite
meeting its own count-mean restriction. Its volume-constrained SD increases
from the free band's 115.414 to 116.536 um; the full inventory volume SD is
177.703 um. Width minimization is not variance minimization. At 25 um the
Hamburg volume penalty disappears; Ottawa volume price is already zero at
10 um and remains zero at 25. Ottawa can have a positive volume price at
1 or 5 um. The illustration's 80% and 10 um are not independently elicited
operating specifications.

## Candidate dossiers

| Required foundation | Hamburg/Ottawa future lots | Pharmaceutical microspheres | Existing Berkeley benchmark |
|---|---|---|---|
| Scientific decision and mean relevance | **Partial:** a narrow measured-diameter band with material retention is explicit; the process benefit of preserving this mean and acceptable displacement are unknown. | **Partial:** size classification and distribution spread matter; whether preserving a feed mean improves the actual decision is unestablished. | **No physical decision:** image-intensity selection is a defined mathematical benchmark; physical mean-preservation utility is absent. |
| Population / independent sampling | **No** future-lot design: two measured specimens, CT/segmentation dependence, not independent samples from a specified production population. | **Partial/unknown:** measurement repeats reported, no identified independent-lot population or particle-level sampling frame. | **Established only conditionally:** a fixed image corpus and specified crop generator; crops do not supply independent future photographs. |
| Data and measurement model | **Established inventory:** original files, units, voxel metadata and definitions. Sieve/sorter response, losses and held-out lots missing. | **Partial:** primary methods and S1 summaries accessible, raw/processed data not currently shared. Paired feed/fraction distributions and recovery denominators missing. | **Established benchmark archive:** reuse prior documented corpus/generator; not recollected or reanalyzed as a new application. |
| Independent tail/support information | **No:** measured extremes and voxel limits are not physical bounds or rare-component frequencies. | **No:** reported quantiles/apertures are not physical bounds or a high-tail moment guarantee. | **Partial only within the artificial generator:** pixel coding bounds do not establish a useful future-process model. |
| Independently grounded prior | **No:** no elicited lot variability, reference scale, sampling or tail assumptions. | **No:** no elicited batch model, censoring/recovery or tail-moment information. | **No need:** no scientific population-extrapolation decision identified. |
| Added value beyond BB / empirical selection | **No for the known lists:** census selection is exact for the measured inventory; no posterior is required. Future-lot extrapolation could change decisions only with additional evidence. | **Conditional:** potentially relevant for future batches/unmeasured tails, but presently unsupported; wrong extrapolation could misstate recovery and mean protection. | **Not justified:** benchmark extrapolation does not create an application benefit. |
| Independent validation feasible | **Partial:** prospectively measured independent lots plus calibrated selection/recovery could validate; none supplied. | **Partial:** independent feed/fraction batches and mass balances could validate; none supplied. | **No application validation:** held-out crops can assess the stipulated generator, not a physical future population. |

**Sand: ILLUSTRATION ONLY.** Preserve the two inventories together. Selecting
records by equivalent diameter is not setting calibrated sieve apertures.
Whole-unit selection is not fractional allocation. Weighted/dependent records
do not satisfy the unweighted iid rank theorem. The unfavorable historical
certificate pilot remains reported, not relabeled as validation of Strict.

**Microspheres: FEASIBLE WITH MISSING INFORMATION**, referring to a possible
data/process investigation, not an application-qualified posterior study.
[Wang et al., Pharmaceutics 18(2),180 (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12944294/),
Methods §§2.2–2.3.1, describes wet sieving and volume-based laser diffraction.
Its n=3 denotes independent measurements, not documented independent production
lots. The data statement withholds raw/processed data during an ongoing study.
No public feed-to-fraction recovery denominator or paired distribution records
were identified. Clinical/regulatory claims in that article are not adopted.

The [publisher S1 archive](https://mdpi-res.com/d_attachment/pharmaceutics/pharmaceutics-18-00180/article_deploy/pharmaceutics-18-00180-s001.zip)
was downloaded, integrity-tested and read. Table S1 gives unsieved versus
28–40 um fraction d(4,3) of 36.43 versus 36.50 um and Span 1.411 versus .517.
Thus aggregate means differ by .07 um while span falls by about 63.36%.
Its fraction d90=46.23 um and d10=27.70 um imply an 18.53 um central span,
larger than the nominal 12 um aperture band. Optical equivalent size is
not a hard sieve cut. The supplement's d(4,3) notation is used; the main text's
D[3,4] index notation is inconsistent. Aggregate quantiles and means do not
identify yield, retained-mean feasibility or a particle distribution. Do not
reconstruct particle records or volume-weight an already volume-weighted PSD.

**Berkeley: NOT JUSTIFIED** as a physical Bayesian population application.
It remains a supplementary conditional-generator benchmark; no additional
application is proposed. Its earlier results are inherited, not counted as
new reproduction or independent real-world evidence.

## Decision and conditional next step

No candidate reaches APPLICATION-JUSTIFIED FUTURE STUDY. There is consequently
no proposed prior, sampler implementation or new simulation in this delivery.
Use the specific [elicitation questionnaire](ELICITATION_QUESTIONS.md) if the
authors choose to seek independent process information later. No one has
been contacted.

A future proposal would first need a real decision owner and justified yield
basis, content and mean tolerance; independent batch/sampling/recovery facts;
credible tail and scale information with uncertainty; and separate validation
data. Only then choose the simplest adequate empirical/BB or population model.
Predeclare moment, fixed-action q and practical-error targets, paired reference
comparisons and resolution requirements before computing. Optimized width UQ
requires separate functional/action qualification. Own-model SBC, density fit
and the existence of finite per-draw moments cannot substitute for these facts.
