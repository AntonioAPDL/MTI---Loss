# Stage 16 replication · 17 December 2026

The two folders run16 and paper are siblings. This is a local evaluation freeze. Validation data have now been seen. Preserve a clean copy and use new streams for any future development. No prior, method, law or margin was refitted on these results. Full prediction shards are supplied separately. All commands below use the replication root.

## Rebuild

Use Linux, g++ with libstdc++ (reference version in system.txt), Python 3.12 and standard DejaVu fonts. Use ordinary TeX Live with pdflatex, natbib, caption, fancyhdr, amsmath, amssymb, amsthm, booktabs, geometry, graphicx and hyperref. The local environment used explicit font paths. Compiled objects are excluded. Do not disable Python assertions. Use a fresh virtual environment.

```bash
sha256sum -c --quiet manifest.sha
cd run16
sha256sum -c --quiet frozen.sha
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
source ./env
mkdir -p out
bash build.sh
python3 validate.py
python3 audit.py
python3 -c 'from verify import test;test()'
python3 preflight.py
python3 runner.py test
python3 aggregate.py test
python3 supplemental.py
python3 certificate.py
# For a scoring replay, unpack Stage16_Predictions.zip at the replication root first.
# In a fresh extraction with only the ledger this command fits all datasets.
python3 -u runner.py production
python3 -u aggregate.py production
python3 supplemental.py production
python3 mechanism.py
python3 release_check.py
python3 ../paper/figures.py production
python3 report.py
cd ../paper
bash build.sh
# Optional networked inventory check, verifies SHA-256 before analysis
python3 inventory/recheck.py
```

The mild negative boundary at n=100 and allowance .25 has just one feasible report in production. Its SE is undefined. Fixture summaries with just one reporting dataset have undefined sample SE. NumPy warns in those cases. The fixture files in dry and smoke never contribute to production results. Timing, PDF metadata and file hashes can vary by platform. C++ random distribution implementations can differ across standard libraries. Use the archived shards for exact input replay. The internal freeze covers prediction, scoring, build configuration, and the plan. The supplemental checks, exposition and displays were written separately.

## Data dictionary

* stage16.csv gives the exact cell IDs. Each file fits/CCC_JJJJJ.npz stores 100 dataset indices starting at JJJJJ. Metadata columns are dataset, original multiplier, latent count or −1, observed count above or equal to 10 in reference units, upper and lower 32 bits of the seed. errors is a JSON array. For protection, pred columns are dataset and design.pcols, with method codes indexed from zero in runner.methods. Dense is a distribution, so distinct actions can give the same interval. For functional cells pred columns are dataset and design.fcols. Endpoints, widths and prices are in multiplied units. Tilt limits are standardized. Original posterior draws can be regenerated with the saved seeds.
* out/function.csv reports realized endpoint-pair metrics. Its price column subtracts the population free width and can be negative. For posterior inference use out/coverage.csv key Price, paired within draws. Key W is a scalar posterior width. Column binding means a positive width increment. elo and ehi are average empirical standardized shift limits, envlo and envhi average the outer marginal posterior limits. There is no simultaneous probability interpretation. NA includes nonunique endpoints, infeasible boundaries and undefined standard errors.
* out/pairs_LAW.npz holds per-dataset matrices indexed by primary method, with columns width in population SD units, mass, signed standardized shift, mass pass, displacement pass, joint pass, absolute standardized shift. Dense integrates over its action probabilities. counts gives latent and observed counts separately. out/protection.csv gives weighted realized width quantiles. out/groups.csv and counts.csv give descriptive strata. out/checks.csv reports numerical check counts by step, −1 denotes no check. Hybrid uses the raw check only as a diagnostic. out/outliers.csv identifies the largest 1% by absolute paired width difference per law, all retained. out/near.csv stores high-precision reviews. out/contrasts.csv contains Strict minus Dense. passBoth applies the complete three-part gate.
* Only run the commands above. Legacy scripts provide imported functions and historical tests. Running them as standalone studies could overwrite files. The code for competing variants is included for reproducibility. Historical simulation outputs were excluded. The frozen files Plan.py and layout.py document the original plan and are not used to produce this report.
* The working paper is independent of prior repositories. It has no invented author list. The external Sand Atlas inventories are retrieved by inventory/recheck.py. The other inventory CSVs are derived summaries, including the original cross-check targets. This application has no role in training or validation.
