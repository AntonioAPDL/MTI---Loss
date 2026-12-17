# Revision checks and displays

These resources derive manuscript displays from the frozen summaries. They do
not fit observations or change `run16/`. The original requirements are in
`../../run16/requirements.txt` relative to this directory.

From the repository root, using an environment with those packages:

```bash
python paper/revision/contact_check.py
python paper/revision/rank_check.py
python paper/revision/calculation_checks.py
python paper/revision/prose_check.py
python paper/revision/convex_order_check.py
python paper/revision/verify_and_build.py --output /absolute/disposable/directory
```

The contact script reproduces the supplied high-precision calculation. The
calculation checks instead solve for measurement endpoints directly and check
the mass/first-moment integrals, augmentation identity and Gaussian-root tilt.
The rank script uses exact integer sums, a separate beta/binomial calculation
and small sign-path enumeration. Numerical checks do not constitute an
external review of the probabilistic proofs.

The convex-order check independently minimizes stop-loss expectations over
all fractional selections of fixed mass and first moment on finite supports.
It checks boundary atoms and the zero-shift retained/full/rejected comparison;
the main article supplies the proof and credits the known shadow property.
`../../research/rb_decision/` contains a separate optional integration note and
deterministic helper. It is not used in the article's reporting procedure or
its frozen validation.

`verify_and_build.py` reads the unchanged `run16/out/` CSVs and the small
`inventory_audit.csv`, checks the primary anchors and creates the TeX tables,
inventory figure and `claims.csv`. The latter records the source, filter,
units, denominator and display rounding for 1,304 numerical entries. Proof
constants are separately reproducible with the two mathematical scripts.

For raw inventory verification, place the original `hamburg-0000004.csv` and
`ottawa-0000009.csv` in a directory outside the repository and pass its absolute
path with `--raw-dir`. The public files are available at
`https://sand-atlas.scigem.com/assets/sands/` with those filenames. The script
verifies their SHA-256 values against `paper/inventory/log`, independently
enumerates the four constrained and unrestricted selections, and checks the
archived sensitivity rows before building the displays. No raw data are copied
into the repository. Without `--raw-dir`, the script reproduces the displays
from the saved derived table; that is not an independent raw-data reproduction.

The revised inventory figure uses actual numeric allowance positions and
unconnected evaluated points. `Free` is separated from that axis by a dashed
divider. Its zero baseline is the explicitly computed unconstrained width.
The other manuscript figures are the original frozen displays. Historical
`paper/figures.py` is retained for provenance; it is not required for this build
and does not generate the revised inventory display.

Copy `paper/` into a disposable directory, then run `bash build.sh` there.
The script compiles both `MTI_Manuscript.pdf` and `MTI_Supplement.pdf`; no model
fitting or network access is required. Build products belong outside the source
checkout. Do not run `runner.py production` to reproduce these displays.
