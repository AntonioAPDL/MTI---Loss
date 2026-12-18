# Engineering artifacts and replay

The public source is on `research/mti-bayesian-population` in
https://github.com/AntonioAPDL/MTI---Loss. Exact code/config and input evidence
hashes are in evidence/provenance.json. The protocol/seed commit is
4f1cc33f24474634948944c90ec5d03483475698; the engine/test commit is
cad664625b33f3c7309094e0326429d7f21fc037. Compact public tables are derived
engineering records; they are not a confirmation lock or a scientific dataset.

Large arrays, the PDF and build logs are outside Git. archive_manifest.json
records their portable filenames, sizes and SHA256 hashes. On the delivery
server the archive is under the configured MTI_BP_WORK/archives directory and
the PDF under MTI_BP_WORK/report/report.pdf. The local session handoff records
absolute paths; none is required for another machine. Obtain the archive from
the project owner rather than assuming a public artifact host exists.

To verify and unpack into a new personal scratch directory, use the exact hash
from archive_manifest.json:

```bash
sha256sum mti-bp-engineering-20261217.tar.gz
mkdir -p ~/scratch/mti-bp-replay
tar -xzf mti-bp-engineering-20261217.tar.gz -C ~/scratch/mti-bp-replay
export MTI_BP_WORK=~/scratch/mti-bp-replay/mti-bp-engineering
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

The archive's raw-file-manifest.json lists SHA256 and byte length for each
payload file. It contains prior banks, four full-budget initial chain banks,
six deterministic extensions, two K40 banks, the K1 diagnostic records, both
DP failure records, sealed release-fixture primary/refined draws and paths,
all failed/passed test logs, protected-byte map, workflow gate checks and the
built report. Initial prior/diagnostic artifacts are retained with their
amendment history; they are not pooled with current results. Disposable native
libraries and the frozen-source compatibility export are excluded; rebuild
those from the preserved Git history. No production predictions exist.

From a disposable checkout of the engine commit, use the pinned Python
requirements.lock and installed R posterior 1.7.0. For read-only evidence replay:

```bash
python -m research.bayesian_population.cli replay --directory "$MTI_BP_WORK/engineering-rehearsal-release"
python -m research.bayesian_population.cli build
python -m research.bayesian_population.cli test
python -m research.bayesian_population.cli pilot
python -m research.bayesian_population.cli pilot --target operational
```

The tests independently rebuild/read disposable compatibility artifacts; the
original paper and frozen source are untouched. The archived report is the
exact delivered PDF. In the final feature-branch checkout, `cli report`
rebuilds it from report.tex and reviewed evidence CSVs without fitting. PDF
creation dates may change its bytes on a later rebuild. The committed source
and evidence hashes establish its scientific contents, while the delivered
PDF's own hash establishes this build's identity.

To rerun the bounded numerical fixture, use a fresh MTI_BP_WORK root and
`cli build` followed by `cli rehearsal --execute`. The fixture's seeds are
coordinate 83 of the engineering master; its saved data are linspace(-1,2,21).
It performs BB/DP paths only, not a population development study. Compare its
saved draws and tolerance outcome; do not turn a failed gate into approval.
For other checks, the unit suite, check_oracles, priors, benchmark and sbc
modules specify their own engineering/prior/SBC streams. Full retained
mixture arrays and diagnostic CSVs permit independent calculation of means,
SDs and target traces even when finite samples of a slow chain differ on replay.

No approved command starts the development or confirmation panels in this
delivery. Engineering gate=false; resource authorization=false; tier unselected;
confirmation.lock.json absent. The dry-run schedules are 1,536 functional and
576 operational model jobs; completed registered datasets=0. `aggregate`
lists missing keys without generating any samples, and `fit-only --execute`
refuses expansion at the engineering gate. No main-paper source or default
procedure is changed by extracting this archive.

The complete observed Python package snapshot (including transitive rendering
dependencies) is evidence/environment.lock; requirements.lock pins the directly
used numerical/report packages. The PDF build used the server's existing TeX
Live and float package. No package was installed globally.

## Computational validation v1 artifacts

The bounded follow-up is separate from the first archive above. Its portable
receipt is `evidence/comp_validation_v1/archive_manifest.json`, containing the
new filename, byte count, SHA256 and full payload readback result. Its tar root
is `mti-bp-validation/cv1`. This archive includes versioned failures, complete
saved diagnostic fits, both numerical-extraction versions, fixed-action banks,
profiles, native build identities, source/config provenance, resource ledger
and report PDFs. Compiled ELF binaries and Python caches are excluded.

Obtain the two archives from the owner; the original 90.5 MB archive is a
checksummed dependency, not duplicated in the new archive. Verify each whole
archive hash, then the embedded relative raw-file-manifest.json payload hashes
before analysis. Extract to a new directory; never unpack over old research.

```bash
mkdir -p ~/scratch/mti-validation-review
# First verify the exact hashes in the two public archive manifests.
tar -xzf mti-bp-engineering-20261217.tar.gz -C ~/scratch/mti-validation-review
tar -xzf mti-bp-validation-cv1-20261217.tar.gz -C ~/scratch/mti-validation-review
export MTI_BP_INPUTS=~/scratch/mti-validation-review/mti-bp-engineering
# Existing archived evidence is read-only; fresh executions use another root.
export MTI_BP_WORK=~/scratch/mti-validation-new-run
```

Use VALIDATION_API.md for rebuilding and tests. The archived stage provenance
pins source versions for historical replay; a current-code resume must reject
old-source caches. Benchmark arrays are numerical-only when posterior gates
fail. A passing member hash proves preservation, not scientific correctness.
The packaging invocation itself is outside its archive's resource-ledger cutoff;
its final measured usage is in the separate delivery record. No scientific
work or additional experiments follow publication.
