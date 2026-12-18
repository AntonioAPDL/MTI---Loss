# Stage A: advisor review and next-session handoff

The revision is ready for coauthor mathematical and editorial review. The main
paper now connects constrained population geometry, population-functional
inference at contact, and finite-interval reporting reliability. It does not
depend on qualifying a DPM. No known fatal proof issue remains after this
review; independent expert review and priority assessment remain necessary.

## Results and corrections

The main paper proves the exact unrestricted reliability
`1-max(c,1/(1+eta^2))^n`, including randomized finite reports, and derives the
general sample-size threshold. At c=.90, eta=.10, the exact minimum is 302.
This is an existence benchmark without a width requirement. The observed-rank
bounds remain distinct; the result does not make the range width-optimal.

The contact proof now makes the moving feasible boundary, empirical-process
remainders, measurable tie selection, Brownian tightness and finite zero-price
event explicit. Classical root-n shorth width and cube-root location receive
proper attribution. At fixed smooth positive contact, directional endpoint
percentiles fail pointwise, while ideal width percentiles have nominal
asymptotic coverage. The joint mark variance is twice the conditional posterior
variance. Finite frozen experiments do not demonstrate the endpoint collapse;
their unfavorable coverage remains reported.

Loss integrability, the nonconvex distinct-root domain, common fractional
endpoint allocation, degenerate zero width, endpoint differentiability and
influence-function qualifications are corrected. Established residual-product,
shadow and trimming results are credited. The early tolerance paper is treated
as a superseded preliminary manuscript, with minimal honest provenance.

The supplement adds W2 moment/window bounds, compact feasible-recovery value
consistency, and uniform-tie and remote-exponential counterexamples. Width and
paired price may be stable while selected intervals and contact events are
unstable. Posterior mapping is conditional on separately established W2
concentration and all geometric hypotheses. No generic DPM consistency,
Bernstein-von Mises theorem, calibrated price interval or universal bootstrap
remedy is claimed. Prior A, variance-floor, splice, residual/partition and
sampler engineering remain separate. Optional width envelopes and quantitative
location rates add unnecessary scope and are deferred.

## Evidence and limits

See [PROOF_LEDGER.md](PROOF_LEDGER.md), [PRIORITY.md](PRIORITY.md), and the
machine-readable [edit ledger](evidence/edit-ledger.json). Classical shorth,
tolerance, mean-contamination and transport antecedents overlap substantially.
The precise joint reliability and positive-contact conclusions are potentially
distinctive, with priority provisional. The priority record distinguishes full
primary text, deposited metadata, earlier receipts and failed retrievals;
no exhaustive search or advisor endorsement is asserted.

Nine verification commands passed: nine new deterministic unit tests, six
existing transport regressions, six existing arithmetic/prose/display commands,
and the independently supplied arithmetic script. Five derived TeX tables
match their baseline bytes; 1,304 numerical claim/source rows are traced.
The convex-order checker covers 240 LP fixtures, not new scientific datasets.
An additional rerun of the nine new tests passed and is not counted twice.
The historical 130-test DPM suite is inherited at the exact baseline; unrelated
sampler/native/bank and sanitizer checks were not rerun for manuscript edits.
Historical sanitizer runtime limitations remain documented, not converted to
a pass. The original raw inventory audit is inherited; saved descriptive
tables were freshly reproduced.

Both canonical documents compile, 19 pages each. All 38 final rendered pages
were inspected, including equations, captions, tables and references. No
clipping, unresolved references/citations, overfull boxes or unreviewed build
warnings remain. The supplement contents run onto page S2; this ordinary
pagination was reviewed and does not obscure the proof. Durable PDFs are
[manuscript](artifacts/MTI_Manuscript.pdf) and
[supplement](artifacts/MTI_Supplement.pdf). Their exact source and PDF hashes,
logs and visual receipt are in `evidence/`.

All 640 baseline paths are accounted for: ten intentional current-paper edits,
630 unchanged off-scope files, and two new supplementary inputs. Bytes,
filesystem modes and Git modes are recorded. The original checkout remains
unchanged. One new-worktree checkout group-write bit was normalized to its
baseline filesystem mode after a preservation check correctly rejected it;
the failed attempt remains charged and documented. All 62,920 indexed
historical manifests and the bytes of three prior archives were freshly
rehashed. The earlier 210,834 raw-payload/member-mode recovery checks are
inherited, not rerun. No large archive was duplicated or unpacked.

Stage16 remains closed: 48,000 functional and 180,000 reporting datasets,
all figure/table assets, Strict/Dense policies and defaults are unchanged.
Hamburg's 5.51 micrometer and Ottawa's zero volume-band width cost remain
measured-inventory illustrations, without future-lot or physical-sieving
validation. No new stochastic dataset, fit, prior bank, SBC run, scheduler
submission or scientific worker was launched or resumed. No unrelated work
was interrupted. No package, compiler or system installation was performed.

## Reproduce and resume

The verified starting main and preserved DPM branch were
`483f1618509105e35fdb3b92d514c3f7f52d9b3b`; audit
`29e301acfde2ddd969160bc8d1953bdb275cada6` remains reachable.
The integration branch is `research/mti-stage-a-manuscript`.
The publication receipt records exact final refs without a recursive own SHA.
The pre-existing checkout at
`/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos/MTI-STAGE16`
is intentionally left clean at its old local main, preserving another
worktree. Use the integration worktree or the final detached audit worktree
for the revision; do not interpret the preserved checkout as current main.

Private task root:
`/data/muscat_data/jaguir26/mti_bayesian_population_runs/manuscript_stage_a_20261218`.
It retains inputs, primary literature, all build attempts and renders,
resource accounting and publication readback. The review scripts use
`MTI_STAGE_A_WORK` for fresh destinations; never point this at historical
evidence. Use the existing Python environment:

```bash
MTI_PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
"$MTI_PY" -m unittest -v research.manuscript_stage_a.checks
"$MTI_PY" -m unittest -v research.bayesian_population.dpm_target_qualification.tests.Transport
```

For all nine commands, select a new private task root, copy the supplied
`evidence/review-input/MTI_StageA_checks.py` into its `review-input/`, and set
`MTI_STAGE_A_WORK` to that root before running
`"$MTI_PY" -m research.manuscript_stage_a.validate`. The suite uses fresh
transport-fixture and display outputs and never calls a scientific fit CLI.
For a clean canonical build, run
`"$MTI_PY" -m research.manuscript_stage_a.build` with the same fresh root;
it copies `paper/` and invokes unchanged `bash build.sh`. SOURCE_DATE_EPOCH
and exact tool versions are recorded. `finalize.py` packages this session's
already verified private receipts; its arguments name explicit build and
validation attempts, preventing accidental selection of an older PDF.

Next session: review Theorem 1 and its moving-boundary/conditional argument,
Theorem 2's quantifiers and width caveat, and Proposition S4.2's recovery and
localization assumptions with a coauthor. Obtain unavailable originals where
feasible and settle priority wording before submission. Review the prose and
finite-inventory interpretation. None of these steps requires waiting for
jobs or running DPM qualification; any future stochastic study needs separate
scientific design and resource authorization.
