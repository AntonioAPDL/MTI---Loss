# Post-B.3 handoff — 21 December 2026

The main paper is internally ready for coauthor review. The application audit
does not justify a new population-model study; defer DPM. Read EXECUTIVE.md,
DECISION.md and the revised PDFs first. No new scientific run is waiting.

## Exact source and output locations

| Item | Location / source |
|---|---|
| Repository | https://github.com/AntonioAPDL/MTI---Loss |
| Main | https://github.com/AntonioAPDL/MTI---Loss/tree/main |
| Dedicated branch | https://github.com/AntonioAPDL/MTI---Loss/tree/research/mti-post-b3-manuscript-application |
| Verified starting main / B.3 delivery | cbc621723bf2e37b71b05ed61608d591912993b5 |
| Historical B.3 sampling source | 6312f0c5ac9e8a6131242229a58af3777cbc603d |
| Scope registration | ad64139c7d9288962bdc65da631226a4a2359c1b |
| Canonical manuscript source revision | f7d0b9547da57082486dfe98cf94a0f4f38e2a2c |
| New Jerez private root | /data/muscat_data/jaguir26/mti_bayesian_population_runs/manuscript_post_b3_20261221 |
| Working checkout | private root / worktree |
| Canonical TeX | worktree/paper/manuscript.tex and paper/supplement.tex |
| Current PDFs | worktree/research/manuscript_post_b3/artifacts/MTI_Manuscript.pdf and MTI_Supplement.pdf |
| Reports / evidence | worktree/research/manuscript_post_b3/ |
| Private raw originals | private root / raw; exact source receipt in evidence/source-access.json |
| Private primary texts / render images | private root / primary-text and renders |
| Initial build | private root / canonical_build/builds/1797867487438763429 |
| Independent identical build | private root / reproducible_build/paper |
| Final validation | private root / final_checks/validation/1797868221441443096 |
| Interpreter | /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python |
| Final exact Git / recovery / resource readbacks | private root / FINAL_REMOTE.json, FINAL_RECOVERY.json, FINAL_RESOURCES.json |

The final delivery commit is read from Git and recorded after commitment and
push in FINAL_REMOTE.json. A document cannot truthfully embed the hash of the
commit that contains that same document. The source revision above fixes the
five paper files; later commits add review/evidence and correct only new check
code, leaving those source/build hashes unchanged.

## Reproduce without reopening science

Use an owned checkout and fresh output directories. Set
OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1 and
NUMEXPR_NUM_THREADS=1. The existing environment is sufficient.

Portable committed-payload verification:

```bash
python -m research.manuscript_post_b3.verify
python -m unittest -v research.manuscript_post_b3.checks
```

The first command requires a clean checkout containing the final manifest.
It verifies baseline ancestry, immutable tracked bytes/Git modes, current
paper/source/PDF hashes and exact payload coverage. Original filesystem modes,
companion HEAD/status and external frozen seal receipts are additionally
verified in the original private execution context.

Existing validation requires a fresh MTI_STAGE_A_WORK directory and its supplied
arithmetic prerequisite; never point it at the historical Stage A root:

```bash
mkdir -p "$MTI_STAGE_A_WORK/review-input"
cp research/manuscript_stage_a/evidence/review-input/MTI_StageA_checks.py "$MTI_STAGE_A_WORK/review-input/"
python -m research.manuscript_stage_a.validate
```

This runs the nine relevant commands and15 inherited unit tests. Four new unit
tests above bring the distinct count to19. See TEST_REPORT.md for failures,
corrections and inherited checks that were not rerun. Final logs are committed
compactly; full build/readable primary texts remain private.

Canonical build, in another fresh copy/output root:

```bash
python -m research.manuscript_stage_a.build
```

With MTI_STAGE_A_WORK set freshly, this copies paper/ and invokes unchanged
build.sh, three pdflatex passes/document. It records a pending-review receipt,
not automatic visual approval. Two such builds in this task already produced
identical PDFs. A genuinely edited future version needs fresh inspection.

Fresh original retrieval and inventory reproduction are in sources.py and
inventory.py. They deliberately use exclusive fresh destinations; do not
reinvoke them into the completed private root. Copy the verified raw files
to a fresh directory if reproducing the canonical --raw-dir display command.
Do not use any production CLI. The previous144-row inventory audit and all
stochastic stages are historical evidence, not tasks left to run.

The small private handoff_payload.tar archive contains only the new namespace
and five changed paper paths, indexed in FINAL_RECOVERY.json. It is an
incremental review payload, not a replacement for repository history or
replication archives. Recovery uses the full Git ancestry and final manifest.
No raw inventory, copyrighted article or private posterior bank is published.

## Questions for Bruno, Raquel and Thanos

These are suggested questions, not evidence of contact, approval or assigned
responsibility:

1. Does the moving feasible comparator, local empirical-process bound and
   coupled half-line argmin argument in S1 justify the exact stated hypotheses?
   Is the conditional BB expectation/Markov argument and width quantile
   inversion explicit enough? Should the fixed true allowance be emphasized
   elsewhere without implying local uniformity?
2. Are the unrestricted finite-report quantifiers, limit order, anchor
   construction and lack of a width consequence in Theorem2 unambiguous?
   Does specialist tolerance literature contain this exact combined formula?
3. Is the originality/contribution boundary convincing relative to RQR,
   trimmed barycenters/shadows, shorth, calibrated tolerance and mean
   contamination? Which inaccessible original should a human obtain?
4. Does the concise distinction among BB functional inference, a proper
   population model and generalized loss updating give the Bayesian component
   its appropriate role without promising a generative or calibrated model?
5. Is retained mean useful for the intended material process? Which yield
   basis, external tolerance, lot hierarchy and recovery measurements exist?
   Is the known-inventory example sufficient for the article?

For an application, use ELICITATION_QUESTIONS.md and obtain independent facts
before proposing a model. Unanswered questions remain unknown; no practical
prior, tail bound or prospective simulation is silently inferred.

## Resources and stopping point

This stage has its own8 CPU-hour cap and initial1-hour delivery reserve;
none is inherited from B.3. Actual top-level self/waited-child measurements,
failed checks, conservative administrative allowances, wall time and disk
are in usage.jsonl and FINAL_RESOURCES.json. Child wrapper ledgers are not
summed a second time. At most four single-thread deterministic workers were
allowed; actual numerical concurrency remained at most three.

All work is foreground and bounded. No new stochastic job, scheduler submission,
background supervisor, external message, publication or automatic next stage
is part of this delivery. The next action is coauthor scientific/editorial
review and an author decision about whether independent application information
is worth seeking. Stage16 and every prior scientific verdict remain closed.
