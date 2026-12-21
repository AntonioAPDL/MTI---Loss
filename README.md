# Short Tolerance Intervals under a Retained-Mean Constraint

Successor to the Stage 16 manuscript, maintained on `main` at [AntonioAPDL/MTI---Loss](https://github.com/AntonioAPDL/MTI---Loss). The original paper history ends at `4fe22b78d3dba5e1803be04ee843f7f700d9bb5e`; the following organization commit places the manuscript under `paper/` alongside `run16/`. Legacy RQR-GIBBS and MTI-EXTENSIONS are separate projects.

The initial GitHub/Overleaf import is preserved in the history, including its root `main.tex` template. The revised manuscript entry point is `paper/manuscript.tex`, and the supplement entry point is `paper/supplement.tex`; use the build command below for both documents.

The current working revision is the main paper and consolidates worthwhile
interval-target material from the earlier tolerance draft, which the author
has retired from submission. Both public preliminary manuscripts are cited;
regression and dynamic modeling remain in the separate companion. The working
revision adds theory at the critical mean allowance and a supplementary proof document without
changing the frozen numerical study. Its mathematical checks are internal;
independent coauthor review of the endpoint and reliability proofs and their
novelty remains necessary before submission.

The current [manuscript PDF](paper/editorial/artifacts/MTI_Manuscript.pdf),
[supplement PDF](paper/editorial/artifacts/MTI_Supplement.pdf) and
[revision report](paper/editorial/README.md) are available together under
`paper/editorial/`.

Build the manuscript with `cd paper && bash build.sh` in a normal TeX Live environment. No simulation is required. The TeX files include article text and numbers. Review changes against the archived CSVs before committing.

The build now produces both `MTI_Manuscript.pdf` and `MTI_Supplement.pdf`.
Use a disposable copy for build products. `paper/revision/README.md` describes
the deterministic contact/rank checks, numerical claim table and inventory
display builder. The main and supplementary sources are self-contained under
`paper/`; no external citation database or production run is needed to compile.

The Stage 16 evaluation is closed. The code, summaries and ledger in run16/ are reference copies. From that directory check `sha256sum -c --quiet frozen.sha`. For instructions on the original archive see run16/README.md. Use its production instructions only inside an isolated extraction of the two original ZIPs. The replication ZIP includes the archive manifest and paired matrices. The predictions ZIP supplies the 2,280 shards needed to avoid refitting. The command runner.py production WILL generate any missing batches. Never run it in this source checkout. Future methods require a separate protocol and fresh streams.

The two inventories describe finite populations. Use paper/inventory/recheck.py in a disposable copy. Its source CSVs are downloaded when missing and verified before analysis. No raw inventory, private data or third-party papers are tracked. The earlier exploratory application archive has its own procedures and targets.
