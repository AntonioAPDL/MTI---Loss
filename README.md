# Short Tolerance Intervals under a Retained-Mean Constraint

Successor to the Stage 16 manuscript, maintained on `main` at [AntonioAPDL/MTI---Loss](https://github.com/AntonioAPDL/MTI---Loss). The original paper history ends at `4fe22b78d3dba5e1803be04ee843f7f700d9bb5e`; the following organization commit places the manuscript under `paper/` alongside `run16/`. Legacy RQR-GIBBS and MTI-EXTENSIONS are separate projects.

The [article](paper/editorial/artifacts/MTI_Manuscript.pdf) includes appendices A–E and one bibliography. Build it with `bash paper/build.sh`. The source is [manuscript.tex](paper/manuscript.tex). The [revision report](paper/editorial/README.md) records the preservation checks and coauthor review questions.

The Stage 16 evaluation is closed. The code, summaries and ledger in run16/ are reference copies. From that directory check `sha256sum -c --quiet frozen.sha`. For instructions on the original archive see run16/README.md. Use its production instructions only inside an isolated extraction of the two original ZIPs. The replication ZIP includes the archive manifest and paired matrices. The predictions ZIP supplies the 2,280 shards needed to avoid refitting. The command runner.py production WILL generate any missing batches. Never run it in this source checkout. Future methods require a separate protocol and fresh streams.

The two inventories describe finite populations. Use paper/inventory/recheck.py in a disposable copy. Its source CSVs are downloaded when missing and verified before analysis. No raw inventory, private data or third-party papers are tracked. The earlier exploratory application archive has its own procedures and targets.
