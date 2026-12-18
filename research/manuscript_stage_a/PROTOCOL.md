# Stage A manuscript integration protocol, 18 December 2026

Authority: author's supplied Stage A handoff, retained privately with all three
embedded inputs verified against their exact SHA256 values. Base remote main
and unchanged DPM branch: 483f1618509105e35fdb3b92d514c3f7f52d9b3b.
Integration branch: research/mti-stage-a-manuscript, separate worktree.
The original checkout remains intact. There are 640 tracked baseline files;
562 previously protected files are a subset, not the new baseline count.

Narrow manuscript exception: the following existing files may change:
paper/manuscript.tex, paper/abstract.tex, paper/contact.tex,
paper/contact-inference.tex, paper/discussion.tex, paper/references.tex,
paper/supplement.tex, paper/supp-contact.tex, paper/supp-legacy.tex,
paper/supp-rank.tex. New mathematical inputs paper/supp-minimax.tex and
paper/supp-stability.tex may be added. Everything else is byte/mode protected.
All new review, scripts, compact evidence and durable generated principal PDFs
belong under research/manuscript_stage_a/. Principal PDFs are ignored by the
existing paper convention, so clean builds stay private and durable copies are
provided in this new review namespace; no transient TeX auxiliaries enter Git.
No build dependency or figure/table/data modification is planned.

Scientific rules: no fits, stochastic qualification, SBC, new prior banks,
pilot/confirmation, policy/default changes, Stage16 reopening or old worker
resumption. No old /data record, ledger, source lock or checksum is edited.
Off-scope preservation is checked directly against this task's before manifest;
old assertions remain assertions about their exact historical checkpoint.
Unrelated running work is untouched. No scheduler submission is needed.

New engineering ceiling: 2 aggregate CPU-hours, zero stochastic allocation,
one-thread numerical settings. The task ledger charges subprocess CPU and
failed attempts, plus a 300 CPU-second administrative allowance for read-only
inspection, literature/network preparation, visual review and Git operations.
No inherited allowance. No system/package changes or native optimization.

Proof gate: review every result and derivation, including local empirical process
remainders/localization and conditional versus joint BB inference, before
promotion. Repair an identified gap or narrow claims; do not merge a known
invalid central theorem. Source priority is provisional, not a certificate.
Keep the classical shorth width/location distinction attributed explicitly.
Integrate sharp unrestricted reliability plus rank distinction, and transfer only
conditional deterministic target stability/counterexamples from the opt-in note.
No new prior or sampler is adopted.

Verification: independent embedded exact arithmetic; existing paper mathematical,
prose, convex-order and frozen-table reproduction checks with fresh destinations;
additional deterministic adversarial/stability checks; all applicable regression
tests with unchanged inputs. The earlier 130-test DPM receipt is historical
evidence, not 130 tests freshly executed in this task. Unrelated sampler/C++/SBC
checks are not rerun for text edits and must be listed explicitly as inherited.
Build manuscript and supplement in fresh copies using paper/build.sh; render
and inspect every final page, resolve references/citations and layout problems.
Do not update frozen table/figure bytes to make a re-render match.

Delivery gate: all substantive items dispositioned; mathematical statements and
abstract aligned; actual checks/builds pass; changed paths within allowlist;
off-scope 640-file baseline bytes/modes, companions and DPM branch preserved;
remote main ancestry rechecked. Normal non-force push of own integration branch
and main, followed by exact remote readback and clean detached final-tree audit.
No duplicate historical archive is necessary. Publication SHA is recorded
privately after delivery; metadata never claims to contain its own commit hash.
