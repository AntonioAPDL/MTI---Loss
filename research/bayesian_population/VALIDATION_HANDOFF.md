# Computational validation v1 handoff

Stop at engineering handoff. The bounded plan is implemented; negative and
unresolved gates are retained. No scientific development/confirmation datasets
ran, no lock exists, no procedure is promoted, and the main paper remains as it
was. Read VALIDATION_DECISION.md and VALIDATION_REPORT.md before using this work.

Initial refs were main 00abac6d46cbd809d3f3a461167c74785f5d095d and research
51bbc5d80fcbbc90bfaffb35fed9e423deb5cb62. All history is preserved. The full
corrected-bank extraction was pinned by commit 744f9f5 and its immutable source
maps; later changes add reporting, input validation and explicit serialization,
without changing the finite valid-case numerical algorithm. Final source has a
separate matched-curve parity replay and core/integration checks. Exact published
main/feature HEADs are verified with git ls-remote in the local delivery receipt
and the final response (a commit cannot embed its own content hash).

Current code is under comp_validation/. Read THEORY.md for assumptions and
proofs, ROOT_BRACKET_V2.md for the numerical correction and tightening limits,
COLLAPSED_BLOCK_V1.md for the one invariant alternative, and VALIDATION_API.md
for explicit build/test/replay/cache/serial resume/report commands. Original
PROTOCOL.md, config.json, default sampler, frozen weighted source and original
failed evidence remain intact. The original scientific pipeline stays blocked.

Evidence is in evidence/comp_validation_v1/. Start with gates.csv,
claim_evidence.csv, test_matrix.csv, final_parity.csv, full_paths.csv,
root_correction.csv, posterior_diagnostics.csv, collapsed_summary.csv,
prior_moments.csv, prior_sensitivity.csv, fixed_action.csv and cost_estimate.csv.
Original 21/new 21 tests and 14 independent oracles are separate denominators.
The eight original root failures pass at the original tolerance; four 100x tighter
calls remain unresolved. Both 4,000-population corrected banks pass numerical
extraction; both posterior target gates fail. All 16 augmented sampler gates and
all three prior-sensitivity state gates fail. Empirical constant q events are unresolved.

The report's three-page PDF is generated outside Git under MTI_BP_WORK/cv1/report;
its source is validation_report.tex. The final layout was compiled twice and
all pages visually inspected. Source and compact evidence are committed; raw
chains, arrays, profiled runs, failed logs, draft/final PDFs and build records
are packaged outside Git. The new archive manifest is
`evidence/comp_validation_v1/archive_manifest.json`. ARTIFACTS.md gives extraction instructions.
Original 90.5 MB input archive is preserved with SHA256
8214007b3a4465de0a2a2bce3daf80910de557643513a67f4f98dc6b501f7f8f.
The new archive depends on that original input archive; obtain both from the owner.
No compiled binary is shipped as a trusted replacement for rebuilding source.

A new computer should clone the verified main, recreate requirements.lock and
R posterior 1.7.0, unpack both verified archives into separate personal roots,
set MTI_BP_INPUTS to the original engineering root and MTI_BP_WORK to a fresh
output root, and run explicit build plus both deterministic suites. For exact
historic failure replay, use the source/provenance of that archived stage;
current-source caches correctly reject older source hashes. Never rewrite old
outputs to make a current-cache check pass. Reading an explicitly historical
archive is different from resuming it as current source.

No allocation for actual multi-process execution exists. Serial scheduling,
chain-coordinate seeds and emulated grouping/order/chunk equivalence pass;
actual parallel speed/memory is not tested. Debug harness passes; ASan/UBSan
execution is unavailable because host runtime targets are missing. Weighted
cache parity passes but is slower than existing vectorization, so the default
is retained. Cost projections are mechanical disabled scenarios, not qualified
DPM Monte Carlo cost or an approved study budget.

Coauthors can now review the evidence. Before another scientific stage, resolve
posterior mixing, target/q MCSE, prior plausibility and truncation sensitivity
prospectively, and obtain a real allocation. Do not run another tuning sweep,
E5, the 512/192 panels or confirmation under this handoff. Main publication is
engineering review access, not a scientific readiness claim.

Final integration verification: commit `3a3c08d59e345e2c61ac9e47e8f46ca3cb11bf78` passes the 21 new
computational tests, 21 original regression tests and 14 population oracles in a
clean main worktree. `evidence/comp_validation_v1/release_gate.json` records
the PASS engineering release gate; scientific readiness remains false.
The delivered raw archive contains 1713 readback-verified payload files,
126317420 compressed bytes, SHA256 `5ad562fb0c7bd854a8e5be1eb107b65c20f088fe1dde69e6ec367d73e0efefb0`.
The final published containing-commit SHA is verified in the delivery receipt
and final response. No code or numerical controls change after this test.
