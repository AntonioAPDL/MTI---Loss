# Stage B.3 target-oriented scientific evaluation

Opt-in continuation of immutable B2R; read PROTOCOL.md and config.json first.
Run with the existing scratch/venv Python, repository root working directory,
OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=NUMEXPR_NUM_THREADS=1.
Private root and authorization are in common.OUT. Frozen execution command:
python -m research.bayesian_population.stage_b3_target_oriented_evaluation.pipeline execute
Read-only status uses the same module with status. A completed marker makes
execute read-only. Never rerun from a different source tip; restore recorded
run-source worktree for exact continuation. Raw arrays/truth stay private/data.

No retrospective B2R promotion. Scientific execution aims64SBC+32mechanisms+
6oracles, not102 independent datasets. Local diagnostics remain visible, no
all-or-nothing nuisance gate. Review EXECUTIVE.md, B3_REPORT.md, DECISION.md
and HANDOFF.md after actual delivery; those must not be inferred from code.
