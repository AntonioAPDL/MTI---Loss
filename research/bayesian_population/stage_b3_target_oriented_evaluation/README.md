# Stage B.3 target-oriented posterior validation

The completed study supports a mixed, bounded finding. Analytical A reacts to observed tails, but moment recovery depends strongly on domain and conditional tail count; no advantage over matched BB was established. Practical A remains NOT ESTABLISHED.

Read EXECUTIVE.md for the advisor decision, B3_REPORT.md for all primary cases
and DECISION.md for the next scientific decision. The compiled advisor report
is artifacts/B3_ADVISOR_REPORT.pdf. Stage 16, the main manuscript/supplement,
previous studies, priors and companion repositories remain protected.

The actual scientific run is frozen at
6312f0c5ac9e8a6131242229a58af3777cbc603d. The release corrects the canonical
diagnostic/rank wiring to the already tested registered V3 rules, without
changing stored samples or primary ranks. ACTUAL_HELPER_PROVENANCE.json and
actual_analysis_sources/ retain exact executed snapshots and adapter hashes.
Use the frozen commit for historical stopping/source reproduction; do not
pretend the later corrected release was the original sampling source.

The numeric config remains byte-identical. Its unused scope object contains
legacy gate/status prose; PROTOCOL, CONFIG_SCOPE_INTERPRETATION in evidence
and the actual G0--G6 results supersede that descriptive text. Local warnings
never block unrelated datasets. No future stochastic work starts from this
closed stage without a new authorization.

From the repository root, with the private output present:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.health

Verify committed compact evidence without a private bank:

    /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.delivery_b3 verify --root .

Final acceptance is the separate delivery-closeout.json in compact evidence.
It attests the immutable payload commit; its Git carrier adds only that receipt
and closes the pending G6 entry. Use module commands for public helpers. The exact executed private commands,
archive/bundle paths, old-bank dependency and final remote/resource receipts
are in HANDOFF.md. Compact exports explicitly map to original private hashes;
their canonical JSON/trimmed payload hashes need not equal the originals.
