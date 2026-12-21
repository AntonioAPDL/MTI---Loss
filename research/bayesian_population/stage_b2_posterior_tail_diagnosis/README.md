# Stage B.2 — posterior qualification and authorized stop

Read B2_REPORT.md and artifacts/B2_ADVISOR_REPORT.pdf. The frozen-A posterior
math/software passes independent checks. Seven of eight corrected four-chain
fits pass operational screens; positive-central full-population tail-M2 MCSE
does not meet the fixed criterion after the single permitted extension. Overall
G2 is UNRESOLVED. Broader dictionary ingredients do not inherit precision
qualification (TARGET_SCOPE_NOTE.md). No posterior performance verdict on A.

B.2b scientific SBC: 0/64 outer datasets. B.2c scientific mechanisms: 0/32
independent datasets and 0/8 additional oracle fits. They are NOT RUN because
the prerequisites did not pass. There is no B.3, new prior, application analysis
or manuscript change. The release implements the prescribed stopping branch;
it deliberately does not develop/launch downstream scientific runners after
that stop. CRP/rank/truth helpers are tested engineering only.

## Exact roots and provenance

- Verified starting main: 0a6ed272b46d6c22762754f635251b73987dcf3f.
- Initial registration: 3195ad6 (config/PROTOCOL/target dictionary/protected877).
- Initial posterior/test/profile source: aabd2c9.
- Corrected diagnostic registration and actual eight-fit source: f9560ca.
- Independent tiny predictive oracle source: 960e444.
- Release65-test/storage verification and identical rank replay: a89909e.
- Input/output reconstruction and descriptive target readback: 9646198.
- Full hashes and every actual run source file are in private identities and
  INPUTS_AND_RUN_CODE.json; final commits/remote tips are external receipts.
- Research branch: research/mti-stage-b2-posterior-tail-diagnosis.
- Private root:
  /data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2_posterior_tail_diagnosis_v1_20261220
- Isolated checkout: the private root's worktree/.
- Existing venv:
  /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python

The explicit author allocation is fresh16 aggregate CPU-hours, initial1 hour
engineering/profile within that budget, >=10% finalization reserve. At most
four single-thread/nice5 jobs, oneGiB address-space cap per worker, fourGiB private
disk ceiling. Local standalone Stat-server execution was verified from MOTD,
process affinity/limits, available memory/disk and absence of scheduler commands.
Unrelated host jobs were never modified. Unused old-stage allocations are not
transferred. Final usage and zero-worker acceptance are in FINAL_RESOURCE.json.

## Safe completed-stage readback

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MTI_B2_WORK=/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b2_posterior_tail_diagnosis_v1_20261220
PY=/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python
cd "$MTI_B2_WORK/worktree"
"$PY" -m research.bayesian_population.stage_b2_posterior_tail_diagnosis.cli status
```

The closed engineering/qualification commands read their completed cohort
receipts rather than launch another fit. SBC/mechanism commands record the
unmet prerequisite with every planned ID and never generate scientific data.
The fast `cli test` appends a fresh36-test attempt, not another scientific run.
The broader delivered release suite has65 distinct tests, including19 applicable
historical regressions and independent oracles/storage checks. All test runs
consume actual current authorization, not a copied allocation file.

The executed sequence was audit →29 tests →n50 profiles →four original
engineering attempts (diagnostic stop) →committed Amendment01/fresh IDs →36
tests →four corrected engineering fits →four locked fits →independent predictive
moment checks →65-test release suite →same-stream serialization replay →data/
source/output readback →reports/build/recovery/delivery. No source amendment
changed the posterior law or prior hyperparameters.

## Reproducibility and limits

MODEL_AND_THEORY.md gives the exact normalized target, g/variance update order,
Dirichlet/residual construction and independent reference assumptions. The
brief's b_m exponent typo is corrected to a_m. All ordinary numerical conclusions
remain conditional L1, not formal L2. Prior g/shape independence is not assumed
after observing data. RB means cannot substitute for nonlinear functional draws.

GATES.json/CSV contain per-target counts, diagnostics/criteria, source/config
hashes and evidence. Source G7 points to final private acceptance; FINAL_GATES.json
adds actual verified delivery after publication. Initial diagnostic attempts,
one partial synthetic-power JSON, interrupted states and all costs are retained.
Two fixed-seed n5 own-model generator fixtures and two conditional-count n100
software fixtures are disjoint from scientific IDs; they are not SBC/mechanism
replicates. Synthetic-rank fault/power checks are also software evidence only.

Every fit has explicit partition/g/RNG checkpoints, independent per-state output
seeds, compact state/functional NPZ chunks and four-chain R diagnostics. Frozen
run-source Git blobs and all twelve cohorts' first output vectors replay bit
for bit. Eight unique deterministic data arrays are reconstructed, hashed and
verified through those outputs; hashes are not falsely claimed pre-execution.
Actual code/versions and warmup512/retention2048 plus at most4096 extension are
recorded. Matched RB/full draws use the same state; no extra inner draws are
counted as independent outer iterations.

See HANDOFF.md for portable Git/incremental recovery, exact receipts and document
build commands. Recovery does not duplicate old16GiB archives or publish raw chains.
Any new scientific protocol/qualification needs prospective authorization and
fresh IDs; do not reopen these recorded outcomes to obtain a favorable result.
