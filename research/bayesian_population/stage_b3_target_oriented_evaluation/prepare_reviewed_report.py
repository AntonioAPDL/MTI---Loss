"""Apply the actual reviewed scientific decision; no fitting or result changes."""
import json,sys,time,re
from pathlib import Path
from collections import Counter
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT,SOURCE,read,write,sha,ledger,accounting
else:
 OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
 from research.bayesian_population.stage_b3_target_oriented_evaluation.common import SOURCE,read,write,sha,ledger,accounting

def f(x):return 'NA' if x is None else format(x,'.5g')
def band(x):return '['+', '.join(f(v) for v in x)+']'
def label(s):return {'QUALIFIED':'qualified','QUALIFIED_TARGET_WITH_STATE_WARNING':'conditional warning','MIXING_UNRESOLVED':'mixing unresolved','IMPRECISE':'imprecise','EVENT_UNRESOLVED':'event unresolved'}.get(s,s)
def make():
 D=read(OUT/'SCIENTIFIC_DECISION.json');assert D['reviewed_actual_results'] and D['verdict']=='MIXED_REGIMES'
 assert (OUT/'POSTCORE_COMPLETE.json').exists()
 S=read(OUT/'SBC_VALIDATED.json');M=read(OUT/'MECHANISM_VALIDATED.json');X=read(OUT/'SENSITIVITY_ANALYSIS.json');I=read(OUT/'SCIENTIFIC_INTERPRETATION_TABLES.json');T=read(OUT/'T_AUDIT_REPORT.json')
 ordinary=[r for r in M['rows'] if not r['oracle']];oracles=[r for r in M['rows'] if r['oracle']];byid={r['id']:r for r in ordinary}
 assert len(ordinary)==32 and len(oracles)==6 and len(S['per_ID'])==64 and X['completed']==9
 cost=sum(r['CPU_seconds'] for r in ledger())/3600
 release=read(OUT/'FINAL_RELEASE_TESTS.json') if (OUT/'FINAL_RELEASE_TESTS.json').exists() else None
 test_claim='All 120 distinct release checks pass (99 inherited, 15 B.3, 6 correction checks).' if release and release['status']=='PASS' else 'The final 120-check release suite is a separate delivery gate; consult its receipt.'
 family=['| Domain | Target | Eligible / planned | Ambiguous | Primary outcome | KS p enclosure | 16-draw sensitivity |','|---|---|---:|---:|---|---|']
 family_tex=[]
 for r in S['families']:
  k=r['sensitivity16_KS'];v='departure' if k['p_upper']<r['alpha'] else 'no detected departure' if k['p_lower']>=r['alpha'] else 'inconclusive'
  out='inconclusive' if r['verdict']=='INCONCLUSIVE' else 'no detected departure'
  family.append(f"| {r['domain']} | {r['target']} | {r['N_rank_eligible']}/32 | {r['N_ambiguous_eligible']} | {out} | {band([r['KS']['p_lower'],r['KS']['p_upper']])} | {v} |")
  target=r['target'].replace('_',r'\_')
  family_tex.append(f"{r['domain']} & {target} & 32/32 & {r['N_ambiguous_eligible']} & "+('Inconclusive' if out=='inconclusive' else 'No detected departure')+f" & {f(r['KS']['p_lower'])}--{f(r['KS']['p_upper'])} "+r'\\')
 case=['| Domain / cell / replicate | M2 mean +/- MCSE | True M2 | Posterior 90% | BB M2 | Mean status | Tail-mass error | Informative q working band / status |','|---|---:|---:|---|---:|---|---:|---|']
 for r in ordinary:
  e=r['actions'][0]['errors']['M2'];a=r['actions'][1]['event']
  case.append(f"| {r['domain']} / {r['cell']} / {r['replicate']} | {f(e['estimate'])} +/- {f(e['MCSE'])} | {f(e['truth'])} | {band([e['posterior_quantiles'][0],e['posterior_quantiles'][2]])} | {f(e['BB'])} | {label(e['status'])} | {f(r['actions'][0]['errors']['tail_mass']['error'])} | {band(a['working_3MCSE_enclosure'])} / {label(a['status'])} |")
 oracle=['| Domain / count | Ordinary M2 | Oracle M2 | Ordinary g | Oracle g | Ordinary / oracle residual tail M2 |','|---|---:|---:|---:|---:|---|'];oracle_tex=[]
 for r in oracles:
  p=byid[r['paired_id']];a=p['actions'][0]['errors']['M2'];b=r['actions'][0]['errors']['M2'];sd=p['decomposition']['summary'];so=r['decomposition']['summary']
  oracle.append(f"| {r['domain']} / {r['cell']} | {f(a['estimate'])} | {f(b['estimate'])} | {f(sd['g']['mean'])} | {f(so['g']['mean'])} | {f(sd['unoccupied_tail_M2']['mean'])} / {f(so['unoccupied_tail_M2']['mean'])} |")
  oracle_tex.append(f"{r['domain']} {r['cell']} & {f(a['estimate'])} & {f(b['estimate'])} & {f(sd['g']['mean'])} / {f(so['g']['mean'])} "+r'\\')
 sens=['| Selected case | Primary M2 status | Longer M2 status | Change in M2 mean | Longer SD status |','|---|---|---|---:|---|']
 for r in X['mechanism_selected']:
  a=r['actions'][0]['targets'];sens.append(f"| {r['primary_id']} | {label(a['M2']['primary_status'])} | {label(a['M2']['extended_status'])} | {f(a['M2']['primary_to_extended_shift'])} | {label(a['SD']['extended_status'])} |")
 trows=['| Historical fixture | g MCSE: original / longer | g Rhat: original / longer | Longer bulk ESS |','|---|---|---|---:|']
 for r in T['records']:
  a=r['old_g'];b=r['new_combined_g'];trows.append(f"| {r['id']} | {f(a['mcse_mean'])} / {f(b['mcse_mean'])} | {f(a['rhat'])} / {f(b['rhat'])} | {f(b['ess_bulk'])} |")
 headline='The completed study supports a mixed, bounded finding. Analytical A reacts to observed tails, but moment recovery depends strongly on domain and conditional tail count; no advantage over matched BB was established. Practical A remains NOT ESTABLISHED.'
 science=f"""# Stage B.3: completed bounded scientific investigation

{headline}

All 64 own-model SBC fits, 32 ordinary mechanism fits and six paired allocation
counterfactuals finished: 102 core fits on 96 independent scientific datasets.
All nine registered one-time continuations also finished. The two historical
T continuations are engineering evidence, not additional scientific datasets.
Actual sampling source: 6312f0c5ac9e8a6131242229a58af3777cbc603d.

## Findings and limits

Primary SBC has no detected departure in 14 of 16 families and is numerically
inconclusive in the two real-domain tail families. All 512 target/dataset rank
sets pass their direct exploration/dependence screens; 490 are unambiguous and
22 ambiguous. These are 64 datasets, not 512 independent replications.
Nonrejection does not prove calibration, global exploration, joint-q validity
or practical adequacy of the prior.

For ordinary M2 means, 27 cases qualify directly, four qualify conditionally
with a shared-state warning, and one remains mixing-unresolved. SD means
qualify in 29/32 cases. Among the 16 observed-remote-tail cases, primary
working-direction screens find five practical M2 underestimates and six
overestimates; four have no resolved practical direction and one is unresolved.
One of the six conditional primary overestimates loses its qualification in
the longer sensitivity bank. Do not promote all six to stable statistical
evidence. The point absolute M2 error is smaller than BB in 14/31 mean-qualified
cases (7/15 real, 7/16 positive); this selected descriptive comparison is not a
superiority test or an across-dataset confidence statement.

Real-domain count-one M2 means are 1.2272, 1.5619, 0.9602 and 1.3160 against
truth 1.3525. Count-three means are 1.8576, 2.0066, 1.9794 and 2.2815.
The method responds to observed tail information; blanket suppression in
every observed case is false. Count-three membership is 0.03 in the sample
against population epsilon 0.01, so overshooting is not an estimate of
unconditional reliability.

Positive-domain count-one M2 means are 5.9382, 8.4013, 8.8190 and 6.2626
against truth 9.7621; three are practically underestimated after the working
MC band. Their same-data BB means are 6.5902, 9.5284, 10.3271 and 6.2380.
Additional DPM shrinkage is visible in three cases; there is no uniform
improvement. Count-three M2 means are mixed (6.7242, 11.6486, 12.2317, 9.1315),
although all four tail-mass means are within 0.005 of truth. Recovering a tail
probability does not imply recovery of its moment contribution or of q.

The positive count-zero extremes have DPM M2 means 45.5867 and 22.0909 versus
BB 92.6736 and 29.4239. Broad posterior spread and unusual observed body tails
matter: count-zero means no latent remote draw, not no physical tail value.
Body-only and count-zero observation laws are identical, while their target
population truths differ. Data alone cannot identify an unobserved remote law.

## Fixed-action posterior reliability

Of 64 ordinary action cases, 42 q estimates qualify (37 directly, five with
state warnings) and 22 remain unresolved. Of the 36 analytically infeasible
actions, 23 qualify: zero has a working lower q bound above 0.95. Thirteen
infeasible actions remain unresolved. The corresponding logical missingness
bound is [0,13/36], not a confidence interval or a reliability guarantee.
No unresolved infeasible action has empirical lower-event frequency above 0.95.
The positive count-one replicate-zero informative action has frequency 0.9510
but working band [0.9427,0.9593], so it is not a qualified false-confidence case.

BB qualifies all 64 action MC estimates and also has zero qualified
false-confidence cases across all 36 infeasible actions. Unequal DPM/BB
qualification denominators prevent a favorable success-only comparison.
Four BB references stop at 8,192 draws, six at 16,384 and 22 at 32,768.
The independent-draw 99% binomial intervals use Bonferroni correction over
the three registered looks; they are not confidence sequences. Two actions
on the same dataset are not independent replications.

The oracle study has a separate denominator: nine infeasible actions, eight
qualified q estimates and two qualified false-confidence cases. Both occur
in the positive count-zero counterfactual, with frequencies about 0.998.
Do not hide those results behind the ordinary zero count. These forced
partitions change the posterior information and, in the positive domain,
force one body kernel with log variance at most 0.25 when true body log
variance is 1. This support mismatch was recorded before generation.

## Primary scientific SBC: full denominators

{chr(10).join(family)}

All families use N=32 independent datasets/domain and the registered
Bonferroni reference alpha=0.003125. The real tail-mass p enclosure is
[0.002409,0.892332]; real tail-M2 is [0.00009226,0.851929]. Their ambiguity
counts are 7/32 and 9/32. Small tail values encounter the frozen absolute
numerical margins; more MCMC does not automatically repair that ordering
resolution. Real displacement has five ambiguous ranks and positive tail-M2
one, but their full bounds still give no detected departure.

The maximum measured absolute chain lag-64 correlation is 0.0785, below
the 0.1 warning and 0.2 exclusion benchmarks. This does not prove
exchangeability. With 16 rather than 32 genuine draws, real tail mass has
no detected departure and real tail-M2 remains inconclusive; primary
results stay fixed. The reused 2,048-experiment gross-defect toy power
receipt and the small stationary Gaussian serial-rank sensitivity are
software/reference evidence, not DPM calibration datasets. Complete-rank
gross-defect power does not establish sensitivity with seven or nine
ambiguous ranks.

## All ordinary primary cases

{chr(10).join(case)}

The 90% posterior ranges are descriptive unless their distribution/CDF
scope qualifies; full statuses and quantile MC bands are in the endpoint
CSV and target ledger. Posterior spread, mean MCSE and across-dataset
uncertainty are different. The working scientific margins are
0.10 max(1,true M2) and 0.005 tail mass; tail-M2 and centered share remain
descriptive. Both fixed actions, their signed displacement, content,
means, quantiles, event frequencies and counts appear in FIXED_ACTIONS.csv.
No optimized width, endpoint/contact or matched-reliability advantage was tested.

## Allocation counterfactuals and mechanism interpretation

{chr(10).join(oracle)}

All 21,504 designated states were replayed exactly for the latent-membership
classification and separately for observed-threshold classification. Both
occupied-plus-unoccupied tail-M2 identities passed at all those states.
These are the same designated coordinates replayed twice, not 43,008
independent draws. Decomposition means/quantiles are descriptive thinned
summaries without separate component-level MC qualification or causal identification.

In real count-one replicate zero, the oracle raises M2 from 1.2272 to 1.3775,
while g moves from 1.1521 to 3.1183. Replayed occupied tail-M2 changes from
0.3586 to 0.4041 and unoccupied tail-M2 from 0.00638 to 0.11069. A large change
in residual-tail contribution accompanies the apparent rescue; it is not an
isolated allocation or numerical intervention. In count three, the oracle
also raises g and residual-tail contribution while M2 is already high.

In positive count-one replicate zero, the ordinary remote-body co-clustering
fraction is 0.2165 and singleton fraction 0.00586. The union of groups containing
the remote observation has expected weight 0.2221 and observed group log
location 1.3865, versus the actual remote log value 2.1076. Its conditional
group location is 1.3616. The singleton retention identity 0.8 is therefore
not a general explanation: those groups often include body points. Union
group weights are not estimates of the latent mixture epsilon. Gaussian truth
components are not unique DPM partitions. The positive oracle's body support
restriction makes it especially unsuitable as a gold standard.

Real observed-threshold counts are body [1,0,0,0], count-zero [0,0,0,0],
count-one [1,2,1,1], count-three [3,3,3,3]. Positive counts are body
[12,14,10,8], count-zero [9,13,8,11], count-one [13,11,16,14], count-three
[12,14,12,9]. Positive population threshold mass 0.11453 contains substantial
body-tail mass 0.10565; it is not merely remote epsilon 0.01.

## Fixed longer-bank sensitivity and unresolved computation

{chr(10).join(sens)}

All nine banks add exactly 1,024 states per chain to their fixed primary
banks. Two meet the original whole-fit stopping screen; seven retain
unresolved local diagnostics. No further extension was attempted.
Real count-three replicate two remains M2-unresolved. Replicate one loses
its conditional M2 qualification: the longer-bank g/K Rhat values are
1.01936/1.02042, bulk ESS about 335/342, and one early/late M2 working
contrast is 0.09438 against tolerance 0.08022. Its pooled mean changes
only -0.00103; pooled stability does not erase that warning. This is more
than a miss of the absolute g-mean MCSE benchmark.

Positive count-zero replicate zero moves only from M2 45.5867 to 45.4665;
its mean MCSE is 0.2098 and its SD mean remains imprecise. Deeper MCMC did
not remove the large discrepancy from truth. Primary ranks, estimates,
statuses and denominators remain separate from this selected sensitivity.

## Historical T audit

{chr(10).join(trows)}

Original g diagnostic rows were reproduced within 1e-10. Both fixed
continuations extend 3,072 to 4,096 stored states/chain, using exact old
sampler/emission seed and RNG checkpoints. n100 still misses the legacy
g-mean MCSE benchmark 0.02; it is descriptive. Reviewed traces, ranks, ACF
and g-target coupling provide bounded evidence, not proof that hidden
modes are absent. Historical B2R outcomes and all old banks remain closed.

## Software, integrity, resources and reproducibility

{test_claim} Exact recorded-source replay verified 9,184 NPZ chunks across
113 fit directories and 4,702,208 stored full-population outputs, including
T and continuations. These grouped outputs are not independent outer states.
Independent reductions cover seven representative cases, plus 684 all-case
action/target checks. Independent physical integration covers all eight
law/action cases. The portable classifier's active function ASTs match the
executed private classifier; all 113 actual qualification inputs agree and
all 512 primary SBC ranks agree before/after the derived correction.

Release corrections restore the registered median robustness screen,
direct-mean ESS for CDF/event/K, severe-state claim precedence and honest
unbounded rank ambiguity. Exact executed helper snapshots and source hashes
are retained. The canonical public APIs now use those same corrections.
No posterior sample, prior, kernel, action or primary rank was changed.
The original source/stopping receipts remain authoritative for the historical
run; hypothetical earlier stopping times were not reconstructed. All final
primary-fit stop classifications agree with the corrected trigger readback.

The frozen config.scope contains unused inherited B2R gate/status prose.
The B.3 brief, PROTOCOL, actual systemic-only scheduler and current G0--G6
evidence govern interpretation. Frozen numeric config bytes remain unchanged.
Practical A is not established. There is no new optimizer, contact/L2/W2,
population reliability guarantee, default promotion or manuscript integration.

Charged snapshot: {cost:.5f} CPU-hours against 64 planned/80 hard, with
seven delivery hours initially reserved. Final costs, conservative unwrapped
allowance, zero-job check, all payload hashes/modes, actual extraction,
offline Git/first-output replay, deterministic PDF rebuild and remote refs
are closed by the final external delivery receipts described in HANDOFF.md.
Those later steps are not self-certified by this report. The separate committed
delivery-closeout.json attests the verified payload commit and closes G6; its
carrier commit adds only that receipt, with unchanged study/source hashes.

## Next decision

Coauthors can review this bounded diagnostic study as a completed research
result, including its negative and inconclusive parts. Keep the main article
independent. Do not spend more MCMC merely to reduce already well-resolved
statistical errors. If an application needs population extrapolation beyond
BB, first independently elicit physical prior/support assumptions and
preregister a separate validation question, power/resolution design and
allocation. A future partition counterfactual must respect kernel support
and distinguish labels from known parameters or a true DPM partition.
No B.4 or new prior/sampler campaign starts automatically.

Methods: [Vehtari et al.](https://arxiv.org/abs/1903.08008),
[Talts et al.](https://arxiv.org/abs/1804.06788),
[Modrák et al.](https://arxiv.org/abs/2211.02383).
"""
 executive=f"""# Stage B.3: advisor decision

{headline}

| Question | Actual finding |
|---|---|
| Execution | 102/102 core fits; 96 independent datasets; 9/9 fixed continuations; no resource stop |
| Own-model SBC | 14/16 no detected departure, 2/16 numerically inconclusive; no calibration proof |
| Ordinary M2 means | 27 direct + 4 conditional with state warning + 1 unresolved |
| Longer sensitivity | One conditional M2 case loses qualification; the previously unresolved tail-three case remains unresolved |
| Ordinary q | 42/64 qualified; 0 false-confidence cases among 23/36 assessed infeasible actions, 13 unresolved |
| Matched BB q | All 64 qualified; 0 false-confidence cases across all 36 infeasible actions |
| Allocation counterfactual q | Separate denominator: 2 false-confidence cases among 8/9 assessed infeasible actions; positive body support mismatch |
| Practical prior/default | NOT ESTABLISHED; no superiority, optimizer or reliability guarantee |

Positive count-one moments remain concerning despite small MC error. Real
observed-tail responses vary with conditional count; count-three oversampling
must not be read as unconditional performance. Counterfactual improvement can
come with a changed g/residual-tail distribution, not only an allocation fix.

Review B3_REPORT.md, both fixed-action CSVs, the nine longer-bank comparisons
and all unresolved diagnostics. The next decision is whether an actual
application justifies independently elicited extrapolation assumptions.
No automatic B.4 or additional simulation. The core article proceeds independently.
"""
 decision=f"""# Decision: mixed regimes, no default promotion

The authorized bounded investigation is scientifically deliverable even though
its findings are mixed. Practical analytical A remains NOT ESTABLISHED.

The study completed all registered core IDs and all nine bounded continuations.
It does not establish a matched-reliability or general point-estimation advantage
over BB. Own-model SBC has 14 no-detected-departure families and two unresolved
numerical tail families; this does not prove calibration or practical model adequacy.

Primary M2 screens qualify 31/32 means, including four conditional state-warning
cases. A longer check removes one such conditional qualification and leaves the
original unresolved real count-three case unresolved. Preserve both outcomes.
Positive count-one moment underestimation is often much larger than nominal
MC error; increasing an already adequate mean-precision budget is not a general
remedy for finite-data or model-specific shrinkage.

There are no qualified ordinary false-confidence cases among the 23 assessed
infeasible actions, with 13 more unresolved. BB also has zero, with all 36
assessed. The separate constrained oracle has two such cases and cannot be
pooled into ordinary performance. Its positive single-body-kernel support
excludes the true body variance, as noted before generation.

Success here means preserving the complete design, failures, numerical ambiguity,
conditional warnings, matched references, immutable history and reproducible
evidence. It does not mean forcing a favorable Bayesian-model verdict.

Next actions, in order:

1. Coauthors review the bounded findings, oracle interpretation and limits.
2. Decide whether a real application needs extrapolation beyond BB.
3. If yes, independently elicit physical prior/support assumptions before
   registering any further validation or allocation. Plan power with the
   anticipated numerical ambiguity, and isolate any scientifically relevant
   remaining exploration problem. Avoid a generic prior grid or indiscriminate
   longer-MCMC campaign.
4. Otherwise close this extension as a useful mixed/negative diagnostic result.
   Keep the main paper independent.

No B.4, new stochastic experiment, tuning, kernel campaign, optimized-width,
contact/L2/W2 claim or manuscript integration is authorized by this handoff.
Final delivery gates and exact commits are in the evidence/readback receipts,
not inferred from this scientific decision.
"""
 readme=f"""# Stage B.3 target-oriented posterior validation

{headline}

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

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 {'/home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python'} -m research.bayesian_population.stage_b3_target_oriented_evaluation.health

Verify committed compact evidence without a private bank:

    /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.delivery_b3 verify --root .

Final acceptance is the separate delivery-closeout.json in compact evidence.
It attests the immutable payload commit; its Git carrier adds only that receipt
and closes the pending G6 entry. Use module commands for public helpers. The exact executed private commands,
archive/bundle paths, old-bank dependency and final remote/resource receipts
are in HANDOFF.md. Compact exports explicitly map to original private hashes;
their canonical JSON/trimmed payload hashes need not equal the originals.
"""
 handoff=f"""# Stage B.3 reproducibility and next-session handoff

Scientific decision: MIXED_REGIMES; practical A NOT ESTABLISHED.
All 102 core fits, nine fixed continuations and the two historical engineering
continuations are finished. No further stochastic work is queued or authorized.
Final repository/recovery/resource acceptance is recorded separately below.

## Exact locations and source

Private root: {OUT}

Research worktree: {WT}

Source namespace: research/bayesian_population/stage_b3_target_oriented_evaluation

Compact evidence: research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2

Research branch: research/mti-stage-b3-target-oriented-evaluation

Remote: https://github.com/AntonioAPDL/MTI---Loss.git

Actual immutable sampling commit:
6312f0c5ac9e8a6131242229a58af3777cbc603d.
The final release-test commit and Python digest map are in FINAL_RELEASE_TESTS.json.
The final research/main commit IDs, ancestry and remote readback are in
{OUT}/FINAL_REMOTE_READBACK.json. This later receipt cannot be embedded
self-referentially in the commit it verifies.

The separate committed delivery-closeout.json attests the verified payload
commit; its carrier adds only that file. The final carrier bundle/restore
checks that ancestry and all unchanged source/artifact hashes.

## Read-only status and verification

    cd {WT}
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.health
    /home/jaguir26/projects/interval-coverage/MTI-Jerez/scratch/venv/bin/python -m research.bayesian_population.stage_b3_target_oriented_evaluation.delivery_b3 verify --root .
    git status --short
    git log -1 --format=fuller

Health separates the 102 core IDs from the nine continuations. Its fit-level
sampling screens are not final estimator-specific qualifications. Consult
VALIDATED_TARGET_LEDGER.jsonl.gz, PRIMARY_ENDPOINTS.csv, FIXED_ACTIONS.csv and
SBC_PER_ID_RANKS.csv in evidence. Primary figures/results are never replaced
by selected longer banks.

## Recovery evidence and dependencies

New private incremental archive: {OUT}/B3-private-payload.tar.gz

Archive manifest: {OUT}/ARCHIVE_MANIFEST.json

Payload-commit full-ancestor Git bundle: {OUT}/B3-repository.bundle

Final closeout-carrier bundle: {OUT}/B3-final-repository.bundle

Final carrier Git restore: {OUT}/final-git-recovery

Actual extraction: {OUT}/archive-recovery

Actual offline Git clone: {OUT}/git-recovery

Offline PDF rebuild: {OUT}/offline-pdf-rebuild/B3_ADVISOR_REPORT.pdf

Require PASS in {OUT}/FINAL_RECOVERY.json before claiming recovery.
It checks every archived regular-file hash and filesystem mode, the actual
Git clone, committed evidence, bitwise PDF rebuild and exact representative
posterior first-output/checkpoint replay from extracted files. The archive
includes only new B.3 payload, source/evidence and failed new-stage attempts;
historical archives are referenced rather than duplicated.

The full combined T-bank reanalysis additionally requires
{OUT.parent}/stage_b2r_precision_tail_diagnosis_v1_20261220
and its verified archive/bundle from B2R_READBACK.json. T first-new-output
recovery uses the extracted new checkpoint alone; it does not imply that
the old prefix was archived again. Recovery is deliberately non-destructive.
Exact recovery steps are recover_b3.py; do not rerun it over existing recovery
directories or overwrite old research. Use a new isolated root for another restore.

The private numerical verification commands executed were validate_analysis_v3.py,
verify_recorded_runs.py, independent_summary_checks.py, analyze_sensitivity.py,
target_ledger.py, export_endpoint_tables.py and summarize_science.py under the
private root, with all four numerical thread variables set to 1. The completed
mechanism/observed-threshold analysis was computed progressively in the free
eighth slot and hash-checked against the final inputs. Immutable receipts make
these commands one-shot writers; inspect receipts rather than blindly rerun.

Deterministic advisor compilation uses build_advisor.py, SOURCE_DATE_EPOCH
1797830107, FORCE_SOURCE_DATE=1, an empty PDF trailer ID and three pdflatex
passes. The build receipt and actual all-page visual review identify its source
and PDF hashes. Rebuild into a fresh output directory.

## Resources and closed scope

Fresh allowance: 64 planned / 80 hard CPU-hours, initial T/setup cap 4 hours,
initial delivery reserve 7 hours, at most eight one-thread workers, private
output ceiling 12 GiB. Final actual/conservative charges, delivery use, disk,
memory evidence, contingency and zero-job reconciliation are in
{OUT}/FINAL_RESOURCES.json. Do not equate CPU and wall time or infer an
aggregate peak from a sampled RSS snapshot.

All old results stay closed. No new prior search, repeated extension until pass,
automatic B.4 or manuscript integration. Read DECISION.md before proposing any
new application-elicited study; new stochastic work needs a new specific plan
and authorization.
"""
 for name,text in [('B3_REPORT.md',science),('EXECUTIVE.md',executive),('DECISION.md',decision),('README.md',readme),('HANDOFF.md',handoff)]: (SOURCE/name).write_text(text)
 tex=r"""\documentclass[10pt]{article}
\pdftrailerid{}
\usepackage[margin=.7in]{geometry}
\usepackage{amsmath,booktabs,graphicx,hyperref}
\emergencystretch=2em
\title{Stage B.3: target-oriented posterior validation}
\author{}\date{21 December 2026}
\begin{document}\maketitle
\noindent\textbf{Decision: mixed regimes; no default promotion.}
Analytical A reacts to observed tails, but recovery depends on domain and
conditional count. No advantage over matched BB was established. Practical A
remains \textbf{NOT ESTABLISHED}. The main article proceeds independently.
\section*{Actual design and completion}
All 64 own-model SBC fits, 32 ordinary mechanisms and six paired allocation
counterfactuals finished: 102 core fits, 96 independent datasets. All nine
one-time continuations finished. Two historical T continuations are engineering
evidence, not independent scientific datasets. No new prior, sampler, action
or scientific result was tuned.
\begin{center}\small\begin{tabular}{lp{5.5in}}\toprule
Question & Bounded result\\\midrule
SBC & 14/16 no detected departure; two numerical tail families inconclusive.\\
M2 means & 27 direct, four conditional state-warning, one unresolved primary case.\\
q & 42/64 ordinary estimates qualified; 0/23 assessed infeasible actions falsely confident, 13 more unresolved.\\
Matched BB & All 64 action MC estimates qualified; 0/36 infeasible actions falsely confident.\\
Oracle & Separate denominator: two false-confidence cases among 8/9 assessed infeasible actions; constrained positive body model.\\
Longer banks & Two whole-fit screens pass, seven unresolved. One conditional M2 case loses qualification.\\
Scope & No superiority, uniform reliability, optimized widths, contact/L2/W2 or manuscript-integration claim.\\\bottomrule
\end{tabular}\end{center}
\section*{Interpretation}
Posterior spread, Monte Carlo error and across-dataset uncertainty differ.
Four conditional-count replicates per cell do not estimate unconditional
operating characteristics. Own-model computational calibration is not real-law
adequacy or joint-decision validation. A completed negative/inconclusive study
is a successful diagnostic delivery.
\newpage
\section*{Primary SBC: all 16 families}
\begin{center}\footnotesize\begin{tabular}{llllll}\toprule
Domain&Target&Eligible&Ambiguous&Outcome&KS p enclosure\\\midrule
@@SBC@@
\bottomrule\end{tabular}\end{center}
Every family retains all 32 independent datasets. All 512 rank sets pass direct
exploration/dependence screens; 490 are unambiguous, 22 ambiguous. These are
not 512 independent datasets. The registered reference threshold is .003125.
The real tail-mass enclosure [.002409,.892332] and tail-M2
[.00009226,.851929] straddle it. Numerical ordering resolution at very small
tail values remains unresolved; no clipping or favorable replacement was used.
\par\medskip
The largest measured absolute lag-64 chain correlation is .0785. This does
not prove exchangeability. Primary ranks use 32 genuine draws (eight per chain)
from fixed 3072-state banks, first inner population only. The 16-draw sensitivity
changes real tail mass to no detected departure; tail-M2 remains inconclusive.
It never replaces primary results.
\par\medskip
Reused gross-defect toy power (2048 experiments/alternative) and a small
stationary Gaussian serial-rank reference are software evidence, not new DPM
datasets. Complete-rank toy power does not establish sensitivity with seven or
nine ambiguous ranks. Nonrejection is not calibration proof.
\newpage
\includegraphics[width=.94\linewidth,height=.88\textheight,keepaspectratio]{figures/sbc-ranks.pdf}
\par\small Qualified, unambiguous ranks only; omitted/ambiguous counts remain in
the full denominator table. Shading is a pointwise binomial reference guide,
not a simultaneous certification of the families.
\newpage
\section*{All ordinary primary cases}
\includegraphics[width=\linewidth]{figures/mechanism-moments.pdf}
\small Thin ranges: descriptive posterior central 90\%; dots/bars: posterior
mean plus/minus working 3MCSE. Red crosses flag unresolved means, outlined
diamonds conditional state warnings. Quantile qualification is in the CSV.
Positive M2 uses a log axis. All cases are retained. These are not across-dataset
confidence intervals. The longer check removes one warning-bearing M2
qualification; see the next page.
\normalsize
\par\medskip
Real count-one M2 means are 1.2272,1.5619,.9602,1.3160 versus truth1.3525;
count three is higher but deliberately oversamples the remote population.
Positive count-one means5.9382,8.4013,8.8190,6.2626 versus9.7621 give three
resolved practical underestimates; BB is6.5902,9.5284,10.3271,6.2380.
Positive count-three tail probabilities are close while moments remain mixed.
No uniform improvement follows.
\par\medskip
Ordinary zero false confidence among23 assessed infeasible actions leaves13
unresolved: logical bounds[0,13/36], not a confidence interval. One frequency
.9510 has working band[.9427,.9593], so it is not qualified false confidence.
BB also has zero with all36 assessed. Unequal qualification denominators matter.
\newpage
\section*{Counterfactuals change more than allocation}
\begin{center}\small\begin{tabular}{lrrl}\toprule
Case&Ordinary M2&Oracle M2&Ordinary/oracle g\\\midrule
@@ORACLES@@
\bottomrule\end{tabular}\end{center}
Real count-one replicate zero changes g1.1521 to3.1183, occupied tail-M2
.3586 to.4041 and unoccupied tail-M2 .00638 to.11069. A large residual-tail
change accompanies the apparent rescue; this is not a pure numerical
intervention. Thinned component summaries are descriptive, not causally identified.
\par\medskip
Positive ordinary remote-containing groups often include body points:
count-one replicate zero has co-clustering fraction.2165 and singleton
fraction.00586. The singleton retention identity.8 is not a universal
mechanism. Union group weights are not latent mixture epsilon estimates.
Positive threshold mass.11453 includes body tail mass.10565. Component
membership and observed-threshold diagnostics remain separate.
\par\medskip
The positive oracle forces one body kernel with log variance at most.25,
versus true body log variance1. The mismatch was recorded before generation.
Its two false-confidence cases occur in count zero; never pool them with
ordinary performance or call this counterfactual a gold standard.
\section*{Fixed longer banks do not guarantee improvement}
Nine banks add exactly1024 states per chain. Two whole-fit screens pass,
seven remain unresolved. Real tail-three replicate two stays M2-unresolved.
Replicate one loses conditional qualification: g/K Rhat1.01936/1.02042,
bulk ESS335/342, and one early/late M2 working contrast.09438 exceeds.08022.
Its pooled mean shifts only-.00103. This warning cannot be dismissed as
an imprecise g mean alone. Positive count-zero M2 changes45.5867 to45.4665;
SD mean precision still misses. No repeated extension until pass.
\newpage
\section*{Verification, resources and handoff}
@@TESTS@@
Recorded-source checks verified9184 NPZ chunks across113 fit directories,
including4702208 stored full-population outputs. Seven representative
independent reductions and684 all-case action/target checks pass. Physical
integration covers all eight law/action cases. Both decompositions sum
correctly at21504 designated coordinates, replayed twice for distinct
classifications, not independent new populations.
\par\medskip
Historical n50/n100 g rows reproduce within1e-10. Fixed engineering
continuations reduce g MCSE .021704 to.019078 and .047183 to.040014.
The latter still misses the descriptive .02 benchmark; reviewed plots
do not prove absence of hidden modes. Historical B2R/Stage16 remain closed.
\par\medskip
Canonical release gates use the tested registered medians, direct-mean ESS,
state-warning precedence and honest rank ambiguity. Exact executed snapshots
and adapter hashes remain. No fitted sample or primary rank changed.
The frozen config's unused legacy scope prose is superseded by the B.3
protocol and actual gate evidence. Original stopping/source receipts remain
authoritative; hypothetical earlier stops were not reconstructed.
\par\medskip
Charged snapshot @@CPU@@ CPU-hours against64 planned/80 hard; final external
resource/readback receipt adds actual delivery and conservative unwrapped
charges. Initial delivery reserve7 hours, max8 one-thread workers,12GiB
private output. Actual source\texttt{6312f0c5ac9e8a6131242229a58af3777cbc603d}.
Exact paths, archive/bundle, actual extraction/hash/mode checks, offline
source/first-output replay, deterministic PDF rebuild and final remote refs
are in HANDOFF.md and final delivery receipts. This document does not
self-certify a later commit or push.
\section*{Next scientific decision}
Coauthors review the bounded mixed finding. If a real application needs
extrapolation beyond BB, independently elicit physical prior/support assumptions
before registering a separate validation/allocation. Plan numerical resolution
and power with ambiguity, and isolate relevant exploration problems. Do not
launch a generic prior grid or deeper MCMC to remove already resolved
statistical errors. No automatic B.4; the main article proceeds independently.
\section*{Method references}
\small Vehtari et al.(2021), DOI10.1214/20-BA1221.
Talts et al., \href{https://arxiv.org/abs/1804.06788}{arXiv:1804.06788}.
Modr\'ak et al., DOI10.1214/23-BA1404.
\end{document}
"""
 for key,value in dict(SBC='\n'.join(family_tex),ORACLES='\n'.join(oracle_tex),CPU=f(cost),TESTS=test_claim).items():tex=tex.replace('@@'+key+'@@',value)
 lines=[]
 for line in tex.splitlines():
  if '\\' not in line:
   line=re.sub(r'([A-Za-z]+)(?=\d)',lambda m:m.group(1) if m.group(1) in ['M','L','W','B'] else m.group(1)+' ',line)
   line=re.sub(r'([A-Za-z])(?=\.\d)',r'\1 ',line);line=re.sub(r'(\d)(?=[A-Za-z])',r'\1 ',line)
  lines.append(line)
 tex='\n'.join(lines)+'\n'
 docs=SOURCE/'docs';docs.mkdir(exist_ok=True);(docs/'B3_ADVISOR_REPORT.tex').write_text(tex)
 write('REVIEWED_REPORT-'+str(time.time_ns())+'.json',dict(status='REVIEWED_SCIENTIFIC_TEXT_WRITTEN_DELIVERY_SEPARATE',decision_SHA256=sha(OUT/'SCIENTIFIC_DECISION.json'),SBC_SHA256=sha(OUT/'SBC_VALIDATED.json'),mechanism_SHA256=sha(OUT/'MECHANISM_VALIDATED.json'),sensitivity_SHA256=sha(OUT/'SENSITIVITY_ANALYSIS.json'),release_test_receipt_present=bool(release),source_TeX_SHA256=sha(docs/'B3_ADVISOR_REPORT.tex'),report_SHA256=sha(SOURCE/'B3_REPORT.md'),charged_CPU_snapshot=cost,scope='Editorial synthesis of actual verified outputs; no new fit, tuning or altered primary data. PDF visual/build and final Git/recovery acceptance remain separate.'))
 print(json.dumps(dict(status='REVIEWED_SCIENTIFIC_TEXT_READY',verdict=D['verdict'],release_test_receipt_present=bool(release))),flush=True)
if __name__=='__main__':
 with accounting('B3-reviewed-scientific-decision-and-report-text'):make()
