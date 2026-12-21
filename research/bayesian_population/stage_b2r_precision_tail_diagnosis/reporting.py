"""Read-only scientific/engineering scoring; additive report and gate artifacts."""
import csv,hashlib,io,json,math,os,subprocess,sys,time
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
import numpy as np
HERE=Path(__file__).resolve().parent
if (HERE/'common.py').exists() and HERE.name=='stage_b2r_precision_tail_diagnosis':
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.common import SOURCE,configuration,read,write,sha,git,accounting,preservation,ledger
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.pipeline import gate_status,tests_receipt
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.study import load_fit
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.emissions import LINEAR,FULL
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.study import assess

def estimator_analysis(write_master=True):
 cfg=configuration();rows=[]
 for spec in cfg['qualification']:
  path=OUT/'fits'/spec['id']/'result.json'
  if not path.exists():rows.append(dict(id=spec['id'],status='UNRESOLVED',reason='No complete four-chain output, retain partial files'));continue
  cached=OUT/'estimator-comparison'/spec['id']/'analysis.json'
  if cached.exists():
   r=read(cached);assert r['fit_result_SHA256']==sha(path);rows.append(r);continue
  a=load_fit(spec);N=a['raw'].shape[1];columns=[];names=[]
  for estimator in ['raw1','nested2','nested4','RB_atoms','RB_theta']:
   for j,name in enumerate(LINEAR):
    col=FULL.index(name)
    x=a['raw'][:,:,0,0,col] if estimator=='raw1' else a['raw'][:,:,:2,0,col].mean(axis=2) if estimator=='nested2' else a['raw'][:,:,:,0,col].mean(axis=2) if estimator=='nested4' else a['RB_atoms'][:,:,0,j] if estimator=='RB_atoms' else a['RB'][:,:,0,j]
    columns.append(x);names.append(estimator+'_'+name)
  dest=OUT/'estimator-comparison'/spec['id'];r=assess(np.stack(columns,axis=-1),names,dest);inputhash=sha(dest/'diagnostic_input.csv');(dest/'diagnostic_input.csv').unlink();by={x['variable']:x for x in r['variables']};targets=[]
  for j,name in enumerate(LINEAR):
   raw=a['raw'][:,:,:,0,FULL.index(name)];B=float(raw.var(axis=2,ddof=1).mean());A=by['RB_atoms_'+name]['mcse_mean'];A=None if A is None else A*A*4*N
   modes={m:by[m+'_'+name] for m in ['raw1','nested2','nested4','RB_atoms','RB_theta']};rawse=modes['raw1']['mcse_mean'];rbse=modes['RB_theta']['mcse_mean'];blocks=[]
   for block in range(8):
    chunk=raw[:,block*N//8:(block+1)*N//8,:];blocks.append(dict(block=block,within_inner_variance=float(chunk.var(axis=2,ddof=1).mean()),max=float(chunk.max()),mean=float(chunk.mean())))
   targets.append(dict(target=name,estimators=modes,A_long_run_guide=A,B_within_group_estimate=B,projected_group_MCSE=None if A is None else {str(m):math.sqrt((A+B/m)/(4*N)) for m in [1,2,4]},blocks=blocks,raw1_to_primary_MCSE_ratio=None if rawse is None or rbse in [None,0] else rawse/rbse,scope='Same saved-bank comparison, common generated-bank CPU cost. Conditional occupied-atom A/B differs from theta-integrated RB. Guide only; no new qualification or pseudo-independent inner ESS.'))
  row=dict(id=spec['id'],status='COMPLETE descriptive',stored_states_per_chain=N,actual_fit_CPU_seconds=read(path)['CPU_seconds'],targets=targets,input_CSV_SHA256=inputhash,diagnostics_csv_SHA256=sha(dest/'diagnostics.csv'),fit_result_SHA256=sha(path));write(cached,row);rows.append(row)
 result=dict(status='PASS',source_run=read(OUT/'LOCKED_REGISTRATION.json')['source_commit'],rows=rows,no_new_stochastic_outputs=True,scope='All completed four-chain qualification banks; any missing bank explicitly retained. No estimator/schedule/threshold changed.')
 if write_master:write('ESTIMATOR_COMPARISON.json',result)
 return result

def gate_rows():
 cfg=configuration();status=gate_status();rows=[];ch=sha(SOURCE/'config.json');run=read(OUT/'LOCKED_REGISTRATION.json')['source_commit']
 def add(gate,target,domain,state,requested=1,attempted=1,qualified=0,failed=0,unresolved=0,notrun=0,path=None,**extra):
  rows.append(dict(gate=gate,target=target,domain=domain,status=state,N_requested=requested,N_attempted=attempted,N_qualified=qualified,N_failed=failed,N_unresolved=unresolved,N_not_run=notrun,source_run_commit=run,config_SHA256=ch,seed_version=cfg['master_seed'],numerical_policy=cfg['numerical'],count_unit='protected paths' if gate=='R0' else 'distinct checks' if gate=='R1' else 'four-chain fits or explicitly named fit/target pairs' if gate=='R2' else 'independent datasets per target family' if gate=='R3' else 'independent datasets or explicitly marked paired oracle fits' if gate=='R4' else 'scope checks',evidence_path=str(path) if path else None,evidence_SHA256=sha(path) if path and Path(path).exists() else None,**extra))
 add('R0','integrity/authorization/resources','both',status['R0'],requested=971,attempted=971,qualified=971,path=OUT/'AUDIT.json')
 tests=tests_receipt();add('R1','independent estimator/math/software regression','both',status['R1'],requested=tests['distinct_tests'],attempted=tests['distinct_tests'],qualified=tests['distinct_tests'] if status['R1']=='PASS' else 0,path=Path(tests['path'])/'verdict.json' if 'path' in tests else next(p for p in OUT.glob('TESTS-*.json') if read(p)['source_commit']==tests['source_commit']),scope='Software checks, not scientific calibration')
 for spec in cfg['qualification']:
  p=OUT/'fits'/spec['id']/'result.json'
  if not p.exists():add('R2',spec['id'],spec['domain'],'UNRESOLVED',unresolved=1,path=OUT/'qualification.json');continue
  r=read(p);add('R2',spec['id'],spec['domain'],r['status'],qualified=int(r['status']=='PASS'),unresolved=int(r['status']!='PASS'),path=p,chains=4,states_per_chain=r['retained_per_chain'],CPU_seconds=r['CPU_seconds'],scope='All required expectations/distributions; optional event scope separate')
  for t in r['qualification']['rows']:
   add('R2',spec['id']+':'+t['variable'],spec['domain'],t['status'],qualified=int(t['status']=='PASS'),unresolved=int(t['status']!='PASS'),path=p,required=t['required'],measure=t['kind'],MCSE_limit=t['limit'],actual_MCSE=t['mcse_mean'],rhat=t['rhat'],ESS_bulk=t['ess_bulk'],ESS_tail=t['ess_tail'],details=t['details'])
 if (OUT/'SBC_RESULTS.json').exists():
  for r in read(OUT/'SBC_RESULTS.json')['rows']:add('R3',r['target'],r['domain'],r['status'],requested=r['N_requested'],attempted=r['N_attempted'],qualified=r['N_qualified'],unresolved=r['N_missing']+r['N_ambiguous'],path=OUT/'SBC_RESULTS.json',details=r)
 else:
  for d in ['real','positive']:
   for target in cfg['SBC']['targets']:add('R3',target,d,'NOT RUN',requested=32,attempted=0,notrun=32,path=OUT/'SBC_NOT_RUN.json',reason='Registered prerequisite closed; no scientific generation')
 if (OUT/'MECHANISM_RESULTS.json').exists():
  for r in read(OUT/'MECHANISM_RESULTS.json')['rows']:add('R4',r['id'],r['domain'],r['status'],qualified=int(r['status']=='PASS'),unresolved=int(r['status']!='PASS'),path=OUT/'MECHANISM_RESULTS.json',oracle=r['oracle'],independent_dataset=not r['oracle'])
 else:
  for d in ['real','positive']:
   for cell in cfg['mechanisms']['cells']:add('R4',cell,d,'NOT RUN',requested=4,attempted=0,notrun=4,path=OUT/'mechanism_NOT_RUN.json',reason='R2/R3 prerequisites closed; oracle6 also NOT RUN')
 for d in ['real','positive']:add('R5','practical prior/application',d,'NOT ESTABLISHED',attempted=0,notrun=1,reason='No independent population, scale, measurement/tail or cost information')
 add('R5','optimizer/contact, formal L2, B3','both','NOT RUN',attempted=0,notrun=1,reason='Outside this authorized study')
 add('R6','final actual recovery/remote acceptance','both','NOT RUN',attempted=0,notrun=1,path=OUT/'FINAL_REMOTE_READBACK.json',reason='Final acceptance recorded externally after archive/commit to avoid self-reference')
 return rows

def make_report(comparison):
 cfg=configuration();gates=gate_status();tests=tests_receipt();phase=read(OUT/'qualification.json');q=[r for r in phase['results']];sbc=read(OUT/'SBC_RESULTS.json') if (OUT/'SBC_RESULTS.json').exists() else None;mech=read(OUT/'MECHANISM_RESULTS.json') if (OUT/'MECHANISM_RESULTS.json').exists() else None;CPU=sum(r['CPU_seconds'] for r in ledger())/3600
 lines=['# Stage B.2R — estimator-specific posterior and tail investigation','',f"Report generated {datetime.now(ZoneInfo('America/New_York')).isoformat()}. Actual sampling source `{read(OUT/'LOCKED_REGISTRATION.json')['source_commit']}`; frozen config SHA256 `{sha(SOURCE/'config.json')}`.",'','The analytical-A prior and B2 transition are unchanged. Historical B2 remains UNRESOLVED with its original zero scientific counts. This is a separate prospectively registered estimator-specific study. All971 starting tracked paths, Stage16, main manuscript/supplement and companion work are preserved.','', '| Gate | Actual status |','|---|---|']
 for k,v in gates.items():lines.append(f"| {k} | {v if k!='R6' else 'Final external acceptance receipt (HANDOFF.md)'} |")
 lines+=['','## What caused the prior stop and what changed','','B2 positive-central n8 full tail-M2 arithmetic-mean MCSE .027592 exceeded .020; old RB .007142 agreed in expectation. Largest1% of squared deviations contributed94.9% of raw variance. Fresh B2R integrates occupied theta conditional on v/partition/actual g, and uses that RB as primary for linear posterior means. Four full populations per outer state improve grouped nonlinear/event/CDF summaries; they do not multiply outer ESS. Genuine first-inner populations alone supply ranks. No raw-mean criterion was relaxed retrospectively; old B2 is untouched.','','Independent physical density checks, nested stationary variance toys, conditional-mean/draw distinctions, seeds/continuation and65 inherited tests pass. The known correct data-dependent conjugate toy has p=.7389; known wrong prior-only toy p<1e-100. These are software checks, not DPM scientific SBC.','',f'The release suite has {tests["distinct_tests"]} distinct tests, zero failures/errors/skips in the passing version. A prior97-test attempt had one reused-directory fixture error; the attempt/log/cost are retained and only the fixture path was corrected. The actual45-column R wrapper smoke check and compact input reconstruction pass. No sanitizer/native port was introduced or claimed.','','## Fresh posterior qualification','','| ID | Domain | Status | Stored states/chain | CPU seconds | Unresolved required targets |','|---|---|---|---:|---:|---|']
 for r in q:lines.append('| '+str(r['id'])+' | '+r['domain']+' | '+r['status']+' | '+str(r.get('retained_per_chain','partial'))+' | '+f"{r.get('CPU_seconds',0):.1f}"+' | '+', '.join(r.get('qualification',{}).get('unresolved_required',[r.get('reason','')]))+' |')
 lines+=['','Expectation precision and CDF/rank precision are different gates. CDF MCSE<=.01 at .05/.5/.95 is a probability-scale diagnostic; reported value bands may remain wide, especially in tails. Optional constant/unresolved q cannot support an approval claim. Tiny partition/g and predictive references are independent practical numerical oracles, not proofs of global chain exploration.','', '### Same saved-bank estimator comparison','','| ID | Tail M2 raw1 MCSE | Nested2 MCSE | Nested4 MCSE | RB atoms MCSE | Primary RB theta MCSE |','|---|---:|---:|---:|---:|---:|']
 def fmt(x):return 'unavailable' if x is None else f'{x:.6g}'
 for r in comparison['rows']:
  if 'targets' not in r:continue
  t=next(t for t in r['targets'] if t['target']=='tail_M2');e=t['estimators'];lines.append('| '+r['id']+' | '+' | '.join(fmt(e[k]['mcse_mean']) for k in ['raw1','nested2','nested4','RB_atoms','RB_theta'])+' |')
 lines+=['','These estimates use the same saved qualification banks and their common actual generation cost. They do not claim a measured standalone RB-only speedup or that raw arithmetic-mean precision qualifies a full distribution. Matched timing fixtures give separate actual sweep/emission costs. A/B projections condition on shared occupied atoms; theta-integrated RB removes additional noise and has different conditioning. Full block/stability results and extreme values remain in ESTIMATOR_COMPARISON.json; small-sample MCSE estimates are uncertain. More inner draws reduce conditional variance in expectation, but estimated MCSE need not decrease monotonically in one heavy-tailed finite bank: the positive n4 bank is an explicit counterexample. No extreme is clipped.','','### Audit of the nuisance-state precision gate','','The .02 MCSE requirement for the posterior mean of shared g is a conservative inherited registration choice, additional to direct population-functional precision. Where g Rhat/ESS pass, missing that mean-precision cutoff alone does not establish poor precision of mu/M2/C/D or an incorrect posterior target. The direct functional criteria and the nuisance criterion are reported separately. The locked gate remains in force; no outcome-informed relaxation or success-only scope change opens SBC. Its scientific necessity should be reviewed before any future protocol, rather than treating a nuisance-precision miss as evidence of tail suppression. The real n100 case also misses the independently registered state Rhat screen (1.010548 versus1.01), with g MCSE .047183 versus .020000. Reviewing the extra mean-precision criterion alone would therefore not qualify this completed panel. The real n50 case has Rhat1.005106/ESS1789.6 but g MCSE .021704. All direct required population-functional checks pass in both cases; the missing shared-state qualification remains explicit.','','## Scientific own-model SBC']
 if sbc:
  lines+=['',f"Generated {sbc['outer_datasets']} independent datasets,32/domain; full denominator retained. Rank schedule32 genuine first-inner draws,8/chain spaced64 stored states. Approximate MCMC exchangeability, lag and16-draw sensitivity limits remain.",'','| Domain | Target | Status | Qualified / requested | Missing / ambiguous | Worst-case KS p interval |','|---|---|---|---|---|---|']
  for r in sbc['rows']:lines.append(f"| {r['domain']} | {r['target']} | {r['status']} | {r['N_qualified']}/{r['N_requested']} | {r['N_missing']}/{r['N_ambiguous']} | {r['KS']['p_lower']:.4g}, {r['KS']['p_upper']:.4g} |")
 else:lines+=['','NOT RUN: 0/64 scientific datasets. R2 did not pass its complete locked scope; generators, engineering and synthetic power are not scientific calibration. All planned IDs/reasons retained.']
 lines+=['','Complete-rank gross-defect sensitivities over2048 experiments each are .8452,.9629,1,1 (finite experiments, not perfect detection), Bonferroni alpha .003125. The prospective0/1/2 unknown-rank menu supported0 only at min power.8. Missing/ambiguous results cannot be filtered out; their full-denominator worst-case rank bounds are reported and affected calibration unresolved. Nonsignificance never proves correctness, application adequacy or frequentist MTI reliability.','','## Consequential-tail mechanisms and fixed-action usefulness']
 if mech:
  lines+=['',f"Generated {mech['ordinary_independent_datasets']} independent conditional-count datasets and {mech['additional_oracle_fits']} paired known-membership fits. Two redundant body-only oracles were prospectively omitted. Four data replicates/domain/cell, not thousands of posterior draws as datasets.",'','| ID | Status | Oracle | Truth main feasible | Truth diagnostic feasible | Qualified confidently wrong q actions |','|---|---|---|---|---|']
  for r in mech['rows']:lines.append(f"| {r['id']} | {r['status']} | {r['oracle']} | {r['actions'][0]['truth']['q']} | {r['actions'][1]['truth']['q']} | {sum(a['confidently_wrong_at_95'] for a in r['actions'])} |")
  lines+=['','Per-dataset errors, MC uncertainty, posterior neighborhoods, all failed/unresolved fits and exact BB/empirical references are retained. Allocation, assigned counts, location/variance/weight and occupied/residual decomposition replays every16 states bitwise. Labels enter only post-fit scores or explicit oracles. Associations are not causal; a true membership partition is not necessarily the best DPM representation, especially with a variance cap. No availability-selected pooled performance inference is permitted.']
 else:lines+=['','NOT RUN: 0/32 independent datasets and0/6 nonredundant oracle fits. No observed-tail recovery/suppression, mechanism attribution, confidently wrong fixed-action assessment or BB advantage is established.']
 lines+=['','Truth-only action design is informative: real[-2.5,1.7], positive exp[-2.35,2.10], body feasible versus mixture mean-infeasible; exact margins .01939/.01466, independent of fit outcomes. Main actions remain[-2,2] and exp[-2,2]. Real mixture mean .06/M2 1.3525; positive M2 9.76208486. Actual threshold probabilities .0113364/.1145312 include body tails, not epsilon=.01. Raw second-moment and centered variance shares differ. Conditional count0/1/3 strata are not unconditional iid reliability.','','## Decision, limitations and next step','']
 if gates['R2']!='PASS':decision='(a) Computationally unqualified at registered full scope; cannot judge A. Stop scientific expansion.'
 elif gates['R3']!='PASS':decision='(a/e) Posterior fixture qualification passed, but calibration is failed/unresolved at registered sensitivity. No external-tail mechanism verdict; stop.'
 else:decision='(e) Restricted scientific evidence; examine all cell-level uncertainty before recommending any extension. No automatic B3 or practical-prior promotion.'
 lines+=[decision,'','Practical A remains NOT ESTABLISHED without independent population, physical scale, measurement/recovery, tail and decision-cost inputs. Finite fixed integer prior moments and .8 singleton location retention do not imply practical tail adequacy; the prior cannot exactly represent infinite-fourth-moment truths. No W2 consistency, formal L2, full optimizer/contact UQ, selected-action policy, matched reliability or superiority claim. Main-paper coauthor work proceeds independently.','',f'CPU snapshot {CPU:.6f}/64 aggregate hours, includes failed software attempts and worker/R costs; final delivery adds actual recovery and conservative administrative charges. Initial profile/refinement cap6h, delivery reserve6.4h. At most8 one-thread/nice5 workers with1 GiB AS/worker; R children inherit the limit. Largest-process RSS is not aggregate RAM. Final actual wall/disk/CPU, zero active/queued state and remote acceptance are external receipts.','','No indefinite background job or automatic B3. If the relevant scientific gates fail, unused allowance is not an instruction to run more. First review the estimator/distribution distinction and the exact unresolved evidence; any new stochastic study needs its own prospective worthwhile question.']
 (SOURCE/'B2R_REPORT.md').write_text('\n'.join(lines)+'\n');(SOURCE/'DECISION.md').write_text('# B.2R decision\n\n'+decision+'\n\nSee B2R_REPORT.md, GATES.json and all retained per-ID records. No historical result, target, prior, threshold or requested denominator changed. Practical A not established; main paper proceeds independently. No automatic new run.\n')
 return gates

if __name__=='__main__':
 import numpy as np
 assert (OUT/'EXECUTION_COMPLETE.json').exists(),'No report completion while supervisor/phase still active'
 assert not (WT/'research/bayesian_population/evidence/stage_b2r_precision_tail_diagnosis_v1/manifest.json').exists(),'Sealed report is immutable; read final status/receipts instead'
 with accounting('B2R-estimator-readback-and-report'):
  preservation();comparison=estimator_analysis();gates=make_report(comparison);rows=gate_rows();(SOURCE/'GATES.json').write_text(json.dumps(rows,indent=2,sort_keys=True)+'\n');(SOURCE/'GATES.md').write_text('# Stage B.2R gates\n\n| Gate | Actual outcome |\n|---|---|\n'+ '\n'.join('| '+k+' | '+v+' |' for k,v in gates.items())+'\n\nGATES.json/CSV contain every target/fixture and required/optional scope. R6 final external acceptance is recorded after actual restoration/publication; no self-referential commit hash.\n')
  fields=sorted(set().union(*(r.keys() for r in rows)))
  with (SOURCE/'GATES.csv').open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader()
   for r in rows:w.writerow({k:json.dumps(v,sort_keys=True) if isinstance(v,(dict,list)) else v for k,v in r.items()})
  write('REPORT_PREPARATION.json',dict(status='PASS',gate_rows=len(rows),gates=gates,no_new_stochastic_outputs=True,source_run=read(OUT/'LOCKED_REGISTRATION.json')['source_commit']));print(json.dumps(gates),flush=True)
