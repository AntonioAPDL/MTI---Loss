"""Export compact evidence after successful checks; no raw scientific data."""
import json,re,shutil,stat,time
from pathlib import Path
from .common import OUT,ROOT,WORK,accounting,write_json,sha,ledger
from .gates import status,STOCHASTIC,TAXONOMY
DEST=ROOT/'research/bayesian_population/evidence/dpm_target_qualification_v1'

def main():
 DEST.mkdir(parents=True,exist_ok=False)
 names=['baseline.json','author-scope.json','config.json','prior-integrals.json','counterexamples.json','power-feasibility.json','environment.json','preservation.json','prior-archive-check.json','visual-inspection.json']
 for name in names:shutil.copy2(OUT/name,DEST/name)
 attempts=[OUT]+[p for p in sorted((OUT/'test-attempts').iterdir()) if p.is_dir()]
 rows=[]
 for j,p in enumerate(attempts):
  if not (p/'tests.log').exists():continue
  log=(p/'tests.log').read_text();verdict=json.loads((p/'test-verdict.json').read_text());count=int(re.search(r'Ran (\d+) tests',log)[1])
  d=DEST/'test-attempts'/str(j);d.mkdir(parents=True)
  (d/'tests.log').write_text('\n'.join(s.rstrip() for s in log.splitlines())+'\n')
  shutil.copy2(p/'test-verdict.json',d/'verdict.json');rows.append(dict(attempt=str(p),status=verdict['status'],top_level_tests=count,raw_log_sha256=sha(p/'tests.log'),public_log_sha256=sha(d/'tests.log')))
 assert rows[-1]['status']=='PASS' and rows[-1]['top_level_tests']==130,rows
 write_json(DEST/'test-summary.json',dict(status='PASS',existing_distinct_tests=104,new_distinct_tests=26,total_distinct_tests=130,attempts=rows,note='Counts are distinct top-level tests in final suite, not sum over reruns or nested fixtures; historical tiny seeded software regressions are not new stochastic qualification.'))
 # Original Gamma oracle arrays come from the unchanged minimax regression.
 latest=sorted((OUT/'test-attempts').glob('*/regressions/minimax/validation/*/gamma-oracles.json'))[-1]
 for name in ['gamma-oracles.json','gamma-density-quadrature.json']:
  shutil.copy2(latest.parent/name,DEST/name)
 for i,d in enumerate(sorted((OUT/'sanitizer').iterdir())):
  out=DEST/'sanitizer'/str(i);out.mkdir(parents=True)
  for p in d.iterdir():
   if p.suffix in ['.json','.log','.txt','.cpp']:shutil.copy2(p,out/p.name)
 latestbuild=sorted((OUT/'builds').glob('*/receipt.json'))[-1];shutil.copy2(latestbuild,DEST/'build-receipt.json')
 phases=[dict(phase=s,status='NOT RUN',independent_datasets=0,scientific_fits=0,reason='author theory/engineering-only restriction') for s in sorted(STOCHASTIC)]
 write_json(DEST/'phase-status.json',phases)
 cells=[dict(phase=p,law=law,n=n,R=0,completed=0,running=0,queued=0,failed=0,status='NOT RUN',reason='author restriction; model/target/resource scientific gates closed') for p in ['pilot','confirmation'] for law in ['normal','heavy','split','exponential','Below','Mixture'] for n in [100,500]]
 write_json(DEST/'cell-status.json',cells)
 diagnostics=[dict(domain=domain,target=target,status='NOT RUN',chains=0,banks=0,Rhat=None,bulk_ESS=None,tail_ESS=None,MCSE=None,numerical_certificate=False,taxonomy='INCONCLUSIVE',reason='No stochastic qualification authorized') for domain in ['real','positive'] for target in ['log_likelihood','mean','SD','CDF','tail_mass','tail_first','tail_second','quantiles','W','price','optimal_set','tilt','critical_allowance','zero_price','decision_q']]
 write_json(DEST/'target-diagnostics.json',diagnostics)
 gates=[dict(gate=k,status=s,reason=r) for k,s,r in [('baseline','PASS','562 protected bytes/modes, Stage16, companion repos and historical seals verified'),('theory','PASS_WITH_SCOPE','Conditional theorems proved, adversarial fixtures and second derivations; human review remains'),('mathematical_model','PASS','Proper hierarchy/moment calculations'),('practical_model','NOT QUALIFIED','No independently elicited physical prior plausibility domain'),('deterministic_engineering','PASS','130 top-level tests; finite fixture scope'),('native_sanitizers','UNRESOLVED','Missing host ASan/UBSan runtime; see exact logs'),('stochastic_permission','STOP','Author explicitly excluded all stochastic qualification'),('sampler_SBC','NOT RUN','No authorization or qualified practical model'),('functional_posterior','UNRESOLVED','No posterior W2 consistency, production global certificate or stochastic qualification'),('pilot','NOT RUN','R=0'),('confirmation','NOT RUN','R=0')]]
 write_json(DEST/'gate-table.json',dict(gates=gates,taxonomy=TAXONOMY,adoption=False))
 sources={str(p.relative_to(ROOT)):dict(sha256=sha(p),mode=stat.S_IMODE(p.stat().st_mode)) for p in sorted(Path(__file__).parent.rglob('*')) if p.is_file() and '__pycache__' not in p.parts}
 write_json(DEST/'source-lock.json',sources)
 write_json(DEST/'historical-index-reference.json',dict(path=str(OUT/'historical-manifest-index.json'),sha256=sha(OUT/'historical-manifest-index.json'),entries=62920,scope='Fully rechecked index remains private; included in incremental archive. Old 10m-draw retrospective is not recomputed or recopied.'))
 state=status('authorized-work-complete-pending-integrity-delivery',complete=False);shutil.copy2(OUT/'STATUS.json',DEST/'STATUS-prepackage.json')
 rows=ledger();write_json(DEST/'resource-prepackage.json',dict(CPU_seconds=sum(r['CPU_seconds'] for r in rows),cap_CPU_seconds=7200,administrative_allowance_seconds=300,scope='Prepackage snapshot; final resource receipt includes export/archive/verification costs',ledger_sha256=sha(OUT/'usage.jsonl')))
 (DEST/'README.md').write_text('Compact theory/engineering evidence only. No new stochastic data. Final tests count 130 distinct top-level checks; all failed attempts retained. Input baseline protects all 562 tracked files including the historical 483. Source-lock covers the opt-in source snapshot; it is not a scientific production qualification. Raw logs remain private; public log trailing whitespace normalized with both hashes retained. Historical manifests/archives fully rechecked, never duplicated publicly. Final resource and archive-delivery receipts are added after packaging and excluded from this prepackage manifest to avoid self-reference.\n')
 manifest={str(p.relative_to(DEST)):dict(sha256=sha(p),bytes=p.stat().st_size,mode=stat.S_IMODE(p.stat().st_mode)) for p in sorted(DEST.rglob('*')) if p.is_file()}
 write_json(DEST/'evidence-manifest.json',manifest);print(json.dumps(dict(files=len(manifest),bytes=sum(p.stat().st_size for p in DEST.rglob('*') if p.is_file()))),flush=True)
if __name__=='__main__':
 with accounting('compact-evidence-export'):main()
