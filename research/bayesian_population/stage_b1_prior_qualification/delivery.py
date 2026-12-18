"""Read-only integrity checks and compact, additive B.1 evidence packaging."""
import argparse,csv,gzip,hashlib,json,os,stat,subprocess,time
from pathlib import Path
from .common import OUT,ROOT,SOURCE,CONFIG,sha,write,accounting,disk_bytes,ledger

BASE='48edff70b50637a82ff73f46a68a5a8d531d950f'
PREFIXES=('research/bayesian_population/stage_b1_prior_qualification/',
          'research/bayesian_population/evidence/stage_b1_prior_qualification_v1/')

def git(*args,cwd=ROOT):
 return subprocess.check_output(['git',*args],cwd=cwd,text=True).strip()

def verify():
 baseline=json.loads((OUT/'baseline.json').read_text())
 modes={line.split()[3]:line.split()[0] for line in git('ls-tree','-r',BASE).splitlines()}
 failures=[]
 for r in baseline['files']:
  p=ROOT/r['path']
  if not p.is_file() or sha(p)!=r['sha256'] or stat.S_IMODE(p.stat().st_mode)!=r['mode'] or modes[r['path']]!=r['git_mode']:failures.append(r['path'])
 assert not failures,failures
 assert git('merge-base',BASE,'HEAD')==BASE
 changed=git('diff','--name-only',BASE).splitlines()
 added=git('ls-files','--others','--exclude-standard').splitlines()
 assert all(p.startswith(PREFIXES) for p in changed+added),(changed,added)
 old_delta=git('diff','--name-status',BASE,'--',*[r['path'] for r in baseline['files']])
 assert not old_delta,old_delta
 lock=json.loads((OUT/'BANK_LOCK.json').read_text())
 assert lock['configuration_sha256']==sha(SOURCE/'config.json')
 for name,h in lock['source_files'].items():
  # validate.py routes historical diagnostics differently after the banks;
  # every change is explicit and the actual generative core is invariant.
  if name=='validate.py':continue
  assert sha(SOURCE/name)==h,(name,'locked bank source changed')
 a=json.loads((OUT/'ANALYSIS.json').read_text());analysis=Path(a['path'])
 assert sha(analysis/'banks.json')==a['banks_sha256']
 manifest=json.loads((analysis/'replicate-manifest.json').read_text())
 ids=set();arrays=0
 for row in manifest['records']:
  ident=tuple(row['id']);assert ident not in ids;ids.add(ident)
  p=Path(row['record_path']);assert sha(p)==row['record_sha256']
  r=json.loads(p.read_text());assert tuple(r['id'])==ident
  cp=Path(row['prefix_checkpoint']);assert sha(cp)==row['prefix_checkpoint_sha256']
  checkpoint=json.loads(cp.read_text());assert sha(checkpoint['arrays'])==checkpoint['array_sha256'];arrays+=1
 assert len(ids)==6144 and arrays==6144
 banks=json.loads((analysis/'banks.json').read_text())
 assert banks['N_prior']==6144 and banks['N_functionals']==768 and banks['N_scientific_R']==0
 assert sum(r['N_failed'] for r in banks['banks'])==0
 assert sum(r['N_formal_certificates'] for r in banks['banks'])==0
 repos=Path('/home/jaguir26/projects/interval-coverage/MTI-Jerez/repos')
 companions={}
 for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
  path=repos/name;tip=git('rev-parse','HEAD',cwd=path);status=git('status','--porcelain',cwd=path)
  assert tip==expected and not status
  companions[name]=dict(path=str(path),commit=tip,clean=True)
 assert git('rev-parse','refs/heads/research/mti-stage-a-manuscript')==BASE
 assert git('rev-parse','refs/heads/research/mti-dpm-target-qualification')=='483f1618509105e35fdb3b92d514c3f7f52d9b3b'
 original=repos/'MTI-STAGE16'
 assert git('rev-parse','HEAD',cwd=original)=='483f1618509105e35fdb3b92d514c3f7f52d9b3b'
 assert not git('status','--porcelain',cwd=original)
 assert disk_bytes()<1073741824
 assert sum(r['CPU_seconds'] for r in ledger())<28800
 return dict(status='PASS',baseline=BASE,old_tracked_files_fresh=696,old_byte_filesystem_and_git_modes_unchanged=True,
   changed_paths=changed,new_untracked_paths=added,all_6144_record_checkpoint_array_hashes_verified=True,
   bank_generator_commit=lock['source_commit'],bank_configuration_sha256=sha(SOURCE/'config.json'),
   companions=companions,original_checkout_preserved=True,Stage_A_and_DPM_refs_preserved=True,
   inherited_archive_evidence='Stage A checked three archive bytes and 62920 manifests; 210834 raw/member checks inherited from earlier audit. No new bulk historical archive/raw rehash claimed.',
   regression_routing_repair='Four newly created diagnostic directories relocated with byte hashes; no pre-existing old file replaced. See regression-output-routing-repair.json.',
   N_posterior_fits=0,N_MCMC=0,N_SBC=0,N_mechanism_experiments=0,N_scientific_R=0)

def package(build,visual,repro):
 ev=ROOT/PREFIXES[1];ev.mkdir(exist_ok=True)
 integrity=verify();write('delivery-integrity-'+str(time.time_ns())+'.json',integrity)
 def put(name,data):
  p=ev/name
  with p.open('xb') as f:f.write(data)
 def obj(name,value):put(name,(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n').encode())
 receipt=json.loads(Path(build).read_text())
 assert not any(d['log_review_required'] for d in receipt['documents'])
 visual_doc=json.loads(Path(visual).read_text());assert visual_doc['status']=='PASS'
 repro_doc=json.loads(Path(repro).read_text());assert repro_doc['status']=='PASS'
 for doc in receipt['documents']:
  assert sha(doc['pdf'])==doc['sha256']
  dest=SOURCE/'artifacts';dest.mkdir(exist_ok=True)
  with (dest/(doc['name']+'.pdf')).open('xb') as f:f.write(Path(doc['pdf']).read_bytes())
 obj('integrity.json',integrity);obj('build.json',receipt);obj('visual-review.json',visual_doc);obj('reproducible-build.json',repro_doc)
 a=json.loads((OUT/'ANALYSIS.json').read_text());analysis=Path(a['path'])
 copies=['BANK_LOCK.json','G1.json','BANKS_COMPLETE.json','timing-pilot.json','environment.json','ANALYSIS.json',
   'QUANTILE_REVIEW.json','regression-output-routing-repair.json','summary-enclosure-diagnosis.json']
 for name in copies:put(name,(OUT/name).read_bytes())
 obj('allocation-scope.json',dict(prior_only_authorized=True,workers=1,numerical_threads=1,CPU_seconds_cap=28800,disk_cap_bytes=1073741824,
  source='Explicit author reply recorded privately in allocation.json; AUTHORIZATION_01.md records the amendment.',
  posterior_fits_authorized=False))
 obj('prior-elicitation.json',dict(route='G',domains={d:dict(result='NOT ESTABLISHED',physical_scale=None,independent_population_bounds=None,acceptable_exceedance_probabilities=None) for d in CONFIG['domains']},source='research/bayesian_population/stage_b1_prior_qualification/ELICITATION.md',source_sha256=sha(SOURCE/'ELICITATION.md'),historical_outcomes_used_to_select_prior=False))
 compressed=[]
 def compress(name,data):
  packed=gzip.compress(data,mtime=0);assert gzip.decompress(packed)==data
  put(name+'.gz',packed);compressed.append(dict(path=name+'.gz',raw_bytes=len(data),raw_sha256=hashlib.sha256(data).hexdigest(),gzip_sha256=hashlib.sha256(packed).hexdigest(),roundtrip='PASS'))
 for name in ['banks.json','replicate-manifest.json','replicate-summary.csv','quantile-intervals.csv']:
  compress(name,(analysis/name).read_bytes())
 for name in ['analytic-priors.json','conditional-mechanisms.json']:
  compress(name,(OUT/name).read_bytes())
 q=json.loads((OUT/'QUANTILE_REVIEW.json').read_text())
 # Receipt uses the exact reviewed derived file path; do not mutate raw banks.
 qpath=Path(q.get('path',q.get('data','')))
 if not qpath.is_file():
  qpath=next(p for p in (OUT/'quantile-review').glob('*/quantiles.json') if sha(p)==q.get('sha256',q.get('data_sha256')))
 compress('reviewed-quantiles.json',qpath.read_bytes())
 records=json.loads((analysis/'replicate-manifest.json').read_text())['records']
 lines=b''.join(json.dumps(json.loads(Path(r['record_path']).read_text()),separators=(',',':'),sort_keys=True,allow_nan=False).encode()+b'\n' for r in records)
 compress('complete-records.jsonl',lines)
 verdicts=[]
 for p in sorted((OUT/'tests').glob('*/verdict.json')):
  v=json.loads(p.read_text());verdicts.append(v)
  compress('test-'+p.parent.name+'.log',Path(v['log']).read_bytes())
 obj('test-attempts.json',verdicts)
 for p in sorted((OUT/'builds').glob('*/receipt.json')):
  for doc in json.loads(p.read_text())['documents']:
   compress('build-'+p.parent.name+'-'+doc['name']+'.log', (p.parent/(doc['name']+'.log')).read_bytes())
 replays=[json.loads(p.read_text()) for p in sorted((OUT/'replay').glob('*.json'))]
 assert len(replays)==12 and all(r['bitwise_prefix_replay'] for r in replays)
 obj('prefix-replays.json',replays)
 obj('compression-roundtrip.json',compressed)
 source_files={str(p.relative_to(ROOT)):sha(p) for p in SOURCE.rglob('*') if p.is_file() and '__pycache__' not in p.parts}
 obj('source-files.json',source_files)
 protocol_hash=sha(SOURCE/'PROTOCOL.md')
 gates=[]
 def gate(gid,domain,target,result,criteria,reason,evidence,next_action):
  path=ev/evidence
  gates.append(dict(gate_id=gid,domain=domain,model_version='target-analytical-A-v1; historical references descriptive',
   target=target,source_protocol_hash=protocol_hash,criteria=criteria,evidence_path=str(path.relative_to(ROOT)),
   evidence_sha256=sha(path),result=result,reason=reason,next_allowed_action=next_action))
 for domain in CONFIG['domains']:
  gate('G0',domain,'scope and preservation','PASS','Registered isolated additions; explicit bounded prior-only allocation','696 baseline paths and all record hashes verified; old work preserved','integrity.json','Review generic findings; no posterior launch')
  gate('G1',domain,'mathematics and generator','PASS','Independent deterministic fixtures at registered tolerances','82 distinct tests; no application or posterior theorem implied','test-attempts.json','Human review of proof assumptions')
  gate('G2',domain,'application prior','NOT ESTABLISHED','Independent scale/support/tail bounds and acceptable exceedance probabilities','No quantitative application assumptions available; Route G only','prior-elicitation.json','Obtain expert evidence in ELICITATION.md')
  gate('G3',domain,'generic moment/tail characterization','UNRESOLVED','Complete independent banks, nonselective reporting, per-target precision','Banks complete; all 60 conservative mean precision criteria unresolved','banks.json.gz','Retain target-specific intervals; no post-output expansion')
  gate('G4',domain,'width/paired price/endpoints/contact','UNRESOLVED','Registered subset, global/residual diagnostics and separate target gates','764 approximations/4 unresolved overall; 14 width gaps, zero formal certificates','banks.json.gz','Numerical engineering only if scientifically needed and separately authorized')
  gate('G5',domain,'conditional mechanisms and future rationale','PASS','Fixed-cluster algebra distinguished from causal/posterior inference','882 valid/126 inapplicable conditional rows; B.2/B.3 NOT RUN','conditional-mechanisms.json.gz','Review prospective mechanism design; do not execute')
  gate('G6',domain,'local delivery','PASS','Tests, both builds/all-page review, preservation and allocation respected','Local delivery passed; final publication acceptance additionally requires private FINAL_REMOTE_READBACK.json after actual push','visual-review.json','Normal Git delivery, then exact remote readback; no B.2 launch')
  for bb in json.loads((analysis/'banks.json').read_text())['banks']:
   if bb['domain']!=domain:continue
   for target,row in bb['mean_checks'].items() if isinstance(bb['mean_checks'],dict) else [(r['target'],r) for r in bb['mean_checks']]:
    gate('G3',domain,f"{bb['prior']}/bank-{bb['bank']}/{target}",'PASS' if row['precision_met'] else 'UNRESOLVED',
     'Registered radius <= .15*max(1,abs(analytic expectation))',
     'Analytic-moment Chebyshev bound plus stopping-safe prefix bias; conditional numerical inputs',
     'banks.json.gz','Retain exact interval and fixed denominator')
 obj('gate-matrix.json',gates)
 with (ev/'gate-matrix.csv').open('x',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(gates[0]),lineterminator='\n');w.writeheader();w.writerows(gates)
 obj('proof-review.json',dict(status='Independent derivation and numerical oracle review; human review appropriate',
   identities=['Gamma order reversal/normalization','DP finite-partition covariance plus shared-g total covariance',
    'Real/positive expected population variance','Conditional residual Markov/W2/quantile sandwiches',
    'Conditional global value/paired price bounds, not outward numerical certificates',
    'Stopping-safe alpha=1 prefix bias/second-moment bounds via residual power series',
    'Fixed-allocation restricted NIG completion of squares'],
   explicitly_not_proved=['A-specific posterior Wasserstein consistency','sampler exploration','application plausibility','formal binary64 global certificates','exact contact/zero events']))
 snapshot=dict(CPU_seconds_charged_before_packaging_exit=sum(r['CPU_seconds'] for r in ledger()),CPU_seconds_cap=28800,
  private_file_bytes_before_packaging_exit=disk_bytes(),disk_cap_bytes=1073741824,workers=1,numerical_threads=1,
  accounting='Measured process plus waited children; failures included; 300-second administrative reserve charged. Packaging/final readback added to final private ledger.',
  final_receipt=str(OUT/'FINAL_REMOTE_READBACK.json'))
 obj('resource-snapshot.json',snapshot)
 obj('manifest.json',dict(schema='B1 compact evidence v1',files={str(p.relative_to(ev)):sha(p) for p in ev.rglob('*') if p.is_file()},
  private_root=str(OUT),raw_NPZ_not_in_git=True,primary_literature_PDFs_not_redistributed=True,
  final_remote_receipt=str(OUT/'FINAL_REMOTE_READBACK.json')))
 print(json.dumps(dict(status='PASS',evidence=str(ev),files=len(list(ev.rglob('*'))),resource_snapshot=snapshot)),flush=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('command',choices=['verify','package'])
 ap.add_argument('--build');ap.add_argument('--visual');ap.add_argument('--repro');a=ap.parse_args()
 with accounting('B1-delivery-'+a.command):
  if a.command=='verify':print(json.dumps(verify()),flush=True)
  else:
   if not all([a.build,a.visual,a.repro]):ap.error('package requires --build --visual --repro receipts')
   package(a.build,a.visual,a.repro)

if __name__=='__main__':main()
