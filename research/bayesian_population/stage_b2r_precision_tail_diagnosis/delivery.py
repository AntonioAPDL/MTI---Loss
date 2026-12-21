"""Compact B2R evidence and portable readback; raw chain/data files stay private."""
import argparse,gzip,hashlib,json
from pathlib import Path
from .common import OUT,SOURCE,ROOT,configuration,read,write,install,sha,git,preservation,ledger,disk
EV=ROOT/'research/bayesian_population/evidence/stage_b2r_precision_tail_diagnosis_v1'
def verify(root=ROOT):
 root=Path(root);ev=root/'research/bayesian_population/evidence/stage_b2r_precision_tail_diagnosis_v1';manifest=json.loads((ev/'manifest.json').read_text());sources=json.loads((ev/'source-files.json').read_text())
 for rel,h in manifest['files'].items():
  assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
  if sha(ev/rel)!=h:raise ValueError('Evidence changed: '+rel)
 for rel,h in sources.items():
  assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
  if sha(root/rel)!=h:raise ValueError('Source/artifact changed: '+rel)
 for r in json.loads((ev/'compression-roundtrip.json').read_text()):assert hashlib.sha256(gzip.decompress((ev/r['path']).read_bytes())).hexdigest()==r['raw_SHA256']
 return dict(status='PASS',evidence_files=len(manifest['files']),source_and_artifact_files=len(sources))
def seal():
 assert (OUT/'EXECUTION_COMPLETE.json').exists()
 if (EV/'manifest.json').exists():print(json.dumps(verify()));return
 before=preservation();visual=read(OUT/'VISUAL_REVIEW.json');assert visual['status']=='PASS';build=read(visual['build_receipt']);assert not build['warnings'] and sha(build['PDF'])==visual['PDF_SHA256']
 install(SOURCE/'artifacts/B2R_ADVISOR_REPORT.pdf',Path(build['PDF']).read_bytes());compressed=[]
 def put(name,data):install(EV/name,data)
 def obj(name,data):write(EV/name,data)
 def pack(name,data):
  encoded=gzip.compress(data,mtime=0);assert gzip.decompress(encoded)==data;put(name+'.gz',encoded);compressed.append(dict(path=name+'.gz',raw_SHA256=hashlib.sha256(data).hexdigest(),gzip_SHA256=hashlib.sha256(encoded).hexdigest(),raw_bytes=len(data)))
 names=['AUTHOR_AUTHORIZATION.json','INFRASTRUCTURE.json','ENVIRONMENT.json','OBSERVED_LIMITS.json','REMOTE_BASELINE.json','LOCKED_REGISTRATION.json','AUDIT.json','B2_READBACK.json','PROFILE.json','DESIGN_AND_PROJECTION.json','SBC_POWER.json','GROUPED_R_SMOKE.json','RUN_SOURCE_AND_REPLAY.json','ESTIMATOR_COMPARISON.json','REPORT_PREPARATION.json','VISUAL_REVIEW.json','EXECUTION_COMPLETE.json']
 for name in names:
  p=OUT/name
  if p.stat().st_size>400000:pack(name,p.read_bytes())
  else:put(name,p.read_bytes())
 obj('build.json',build);obj('protected-starting-files.json',read(OUT/'baseline.json'));obj('preservation-at-seal.json',before)
 for name in ['SBC_NOT_RUN.json','mechanism_NOT_RUN.json']:
  if (OUT/name).exists():put(name,(OUT/name).read_bytes())
 for name in ['SBC_RESULTS.json','MECHANISM_RESULTS.json']:
  if not (OUT/name).exists():continue
  value=read(OUT/name)
  if name=='MECHANISM_RESULTS.json':
   for r in value['rows']:
    if r.get('decomposition'):r['decomposition'].pop('rows',None)
  else:
   for r in value['per_ID']:
    for t in r.get('ranks',{}).get('rows',[]):t.pop('posterior_interval_endpoints',None)
  obj(name.replace('.json','_COMPACT.json'),value)
 records=[];seeds=[];rawfiles={}
 for p in sorted((OUT/'fits').glob('*/identity.json')):
  identity=read(p);d=p.parent;spec=identity['spec'];private_data_SHA256=identity['data_SHA256'];spec={k:v for k,v in spec.items() if k not in ['data','oracle_labels']};identity['spec']=spec
  record=dict(id=d.name,identity=identity,result=read(d/'result.json') if (d/'result.json').exists() else None,attempts=[read(q) for q in sorted(d.glob('attempt-*.json'))],interruptions=[read(q) for q in sorted(d.glob('interruption-*.json'))]);records.append(record)
  from .study import identity_seed
  seeds.append(dict(id=d.name,source_commit=identity['source_commit'],sampler_seed=configuration()['master_seed']+identity_seed(d.name),chain_coordinates=[0,1,2,3],emission_seeds=[configuration()['master_seed']+identity_seed(d.name+'emission')+c for c in range(4)],per_state_coordinates='iteration,801 occupied; iteration,802,inner for full populations',data_SHA256=private_data_SHA256))
  for f in d.rglob('*'):
   if f.is_file():rawfiles[str(f.relative_to(OUT))]=dict(SHA256=sha(f),bytes=f.stat().st_size)
  for f in d.glob('diagnostics-*/diagnostics.csv'):pack(d.name+'-'+f.parent.name+'.csv',f.read_bytes())
 pack('all-fits-attempts-and-final-rows.jsonl',b''.join(json.dumps(r,sort_keys=True,separators=(',',':')).encode()+b'\n' for r in records));pack('private-chain-file-manifest.json',json.dumps(rawfiles,sort_keys=True).encode())
 obj('seed-manifest.json',dict(rows=seeds,CRP='master,930,domain,replicate',mechanism='master,940,domain,cell,replicate',BB='master,950,domain,cell,replicate',rank='master,970,domain,replicate',power='master,971,1',software='Fixed disjoint n5 DPM CRP ID800001 and256 conjugate-normal power cases are software only',raw_data_and_labels_private=True))
 tests=[]
 for p in sorted((OUT/'tests').glob('*/verdict.json')):
  tests.append(read(p));pack('tests-'+p.parent.name+'.log',p.with_name('tests.log').read_bytes())
 obj('test-attempts.json',tests);pack('usage-at-seal.jsonl',(OUT/'usage.jsonl').read_bytes());obj('resource-at-seal.json',dict(charged_CPU_hours=sum(r['CPU_seconds'] for r in ledger())/3600,private_bytes=disk(),limits=configuration()['budget'],scope='Snapshot before final Git/restores. Worker/R costs, failed software attempts and conservative allowances remain; final external receipt closes actual total.'))
 obj('compression-roundtrip.json',compressed);obj('source-files.json',{str(p.relative_to(ROOT)):sha(p) for p in SOURCE.rglob('*') if p.is_file() and '__pycache__' not in p.parts})
 obj('manifest.json',dict(schema='B2R compact evidence v1',files={str(p.relative_to(EV)):sha(p) for p in EV.rglob('*') if p.is_file()},source_commit_before_evidence=git('rev-parse','HEAD'),actual_run_source=read(OUT/'LOCKED_REGISTRATION.json')['source_commit'],private_root=str(OUT),final_acceptance=str(OUT/'FINAL_REMOTE_READBACK.json'),recovery=str(OUT/'FINAL_RECOVERY.json'),raw_arrays_data_labels_private=True))
 write('DELIVERY_SEAL.json',dict(status='PASS',manifest_SHA256=sha(EV/'manifest.json'),checks=verify()));print(json.dumps(verify()),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('command',choices=['verify','seal']);p.add_argument('--root',default=str(ROOT));a=p.parse_args()
 print(json.dumps(verify(a.root))) if a.command=='verify' else seal()
