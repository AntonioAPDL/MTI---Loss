"""Compact B3 evidence; no fitting, posterior banks or observations in Git."""
import argparse,gzip,hashlib,json,stat,subprocess
from pathlib import Path
try:
 from .common import OUT,SOURCE,ROOT,read,write,install,sha,git,preservation,ledger,disk,configuration,accounting
except ImportError:
 import sys
 OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT/'worktree'))
 from research.bayesian_population.stage_b3_target_oriented_evaluation.common import OUT,SOURCE,ROOT,read,write,install,sha,git,preservation,ledger,disk,configuration,accounting
REL='research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2';EV=ROOT/REL

def verify(root=ROOT):
 root=Path(root);ev=root/REL;m=json.loads((ev/'manifest.json').read_text());sources=json.loads((ev/'source-files.json').read_text())
 for rel,h in m['files'].items():
  assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
  assert sha(ev/rel)==h,'Evidence changed: '+rel
 for rel,h in sources.items():
  assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
  assert sha(root/rel)==h,'Source/artifact changed: '+rel
 for r in json.loads((ev/'compression-roundtrip.json').read_text()):assert hashlib.sha256(gzip.decompress((ev/r['path']).read_bytes())).hexdigest()==r['raw_SHA256']
 close=ev/'delivery-closeout.json';final=None
 if close.exists():
  c=read(close);assert c['status']=='PASS' and c['payload_manifest_SHA256']==sha(ev/'manifest.json') and c['source_files_SHA256']==sha(ev/'source-files.json')
  payload=c['verified_payload_commit'];assert len(payload)==40 and all(v in '0123456789abcdef' for v in payload)
  inside=subprocess.run(['git','rev-parse','--is-inside-work-tree'],cwd=root,text=True,capture_output=True)
  final=dict(status='CONTENT_MATCHES_GIT_ANCESTRY_UNVERIFIED',verified_payload_commit=payload)
  if inside.returncode==0:
   git('merge-base','--is-ancestor',payload,'HEAD',cwd=root)
   changed=git('diff','--name-only',payload,'HEAD',cwd=root).splitlines();assert set(changed)<=set([REL+'/delivery-closeout.json'])
   committed=subprocess.check_output(['git','show','HEAD:'+REL+'/delivery-closeout.json'],cwd=root);assert hashlib.sha256(committed).hexdigest()==sha(close),'Uncommitted closeout change'
   final=dict(status='PASS',verified_payload_commit=payload,carrier_HEAD=git('rev-parse','HEAD',cwd=root),only_delivery_closeout_added_since_payload=True)
 return dict(status='PASS',evidence_files=len(m['files']),source_and_artifact_files=len(sources),all_compressed_roundtrips=True,separate_G6_delivery_closeout=final)

def seal():
 assert (OUT/'EXECUTION_COMPLETE.json').exists()
 if (EV/'manifest.json').exists():return verify()
 assert read(OUT/'DERIVED_ANALYSIS_VALIDATED.json')['status']=='PASS';visual=read(OUT/'VISUAL_REVIEW.json');assert visual['status']=='PASS';build=read(visual['build_receipt']);assert not build['warnings'];assert sha(build['PDF'])==visual['PDF_SHA256'];before=preservation()
 install(SOURCE/'artifacts/B3_ADVISOR_REPORT.pdf',Path(build['PDF']).read_bytes());compressed=[]
 def put(name,data):install(EV/name,data)
 def obj(name,value):write(EV/name,value)
 def pack(name,data):
  if name.endswith('.gz'):name=name[:-3]
  payload=gzip.compress(data,mtime=0);assert gzip.decompress(payload)==data;put(name+'.gz',payload);compressed.append(dict(path=name+'.gz',raw_SHA256=hashlib.sha256(data).hexdigest(),gzip_SHA256=hashlib.sha256(payload).hexdigest(),raw_bytes=len(data)))
 required=['DELIVERY_START.json','PUBLIC_CLASSIFIER_SEMANTIC_READBACK.json','DERIVED_SELECTION_READBACK.json','PROGRESSIVE_CACHE_READBACK.json','PROGRESSIVE_M_REGISTRATION.json','PROGRESSIVE_M_COMPLETE.json','PROGRESSIVE_OBS_REGISTRATION.json','NUMERICAL_RISK_READBACK.json','SCIENTIFIC_DECISION.json','CONFIG_SCOPE_INTERPRETATION.json','CITATION_READBACK.json','AUTHOR_AUTHORIZATION.json','REMOTE_BASELINE.json','LOCKED_REGISTRATION.json','B2R_READBACK.json','SOURCE_READBACK.json','PREFLIGHT_PASS.json','FOCUSED_FINAL.json','INDEPENDENT_TRUTH_QUADRATURE.json','T_AUDIT_REPORT.json','T_VISUAL_REVIEW.json','ORACLE_SCOPE_NOTE.json','SCIENTIFIC_MANIFEST.json','EXECUTION_COMPLETE.json','DERIVED_ANALYSIS_CORRECTION_01.json','DERIVED_ANALYSIS_CORRECTION_02.json','DERIVED_ANALYSIS_CORRECTION_03.json','DERIVED_ANALYSIS_SOURCE_LOCK_V3.json','DERIVED_CORRECTION_FINAL_TESTS.json','DERIVED_ANALYSIS_VALIDATED.json','SERIAL_REFERENCE_REGISTRATION.json','SERIAL_REFERENCE_SENSITIVITY.json','SCIENTIFIC_INTERPRETATION_TABLES.json','PRIMARY_ENDPOINTS.csv','FIXED_ACTIONS.csv','SBC_PER_ID_RANKS.csv','TARGET_LEDGER_RECEIPT.json','FIT_COSTS.json','RUN_SOURCE_AND_REPLAY.json','INDEPENDENT_SUMMARY_VERIFICATION.json','OBSERVED_TAIL_DECOMPOSITION.json','SENSITIVITY_ANALYSIS.json','GATES.json','VISUAL_REVIEW.json']
 for name in required:
  p=OUT/name;assert p.is_file(),'Required receipt missing: '+name
  if name in ['T_AUDIT_REPORT.json','OBSERVED_TAIL_DECOMPOSITION.json']:
   value=read(p)
   for r in value.get('records',value.get('cases',[])):r.pop('component_diagnostics',None);r.pop('rows',None)
   data=json.dumps(value,sort_keys=True,separators=(',',':')).encode()
  else:data=p.read_bytes()
  if len(data)>250000:pack(name,data)
  else:put(name,data)
 for pattern in ['DERIVED_CORRECTION_TESTS*.json','CANONICAL_FOCUSED*.json','CANONICAL_FOCUSED*.log','STAGING_FAILURE*.json','REVIEWED_REPORT-*.json','REPORT_PREPARATION-*.json']:
  for p in sorted(OUT.glob(pattern)):
   if not (EV/p.name).exists():
    if p.stat().st_size>250000:pack(p.name,p.read_bytes())
    else:put(p.name,p.read_bytes())
 for name in ['DESIGN_INTERPRETATION_NOTES.md','SENSITIVITY_REGISTRATION.json','SBC_SERIAL_AND_EXTENSION_SENSITIVITY.json','FINAL_RELEASE_TESTS.json']:
  p=OUT/name
  if p.exists():put(name,p.read_bytes())
 derived_provenance=[]
 for name in ['SBC_VALIDATED.json','MECHANISM_VALIDATED.json']:
  value=read(OUT/name)
  if name.startswith('MECHANISM'):
   for r in value['rows']:
    if r.get('decomposition'):r['decomposition'].pop('rows',None)
  else:
   for r in value['per_ID']:
    for t in r.get('targets',[]):t.pop('posterior_interval_endpoints',None)
  compact=name.replace('.json','_COMPACT.json');pack(compact,json.dumps(value,sort_keys=True,separators=(',',':')).encode());derived_provenance.append(dict(private_name=name,private_original_SHA256=sha(OUT/name),public_compact_name=compact+'.gz',public_gzip_SHA256=sha(EV/(compact+'.gz')),transformations='Canonical compact JSON; omit bulky per-state decomposition rows or per-draw numerical endpoints only. Full original files/hash references remain in private archive, no statistical rows or statuses dropped.'))
 obj('derived-summary-provenance.json',derived_provenance)
 ledgerpath=OUT/'VALIDATED_TARGET_LEDGER.jsonl.gz';assert ledgerpath.is_file();data=gzip.decompress(ledgerpath.read_bytes());pack('VALIDATED_TARGET_LEDGER.jsonl',data)
 raw={};records=[]
 for p in sorted((OUT/'fits').glob('*/identity.json')):
  identity=read(p);identity['spec']={k:v for k,v in identity['spec'].items() if k not in ['data','oracle_labels']};d=p.parent
  record=dict(id=d.name,identity=identity,result=read(d/'result.json') if (d/'result.json').exists() else None,attempts=[read(q) for q in sorted(d.glob('attempt-*.json'))],interruptions=[read(q) for q in sorted(d.glob('interruption-*.json'))]);records.append(record)
  for f in d.rglob('*'):
   if f.is_file():raw[str(f.relative_to(OUT))]=dict(SHA256=sha(f),bytes=f.stat().st_size,mode=oct(stat.S_IMODE(f.stat().st_mode)))
  for f in sorted(d.glob('diagnostics-*/diagnostics.csv')):pack(d.name+'-'+f.parent.name+'.csv',f.read_bytes())
 pack('all-fit-attempts-final-rows.jsonl',b''.join(json.dumps(r,sort_keys=True,separators=(',',':')).encode()+b'\n' for r in records));pack('private-chain-file-manifest.json',json.dumps(raw,sort_keys=True,separators=(',',':')).encode())
 tests=[]
 for p in sorted((OUT/'tests').glob('*/verdict.json')):
  tests.append(read(p))
  for name in ['tests.log','B3-tests.log','correction-tests.log']:
   q=p.with_name(name)
   if q.exists():pack('tests-'+p.parent.name+'-'+name,q.read_bytes())
 obj('test-attempts.json',tests);obj('build.json',build);obj('protected-starting-files.json',read(OUT/'baseline.json'));obj('preservation-at-seal.json',before);pack('usage-at-seal.jsonl',(OUT/'usage.jsonl').read_bytes());obj('resource-at-seal.json',dict(charged_CPU_hours=sum(r['CPU_seconds'] for r in ledger())/3600,private_bytes=disk(),limits=configuration()['budget'],scope='Snapshot only; final external receipt adds actual delivery/Git/archive charges without double counting.'))
 obj('compression-roundtrip.json',compressed);obj('source-files.json',{str(p.relative_to(ROOT)):sha(p) for p in SOURCE.rglob('*') if p.is_file() and '__pycache__' not in p.parts})
 obj('manifest.json',dict(schema='B3 compact evidence v2',files={str(p.relative_to(EV)):sha(p) for p in EV.rglob('*') if p.is_file()},source_commit_before_evidence=git('rev-parse','HEAD'),actual_run_source=read(OUT/'LOCKED_REGISTRATION.json')['source_commit'],private_root=str(OUT),final_acceptance=str(OUT/'FINAL_REMOTE_READBACK.json'),recovery=str(OUT/'FINAL_RECOVERY.json'),raw_arrays_data_labels_private=True))
 result=verify();write('DELIVERY_SEAL.json',dict(status='PASS',manifest_SHA256=sha(EV/'manifest.json'),checks=result));return result
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('command',choices=['verify','seal']);p.add_argument('--root',default=str(ROOT));a=p.parse_args()
 if a.command=='verify':print(json.dumps(verify(a.root)),flush=True)
 else:
  with accounting('B3-compact-evidence-hash-and-seal'):print(json.dumps(seal()),flush=True)
