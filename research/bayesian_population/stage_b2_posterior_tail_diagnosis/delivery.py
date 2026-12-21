"""Compact evidence seal and independent source/artifact readback."""
import gzip,hashlib,json,subprocess
from pathlib import Path
from .common import OUT,SOURCE,ROOT,CONFIG,write,sha,git,ledger,disk,preservation,install
EV=ROOT/'research/bayesian_population/evidence/stage_b2_posterior_tail_diagnosis_v1'

def verify(root=ROOT):
 root=Path(root);ev=root/'research/bayesian_population/evidence/stage_b2_posterior_tail_diagnosis_v1';manifest=json.loads((ev/'manifest.json').read_text())
 for rel,h in manifest['files'].items():
  assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
  if sha(ev/rel)!=h:raise ValueError('Evidence changed: '+rel)
 sources=json.loads((ev/'source-files.json').read_text())
 for rel,h in sources.items():
  assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
  if sha(root/rel)!=h:raise ValueError('Source/artifact changed: '+rel)
 for r in json.loads((ev/'compression-roundtrip.json').read_text()):assert hashlib.sha256(gzip.decompress((ev/r['path']).read_bytes())).hexdigest()==r['raw_sha256']
 return dict(status='PASS',evidence_files=len(manifest['files']),source_and_artifact_files=len(sources))

def seal():
 if (EV/'manifest.json').exists():print(json.dumps(verify()));return
 protected=preservation();visual=json.loads((OUT/'VISUAL_REVIEW.json').read_text());assert visual['status']=='PASS' and visual['pages']==4
 receipt=json.loads(Path(visual['build_receipt']).read_text());assert not receipt['warnings'] and sha(receipt['PDF'])==visual['PDF_sha256']
 artifacts=SOURCE/'artifacts';artifacts.mkdir();install(artifacts/'B2_ADVISOR_REPORT.pdf',Path(receipt['PDF']).read_bytes())
 def put(name,data):install(EV/name,data)
 def obj(name,data):write(EV/name,data)
 packed=[]
 def compress(name,data):
  encoded=gzip.compress(data,mtime=0);assert gzip.decompress(encoded)==data;put(name+'.gz',encoded);packed.append(dict(path=name+'.gz',raw_sha256=hashlib.sha256(data).hexdigest(),gzip_sha256=hashlib.sha256(encoded).hexdigest(),raw_bytes=len(data)))
 names=['AUTHOR_AUTHORIZATION.json','G0.json','G1.json','G1_AMENDMENT_01.json','PROFILE.json','G2.json','engineering.json','engineering-r1.json','qualification-r1.json','TINY_PREDICTIVE_ORACLE.json','INPUTS_AND_RUN_CODE.json','AUXILIARY_TARGETS.json','SBC_SYNTHETIC_POWER_REPLAY.json','SBC_NOT_RUN.json','MECHANISMS_NOT_RUN.json','QUALIFICATION_SUMMARY.json','FINAL_TESTS.json','REPORT_PREPARATION.json','VISUAL_REVIEW.json']
 for name in names:put(name,(OUT/name).read_bytes())
 obj('build.json',receipt);obj('preservation-at-seal.json',protected)
 records=[];raw_manifest={};seedrows=[]
 from .study import identity_seed
 for p in sorted((OUT/'fits').glob('*/identity.json')):
  identity=json.loads(p.read_text());d=p.parent
  records.append(dict(id=d.name,identity=identity,result=json.loads((d/'result.json').read_text()) if (d/'result.json').exists() else None,attempts=[json.loads(q.read_text()) for q in sorted(d.glob('attempt-*.json'))],interruptions=[json.loads(q.read_text()) for q in d.glob('interruption-*.json')]))
  seedrows.append(dict(id=d.name,allocation_seed=CONFIG['seeds']['master']+identity_seed(d.name),chain_coordinates=[0,1,2,3],output_seed_roots=[CONFIG['seeds']['master']+identity_seed(d.name+'output')+i for i in range(4)],generator='NumPy PCG64 / SeedSequence; per-state (iteration,550)',manifest_reconstructed_and_bitwise_checked=True))
  for f in d.rglob('*'):
   if f.is_file():raw_manifest[str(f.relative_to(OUT))]=dict(sha256=sha(f),bytes=f.stat().st_size)
  for f in sorted(d.glob('diagnostics-*/diagnostics.csv')):compress(d.name+'-'+f.parent.name+'.csv',f.read_bytes())
 compress('all-cohorts-and-attempts.jsonl',b''.join(json.dumps(r,sort_keys=True,separators=(',',':')).encode()+b'\n' for r in records))
 obj('seed-manifest.json',dict(rows=seedrows,software='Disjoint fixed seeds in tests; own-model ID90001/n5 and mechanism ID901 are software checks only',profiles='Timing profiles share a root; no independence/inference claim'))
 obj('private-chain-file-manifest.json',dict(files=raw_manifest,raw_arrays_kept_private=True))
 testrecords=[]
 for p in sorted((OUT/'tests').glob('*/verdict.json')):
  testrecords.append(json.loads(p.read_text()));compress('tests-'+p.parent.name+'.log',(p.parent/'tests.log').read_bytes())
 obj('test-attempts.json',testrecords)
 for p in sorted((OUT/'builds').glob('*/receipt.json')):compress('build-'+p.parent.name+'.log',(p.parent/'B2_ADVISOR_REPORT.log').read_bytes())
 compress('known_partial_SBC_power_JSON.txt',(OUT/'SBC_SYNTHETIC_POWER.json').read_bytes());compress('failed-SBC-power-serialization.log',(OUT/'SBC-power.log').read_bytes())
 compress('usage-at-seal.jsonl',(OUT/'usage.jsonl').read_bytes());obj('compression-roundtrip.json',packed)
 obj('resource-at-seal.json',dict(charged_CPU_seconds=sum(r['CPU_seconds'] for r in ledger()),private_file_bytes=disk(),limits=CONFIG['budget'],note='Final external receipt includes Git/restores/rebuild; interruptions and failed JSON dump charged'))
 obj('source-files.json',{str(p.relative_to(ROOT)):sha(p) for p in SOURCE.rglob('*') if p.is_file() and '__pycache__' not in p.parts})
 obj('manifest.json',dict(schema='B2 stop-branch evidence v1',files={str(p.relative_to(EV)):sha(p) for p in EV.rglob('*') if p.is_file()},source_commit_before_evidence=git('rev-parse','HEAD'),private_root=str(OUT),G2='UNRESOLVED',scientific_SBC_outer=0,scientific_mechanism_datasets=0,final_acceptance=str(OUT/'FINAL_REMOTE_READBACK.json'),recovery=str(OUT/'FINAL_RECOVERY.json'),full_chain_arrays_private=True,known_partial='known_partial_SBC_power_JSON.txt.gz is a failed original dump, not scientific evidence'))
 write('DELIVERY_SEAL.json',dict(status='PASS',evidence_manifest_SHA256=sha(EV/'manifest.json'),source_commit_before_evidence=git('rev-parse','HEAD'),checks=verify()))
 print(json.dumps(verify()),flush=True)
