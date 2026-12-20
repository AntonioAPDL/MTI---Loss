"""Additive evidence sealing and readback; publication/recovery metadata is private."""
import gzip,hashlib,json,time
from pathlib import Path
from .common import OUT,ROOT,SOURCE,CONFIG,sha,write,git,ledger,disk
from .audit import preservation
from .bank_reader import Reader

EV=ROOT/'research/bayesian_population/evidence/stage_b1r_prior_refinement_v1'

def verify_evidence(root=ROOT):
 ev=Path(root)/'research/bayesian_population/evidence/stage_b1r_prior_refinement_v1'
 manifest=json.loads((ev/'manifest.json').read_text())
 for path,h in manifest['files'].items():
  if sha(ev/path)!=h:raise ValueError('corrupt delivered evidence: '+path)
 for path,h in json.loads((ev/'source-files.json').read_text()).items():
  if sha(Path(root)/path)!=h:raise ValueError('corrupt delivered source/artifact: '+path)
 return dict(status='PASS',evidence_files=len(manifest['files']),source_files=len(json.loads((ev/'source-files.json').read_text())))

def verify_run_sources():
 locks=[json.loads((Path(json.loads((OUT/name).read_text())['path'])/'run-lock.json').read_text()) for name in ['CHEAP_COMPLETE.json','SOLVE_COMPLETE.json']]
 for lock in locks:
  for name,h in lock['source_files'].items():
   content=git('show',lock['source_commit']+':research/bayesian_population/stage_b1r_prior_refinement/'+name)
   # Git text reader strips trailing newline; compare canonical file directly
   # with git blob bytes for the authoritative source hash.
   import subprocess
   raw=subprocess.check_output(['git','show',lock['source_commit']+':research/bayesian_population/stage_b1r_prior_refinement/'+name],cwd=ROOT)
   if hashlib.sha256(raw).hexdigest()!=h or sha(SOURCE/name)!=h:raise AssertionError(('run source mismatch',name))
 return dict(status='PASS',run_commits=[r['source_commit'] for r in locks],source_files_verified=True)

def main():
 if (EV/'manifest.json').exists():
  print(json.dumps(verify_evidence()),flush=True);return
 intact=preservation();runs=verify_run_sources()
 reader=Reader()
 for row in reader.rows:reader.original(row['id'])
 visual=json.loads((OUT/'VISUAL_REVIEW.json').read_text())
 if visual['status']!='PASS':raise ValueError('all-page review absent')
 build=json.loads((OUT/'BUILD.json').read_text());buildfolder=Path(build['path']);br=json.loads((buildfolder/'receipt.json').read_text())
 if any(d['warnings'] for d in br['documents']):raise ValueError('build warning unresolved')
 artifact=SOURCE/'artifacts';artifact.mkdir()
 for doc in br['documents']:
  if sha(doc['path'])!=doc['pdf_sha256']:raise ValueError('PDF changed since review')
  with (artifact/(doc['name']+'.pdf')).open('xb') as f:f.write(Path(doc['path']).read_bytes())
 def put(name,data):
  with (EV/name).open('xb') as f:f.write(data)
 def obj(name,data):put(name,(json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+'\n').encode())
 packed=[]
 def compress(name,data):
  encoded=gzip.compress(data,mtime=0);assert gzip.decompress(encoded)==data
  put(name+'.gz',encoded);packed.append(dict(path=name+'.gz',raw_sha256=hashlib.sha256(data).hexdigest(),gzip_sha256=hashlib.sha256(encoded).hexdigest(),roundtrip='PASS',raw_bytes=len(data)))
 for name in ['INPUT_AUDIT.json','ENVIRONMENT.json','ORACLES.json','CHEAP_COMPLETE.json','PROFILE.json','SOLVE_COMPLETE.json','SUMMARY.json','FIXED_ACTION_AUDIT.json','GATE_MAPPING.json','VISUAL_REVIEW.json','BUILD.json']:
  put(name,(OUT/name).read_bytes())
 compress('CENTERING_AUDIT.json',(OUT/'CENTERING_AUDIT.json').read_bytes())
 compress('usage-at-evidence-seal.jsonl',(OUT/'usage.jsonl').read_bytes())
 obj('new-allocation.json',dict(user_authorized=True,workers=1,numerical_threads=1,CPU_seconds_cap=14400,RAM_bytes_cap=2147483648,private_disk_bytes_cap=1073741824,
  reply='Authorize this bounded serial B.1R allocation',scope='No independent populations/posterior work; registered deterministic replay/continuation only'))
 obj('preservation-at-seal.json',intact);obj('run-source-check.json',runs);obj('build.json',br)
 summary=json.loads((OUT/'SUMMARY.json').read_text());folder=Path(summary['path'])
 for name in ['cheap-banks.json','functional-banks.json','paired-populations.csv']:compress(name,(folder/name).read_bytes())
 cheap=json.loads((OUT/'CHEAP_COMPLETE.json').read_text());cp=Path(cheap['path'])
 assert sha(cp/'records.jsonl')==cheap['records_sha256']
 compress('all-6144-paired-records.jsonl',(cp/'records.jsonl').read_bytes());obj('cheap-run-lock.json',json.loads((cp/'run-lock.json').read_text()))
 solve=json.loads((OUT/'SOLVE_COMPLETE.json').read_text());sp=Path(solve['path'])
 cases=sorted(sp.glob('case-*.json'));assert len(cases)==321
 lines=b''.join(json.dumps(json.loads(p.read_text()),separators=(',',':'),sort_keys=True).encode()+b'\n' for p in cases)
 compress('all-321-functional-cases.jsonl',lines)
 compress('holdout-fixtures.json',(sp/'holdout-fixtures.json').read_bytes())
 profile=json.loads((OUT/'PROFILE.json').read_text());pp=Path(profile['path'])
 compress('engineering-fixtures.json',(pp/'engineering-fixtures.json').read_bytes())
 obj('solver-run-lock.json',json.loads((sp/'run-lock.json').read_text()))
 output_hashes={str(p.relative_to(OUT)):sha(p) for p in sorted((OUT/'extensions').rglob('*')) if p.is_file()}
 output_hashes.update({str(p.relative_to(OUT)):sha(p) for p in cases})
 obj('continuation-and-case-manifest.json',dict(files=output_hashes,N_actual_continued_populations=265,N_longer_saved_prefix_reuses=54,N_new_independent_populations=0,
  copied_checkpoint_NPZ_files=len(list((OUT/'extensions').rglob('*.npz'))),scope='Private arrays include actual continuations and exact copies of reused saved checkpoints; counts are distinguished'))
 attempts=[]
 for p in sorted((OUT/'tests').glob('*/verdict.json')):
  r=json.loads(p.read_text());attempts.append(r);compress('tests-'+p.parent.name+'.log',Path(r['log']).read_bytes())
 obj('test-attempts.json',attempts)
 for p in sorted((OUT/'builds').glob('*/receipt.json')):
  for name in ['THEORY','PRIOR_REFINEMENT_REPORT']:compress('build-'+p.parent.name+'-'+name+'.log',(p.parent/(name+'.log')).read_bytes())
 obj('compression-roundtrip.json',packed)
 obj('resource-at-seal.json',dict(charged_CPU_seconds=sum(r['CPU_seconds'] for r in ledger()),private_file_bytes=disk(),
  note='Snapshot before seal exits; final accounting includes Git, recovery and rebuilds in private FINAL_RESOURCE.json',
  limits=CONFIG['allocation'],no_prohibited_jobs=True))
 obj('source-files.json',{str(p.relative_to(ROOT)):sha(p) for p in SOURCE.rglob('*') if p.is_file() and '__pycache__' not in p.parts})
 obj('manifest.json',dict(schema='B1R evidence v1',files={str(p.relative_to(EV)):sha(p) for p in EV.rglob('*') if p.is_file()},
  private_root=str(OUT),original_inputs_read_only=str(reader.receipt['path']),final_private_acceptance=str(OUT/'FINAL_REMOTE_READBACK.json'),
  reproducible_build_receipt=str(OUT/'REPRODUCIBLE_BUILD.json'),archive_recovery_receipt=str(OUT/'FINAL_RECOVERY.json'),
  original_archive_raw_rehash='Inherited as stated in input/preservation audit; no massive historical archive copy',
  full_reanalysis_requires_original_bank_root=True,primary_literature_PDFs_not_redistributed=True))
 write('DELIVERY_SEAL.json',dict(status='PASS',source_commit_before_evidence_commit=git('rev-parse','HEAD'),evidence_manifest_sha256=sha(EV/'manifest.json'),
  checked_original_populations=6144,primary_cases=321,no_new_independent_populations=True,resources_before_seal_exit=dict(CPU_seconds=sum(x['CPU_seconds'] for x in ledger()),bytes=disk())))
 print(json.dumps(dict(status='SEALED',evidence_files=len(list(EV.iterdir())),verify=verify_evidence())),flush=True)
