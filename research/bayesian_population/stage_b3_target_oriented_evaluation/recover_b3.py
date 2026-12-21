"""Actual incremental payload extraction plus offline history/PDF rebuild."""
import argparse,hashlib,json,os,stat,subprocess,sys,tarfile,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import read,write,sha,accounting,disk,configuration,git
DIRECTORIES=['fits','jobs','datasets','tests','T-audit','T-plots','builds','worktree/research/bayesian_population/stage_b3_target_oriented_evaluation','worktree/research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2']
SUFFIXES={'.py','.json','.jsonl','.csv','.md','.txt','.log','.gz'}

def replay_payload(repo,dest):
 script=r'''import hashlib,json,os,resource,subprocess,sys
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(1073741824,1073741824));resource.setrlimit(resource.RLIMIT_CPU,(300,300))
repo=Path(sys.argv[1]);payload=Path(sys.argv[2]);sys.path.insert(0,str(repo))
import numpy as np
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_chain,identity_seed
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import emit
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.posterior import Sampler
cfg=json.loads((repo/'research/bayesian_population/stage_b3_target_oriented_evaluation/config.json').read_text())
cases=['B3-SBC-real-0','B3-SBC-positive-0','B3-M-real-tail3-2','B3-M-positive-tail0-0','B3-M-positive-tail0-0-oracle','B3-T-B2R-Q-6-real','B3-M-real-tail3-2-sensitivity'];records=[];cache={}
for ident in cases:
 folder=payload/'fits'/ident;identity=json.loads((folder/'identity.json').read_text());spec=identity['spec'];source=identity['source_commit'];checks=[]
 assert hashlib.sha256((repo/'research/bayesian_population/stage_b3_target_oriented_evaluation/config.json').read_bytes()).hexdigest()==identity['config_SHA256']
 assert hashlib.sha256(np.asarray(spec['data'],dtype='<f8').tobytes()).hexdigest()==identity['data_SHA256']
 for rel,h in identity['sources'].items():
  key=(source,rel)
  if key not in cache:cache[key]=hashlib.sha256(subprocess.check_output(['git','show',source+':'+rel],cwd=repo)).hexdigest()
  assert cache[key]==h
 for c in range(4):
  arrays,_=load_chain(folder/('chain-'+str(c)));assert len(arrays['raw'])>=256
  sampler=Sampler(spec['data'],spec['domain'],spec.get('continuation_seed',cfg['master_seed']+identity_seed(ident)),c,fixed_labels=spec.get('oracle_labels'));sampler.labels=arrays['labels'][0].astype(int);sampler.g=float(arrays['state'][0,0]);sampler.iteration=int(arrays['state'][0,2]);seed=spec.get('continuation_emission_seed',cfg['master_seed']+identity_seed(ident+'emission'))+c
  generated=emit(sampler,seed,spec['threshold'],spec['actions'],cfg['sampler']['inner'],cfg['numerical'],spec.get('with_score',False))
  for name in ['raw','RB','RB_atoms','errors']:assert np.array_equal(generated[name],arrays[name][0]),(ident,c,name)
  successor=None
  if c==0:
   chunks=sorted((folder/'chain-0').glob('chunk-*.json'),key=lambda p:int(p.stem.split('-')[-1]));checkpoint=json.loads(chunks[0].read_text());index=checkpoint['rows'];sampler.restore(checkpoint['state'])
   for _ in range(cfg['sampler']['stride']):sampler.step()
   assert np.array_equal(sampler.labels,arrays['labels'][index]) and sampler.g==arrays['state'][index,0]
   generated=emit(sampler,seed,spec['threshold'],spec['actions'],cfg['sampler']['inner'],cfg['numerical'],spec.get('with_score',False))
   for name in ['raw','RB','RB_atoms','errors']:assert np.array_equal(generated[name],arrays[name][index]),(ident,c,'successor',name)
   successor='PASS'
  checks.append(dict(chain=c,new_stored_states=len(arrays['raw']),first_output_bitwise='PASS',first_checkpoint_successor_bitwise=successor))
 records.append(dict(id=ident,source_commit=source,private_extracted_input=str(folder),chains=checks))
print(json.dumps(dict(status='PASS',cases=records,first_chain_outputs_bitwise=28,checkpoint_successors_bitwise=7,source_blobs_verified=len(cache),offline_Git_HEAD=subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True).strip(),scope='Actual extracted new payload and actual offline Git source, both domains, unresolved/heavy-tail cases, oracle, T and sensitivity. Exact designated RNG replays, no new independent scientific outputs. T first-new-output replay needs no old prefix; full combined T-bank reanalysis still requires referenced B2R archive.')),flush=True)
'''
 path=OUT/'RECOVERED_REPLAY_SOURCE.py';path.write_text(script)
 output=subprocess.check_output([sys.executable,str(path),str(repo),str(dest)],cwd=OUT,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1'),timeout=300)
 result=json.loads(output);assert result['status']=='PASS';result['replay_source_SHA256']=sha(path);write('RECOVERED_POSTERIOR_REPLAY.json',result);return result

def recover():
 assert (OUT/'DELIVERY_SEAL.json').exists() and read(OUT/'VISUAL_REVIEW.json')['status']=='PASS'
 assert not (OUT/'FINAL_RECOVERY.json').exists()
 # Source tree and all historical Git objects are supplied by the separate bundle.
 payload=[]
 for p in sorted(OUT.iterdir()):
  if p.is_file() and p.suffix in SUFFIXES and not p.name.startswith(('FINAL_RECOVERY','health-latest','SUPERVISOR')) and not p.name.endswith(('.tar.gz','.zip','.bundle')):payload.append(p)
 for name in DIRECTORIES+[p.name for p in OUT.glob('release-staging*') if p.is_dir()]:
  for p in sorted((OUT/name).rglob('*')):
   if p.is_file() and '__pycache__' not in p.parts:payload.append(p)
 assert payload and len(payload)==len(set(payload));assert all(not p.is_symlink() for p in payload)
 size=sum(p.stat().st_size for p in payload);assert disk()+2*size<12*1024**3,'Recovery/archive headroom below registered12GiB ceiling'
 entries={str(p.relative_to(OUT)):dict(SHA256=sha(p),bytes=p.stat().st_size,mode=stat.S_IMODE(p.stat().st_mode)) for p in payload}
 manifest=dict(schema='B3 incremental private regular-file archive v1',root=str(OUT),files=entries,actual_run_source=read(OUT/'LOCKED_REGISTRATION.json')['source_commit'],referenced_old_B2R=read(OUT/'B2R_READBACK.json'),scope='Only new B3 payload; old archives reused by reference. T prefix replay requires the referenced B2R archive. Complete source/history in separate Git bundle. Final receipts created afterward are external closeout records.')
 write('ARCHIVE_MANIFEST.json',manifest);archive=OUT/'B3-private-payload.tar.gz';assert not archive.exists()
 with tarfile.open(archive,'x:gz',compresslevel=4) as tar:
  tar.add(OUT/'ARCHIVE_MANIFEST.json',arcname='ARCHIVE_MANIFEST.json',recursive=False)
  for p in payload:tar.add(p,arcname=str(p.relative_to(OUT)),recursive=False)
 archive.chmod(0o600);dest=OUT/'archive-recovery';dest.mkdir(mode=0o700)
 with tarfile.open(archive,'r:gz') as tar:
  names=set()
  for member in tar:
   rel=Path(member.name);assert member.isfile() and not rel.is_absolute() and '..' not in rel.parts and member.name not in names;names.add(member.name);p=dest/rel;p.parent.mkdir(parents=True,exist_ok=True);stream=tar.extractfile(member);assert stream is not None
   with p.open('xb') as f:
    while True:
     block=stream.read(1024*1024)
     if not block:break
     f.write(block)
   p.chmod(member.mode&0o777)
 assert names==set(entries)|{'ARCHIVE_MANIFEST.json'};assert sha(dest/'ARCHIVE_MANIFEST.json')==sha(OUT/'ARCHIVE_MANIFEST.json')
 for rel,row in entries.items():
  p=dest/rel;assert p.stat().st_size==row['bytes'] and stat.S_IMODE(p.stat().st_mode)==row['mode'] and sha(p)==row['SHA256'],rel
 bundle=OUT/'B3-repository.bundle';assert not bundle.exists();subprocess.run(['git','bundle','create',str(bundle),'HEAD','refs/heads/research/mti-stage-b3-target-oriented-evaluation'],cwd=WT,check=True,capture_output=True);bundle.chmod(0o600)
 subprocess.run(['git','bundle','verify',str(bundle)],cwd=WT,check=True,capture_output=True);repo=OUT/'git-recovery';subprocess.run(['git','clone','--no-hardlinks',str(bundle),str(repo)],check=True,capture_output=True);assert git('rev-parse','HEAD',cwd=repo)==git('rev-parse','HEAD')
 # Git preserves executable bits only. Restore registered historical filesystem
 # mode for the one non-664 fixture, without touching the original worktree.
 for r in read(OUT/'baseline.json')['files']:
  p=repo/r['path']
  if p.is_file():p.chmod(r['mode'])
 from research.bayesian_population.stage_b3_target_oriented_evaluation import common
 # Verify byte manifest against an actual independent offline Git checkout.
 import importlib.util
 spec=importlib.util.spec_from_file_location('b3delivery',OUT/'delivery_b3.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);verified=mod.verify(repo)
 source=repo/'research/bayesian_population/stage_b3_target_oriented_evaluation/docs/B3_ADVISOR_REPORT.tex';pdfdest=OUT/'offline-pdf-rebuild';pdfdest.mkdir();env=dict(os.environ,SOURCE_DATE_EPOCH='1797830107',FORCE_SOURCE_DATE='1')
 for i in range(3):
  with (pdfdest/('pass-'+str(i)+'.log')).open('x') as f:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory',str(pdfdest),source.name],cwd=source.parent,env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=120)
 pdf=pdfdest/'B3_ADVISOR_REPORT.pdf';expected=read(OUT/'VISUAL_REVIEW.json')['PDF_SHA256'];assert sha(pdf)==expected,'Offline PDF is not bitwise identical';replayed=replay_payload(repo,dest)
 result=dict(status='PASS',archive=str(archive),archive_SHA256=sha(archive),archive_bytes=archive.stat().st_size,payload_files_verified=len(entries),payload_bytes=sum(r['bytes'] for r in entries.values()),all_payload_hashes_and_modes_verified=True,actual_extraction_root=str(dest),bundle=str(bundle),bundle_SHA256=sha(bundle),offline_Git_clone=str(repo),offline_HEAD=git('rev-parse','HEAD',cwd=repo),offline_evidence=verified,offline_PDF=str(pdf),offline_PDF_SHA256=sha(pdf),bitwise_PDF_rebuild=True,recovered_posterior_replay=replayed,old_archives_reused_by_reference=True,source_commit_at_recovery=git('rev-parse','HEAD'));write('FINAL_RECOVERY.json',result);print(json.dumps(result),flush=True)
if __name__=='__main__':
 with accounting('B3-actual-private-archive-extract-Git-restore-offline-PDF'):recover()
