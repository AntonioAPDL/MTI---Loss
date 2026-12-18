"""Thin incremental archive, full member readback and offline history recovery."""
import io,json,os,shutil,stat,subprocess,tarfile,time
from pathlib import Path
from .common import OUT,ROOT,WORK,accounting,write_json,sha
from .preservation import stream_sha
BASE='b28af580bad804f10f59b2ea7387f60670a0c11f'
BRANCH='refs/heads/research/mti-dpm-target-qualification'

def git(*args,cwd=ROOT):
 return subprocess.check_output(['git',*args],cwd=cwd,text=True,stderr=subprocess.STDOUT).strip()
def main():
 if git('status','--porcelain'):raise RuntimeError('commit verified source/evidence before archive')
 commit=git('rev-parse','HEAD');git('merge-base','--is-ancestor',BASE,commit)
 root=OUT/'delivery-payload';root.mkdir(exist_ok=False)
 bundle=root/'stage-history.bundle';git('bundle','create',str(bundle),BRANCH,'^'+BASE);git('bundle','verify',str(bundle))
 for label,src in [('source',Path(__file__).parent),('evidence',ROOT/'research/bayesian_population/evidence/dpm_target_qualification_v1')]:
  for p in src.rglob('*'):
   if p.is_file() and '__pycache__' not in p.parts:
    dest=root/label/p.relative_to(src);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
 for name in ['historical-manifest-index.json','usage.jsonl','IMPLEMENTATION_BRIEF.txt','author-scope.json']:
  shutil.copy2(OUT/name,root/name)
 # Primary-source PDFs are intentionally not redistributed.
 (root/'RECOVERY.txt').write_text('Incremental source checkpoint '+commit+'; requires previous sharp-minimax source checkpoint '+BASE+'.\nFirst restore the old edpm1 source-history.bundle (7d5f231...) from the separately hashed extended-DPM archive; fetch its HEAD into a new empty repository. Fetch refs/heads/research/mti-sharp-minimax from the prior incremental stage-history.bundle. Then fetch refs/heads/research/mti-dpm-target-qualification from this stage-history.bundle, check out its FETCH_HEAD, and run git fsck --full. No network is required. See HANDOFF.md for exact archive checksums, member paths and commands. Final publication/resource metadata is a later Git commit and is not claimed to be in this source snapshot.\n')
 files={str(p.relative_to(root)):dict(sha256=stream_sha(p),bytes=p.stat().st_size,mode=stat.S_IMODE(p.stat().st_mode)) for p in sorted(root.rglob('*')) if p.is_file()}
 manifest=dict(schema='mti-target-analytical/1',source_commit=commit,prerequisite_commit=BASE,files=files,raw_scientific_data_duplicated=False,copyrighted_literature_included=False)
 write_json(root/'manifest.json',manifest)
 dest=OUT/'mti-target-theory-engineering-v1-20261218.tar.gz';part=dest.with_suffix('.gz.part')
 if dest.exists() or part.exists():raise RuntimeError('never overwrite a delivery archive/partial attempt')
 with tarfile.open(part,'w:gz',compresslevel=6) as tar:
  for p in sorted(root.rglob('*')):
   if p.is_file():tar.add(p,arcname='mti-target-theory-engineering-v1/'+str(p.relative_to(root)),recursive=False)
 os.replace(part,dest)
 restored=OUT/'delivery-readback';restored.mkdir(exist_ok=False)
 prefix='mti-target-theory-engineering-v1/'
 with tarfile.open(dest,'r:gz') as tar:
  members=tar.getmembers();names=[m.name for m in members]
  if len(names)!=len(set(names)) or set(names)!={prefix+k for k in files}|{prefix+'manifest.json'}:raise RuntimeError('archive member mismatch')
  for entry in members:
   rel=entry.name[len(prefix):];path=Path(rel)
   if not entry.isfile() or path.is_absolute() or '..' in path.parts:raise RuntimeError('unsafe archive member')
   data=tar.extractfile(entry).read()
   if rel=='manifest.json':assert json.loads(data)==manifest
   else:
    import hashlib
    row=files[rel];assert len(data)==row['bytes'] and hashlib.sha256(data).hexdigest()==row['sha256'] and entry.mode==row['mode']
   p=restored/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data);p.chmod(entry.mode)
 for rel,row in files.items():
  p=restored/rel;assert stream_sha(p)==row['sha256'] and stat.S_IMODE(p.stat().st_mode)==row['mode']
 # Read only earlier bundles, already authenticated by prior archive hashes.
 old=WORK/'edpm1/source-history.bundle';previous=WORK/'minimax_followup_v1/delivery-readback/mti-sharp-minimax-v1/stage-history.bundle'
 # Prior archives were rehashed in preservation.py. Authenticate local bundle
 # copies against their immutable archive manifests before offline fetching.
 oldreceipt=ROOT/'research/bayesian_population/evidence/extended_dpm_v1/delivery/offline-history-restore.json'
 old_expected=json.loads(oldreceipt.read_text())['bundle_sha256']
 assert stream_sha(old)==old_expected
 previousman=previous.parent/'ARTIFACT-MANIFEST.json'
 with tarfile.open(WORK/'minimax_followup_v1/mti-sharp-minimax-v1-20261218.tar.gz','r:gz') as tar:
  archived=tar.extractfile('mti-sharp-minimax-v1/ARTIFACT-MANIFEST.json').read()
 assert previousman.read_bytes()==archived
 pm=json.loads(archived);assert stream_sha(previous)==pm['stage-history.bundle']['sha256']
 recovered=OUT/'offline-repository';recovered.mkdir(exist_ok=False);git('init','-q',cwd=recovered)
 git('fetch','-q',str(old),'HEAD:refs/heads/historical-base',cwd=recovered)
 git('fetch','-q',str(previous),'refs/heads/research/mti-sharp-minimax:refs/heads/minimax-base',cwd=recovered)
 git('fetch','-q',str(restored/'stage-history.bundle'),BRANCH+':refs/heads/recovered',cwd=recovered)
 git('checkout','-q','--detach','recovered',cwd=recovered)
 assert git('rev-parse','HEAD',cwd=recovered)==commit
 assert git('rev-parse','HEAD^{tree}',cwd=recovered)==git('rev-parse',commit+'^{tree}')
 fsck=git('fsck','--full',cwd=recovered);assert not git('status','--porcelain',cwd=recovered)
 for row in json.loads((OUT/'baseline.json').read_text())['files']:assert sha(recovered/row['path'])==row['sha256']
 receipt=dict(status='PASS',archive=str(dest),bytes=dest.stat().st_size,sha256=stream_sha(dest),payload_files=len(files),hash_and_mode_readback_passed=True,offline_history_recovery_passed=True,offline_protected562_bytes_passed=True,recovered_commit=commit,source_commit=commit,prerequisite_commit=BASE,source_tree=git('rev-parse',commit+'^{tree}'),old_bundle_sha256=stream_sha(old),previous_bundle_sha256=stream_sha(previous),new_bundle_sha256=stream_sha(restored/'stage-history.bundle'),fsck=fsck,raw_data_duplicated=False,literature_PDFs_included=False,scope='New theory/engineering source checkpoint plus evidence and thin history. Final archive/resource/publication metadata is committed later.')
 write_json(OUT/'delivery-receipt.json',receipt);print(json.dumps(receipt,indent=2),flush=True)
if __name__=='__main__':
 with accounting('archive-member-and-offline-recovery'):main()
