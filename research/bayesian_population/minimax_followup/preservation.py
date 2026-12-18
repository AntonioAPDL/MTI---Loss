"""Read-only complete previous-seal check with deduplicated file hashing."""
import os,json,time,stat,subprocess,bisect,hashlib
from concurrent.futures import ThreadPoolExecutor
from .common import OUT,OLD,ROOT,accounting,write_json,sha

def main():
 baseline=json.loads((OUT/'baseline.json').read_text());bad=[]
 for r in baseline['files']:
  p=ROOT/r['path']
  if not p.is_file() or sha(p)!=r['sha256'] or stat.S_IMODE(p.stat().st_mode)!=r['mode']:bad.append(r['path'])
 assert not bad,bad
 frozen=subprocess.run(['sha256sum','-c','frozen.sha'],cwd=ROOT/'run16',capture_output=True,text=True,check=True)
 companions=[]
 for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
  p=ROOT.parent/name;head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=p,text=True).strip();status=subprocess.check_output(['git','status','--porcelain'],cwd=p,text=True)
  assert head==expected and not status.strip();companions.append(dict(repository=name,head=head,clean=True))
 old=json.loads((OLD/'release-checks.json').read_text());paths=old['manifest_directories'];expected={};errors=[]
 actual=sorted(str(p.relative_to(OLD)) for p in OLD.rglob('*') if p.is_file() and p.name!='manifest.json')
 for i,rel in enumerate(paths):
  d=OLD/rel;m=json.loads((d/'manifest.json').read_text());prefix=rel+'/'
  targets={prefix+k for k in m['files']}
  start=bisect.bisect_left(actual,prefix);stop=bisect.bisect_left(actual,prefix+'\uffff')
  if set(actual[start:stop])!=targets:errors.append(dict(directory=rel,error='membership changed'))
  for k,v in m['files'].items():
   key=prefix+k
   if key in expected and expected[key]!=v:raise RuntimeError('conflicting original seals: '+key)
   expected[key]=v
  if i%10000==0:print('manifest index',i,flush=True)
 assert not errors,errors
 def check(kv):
  k,v=kv;return k if sha(OLD/k)!=v else None
 with ThreadPoolExecutor(max_workers=8) as pool:bad=[x for x in pool.map(check,expected.items()) if x]
 assert not bad,bad
 manifests=[(rel,sha(OLD/rel/'manifest.json')) for rel in paths]
 write_json(OUT/'historical-manifest-index.json',manifests)
 rec=dict(passed=True,protected_tracked_bytes_and_modes=len(baseline['files']),protected_failures=[],Stage16_passed=True,Stage16_log=frozen.stdout,companions=companions,historical_completed_manifests=len(paths),unique_historical_payload_files=len(expected),historical_payload_errors=[],historical_manifest_index_sha256=sha(OUT/'historical-manifest-index.json'),old_release_sha256=sha(OLD/'release-checks.json'),source_sha256=sha(__file__))
 write_json(OUT/'preservation.json',rec);print(json.dumps(rec,indent=2),flush=True)
if __name__=='__main__':
 with accounting('complete-preservation-'+str(time.time_ns())):main()
