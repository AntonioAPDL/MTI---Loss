"""Narrow paper exception; all old research/history checks remain read-only."""
import json,hashlib,stat,subprocess,time
from pathlib import Path
from .common import ROOT,OUT,accounting,write
ALLOW={'paper/'+s for s in ['manuscript.tex','abstract.tex','contact.tex','contact-inference.tex','discussion.tex','references.tex','supplement.tex','supp-contact.tex','supp-legacy.tex','supp-rank.tex']}
NEW={'paper/supp-minimax.tex','paper/supp-stability.tex'}
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 b=json.loads((OUT/'baseline.json').read_text());before={r['path']:r for r in b['files']};changed=[];protected=[]
 for name,r in before.items():
  p=ROOT/name;now=dict(sha256=sha(p),mode=stat.S_IMODE(p.stat().st_mode));different=now['sha256']!=r['sha256'] or now['mode']!=r['mode']
  if name not in ALLOW:assert not different,'off-scope file changed: '+name;protected.append(name)
  if different:changed.append(dict(path=name,before=r,after=now,intentional=True))
  # The original checkout is deliberately preserved, including the old paper.
  old=Path(b['original_checkout'])/name;assert sha(old)==r['sha256'] and stat.S_IMODE(old.stat().st_mode)==r['mode'],name
 paths=subprocess.check_output(['git','diff','--name-only',b['commit']],cwd=ROOT,text=True).splitlines()+subprocess.check_output(['git','ls-files','--others','--exclude-standard'],cwd=ROOT,text=True).splitlines()
 assert all(p in ALLOW or p in NEW or p.startswith('research/manuscript_stage_a/') for p in paths),paths
 frozen=subprocess.check_output(['sha256sum','-c','frozen.sha'],cwd=ROOT/'run16',text=True)
 companions=[]
 for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
  p=Path(b['original_checkout']).parent/name;head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=p,text=True).strip();status=subprocess.check_output(['git','status','--porcelain'],cwd=p,text=True);assert head==expected and not status.strip();companions.append(dict(name=name,head=head,clean=True))
 receipt=ROOT/'research/bayesian_population/evidence/dpm_target_qualification_v1'
 inherited=json.loads((receipt/'preservation.json').read_text());work=OUT.parent
 idx=work/'dpm_target_qualification_v1/historical-manifest-index.json';assert sha(idx)==inherited['historical_manifest_index_sha256']
 index=json.loads(idx.read_text());old=work/'edpm1'
 for rel,expected in index:assert sha(old/rel/'manifest.json')==expected,rel
 assert sha(old/'release-checks.json')==inherited['old_release_sha256']
 archives=[]
 prior=json.loads((receipt/'prior-archive-check.json').read_text())['archives']+[json.loads((receipt/'delivery-receipt.json').read_text())]
 for r in prior:
  p=Path(r.get('path',r.get('archive')));digest=sha(p);assert digest==r['sha256'];archives.append(dict(path=str(p),bytes=p.stat().st_size,sha256=digest,rehashed_this_task=True))
 result=dict(status='PASS',baseline_commit=b['commit'],baseline_tracked_files=len(before),allowlisted_existing_paths=sorted(ALLOW),new_paper_paths=sorted(NEW),changed=changed,unchanged_off_scope_paths=len(protected),off_scope_bytes_modes_passed=True,original_checkout_640_bytes_modes_unchanged=True,Stage16_checksum_passed=True,Stage16_log=frozen,companions=companions,indexed_historical_manifests_rehashed=len(index),historical_index_sha256=sha(idx),archives=archives,inherited_not_rerun='210,834 raw payload hashes and archive member-by-member/mode recovery from prior verified checkpoint; current archive bytes, 62,920 manifest bytes and tracked protected assets independently rehashed',no_scientific_generation=True)
 write(OUT/('preservation-'+str(time.time_ns())+'.json'),result);print(json.dumps(dict(protected=len(protected),intentional_changed=len(changed),manifests=len(index),archives=len(archives))),flush=True)
if __name__=='__main__':
 with accounting('preservation-and-archive-rehash'):main()
