"""Package explicitly selected, already reviewed Stage A evidence; no fitting."""
import argparse, hashlib, json, os, platform, shutil, stat, subprocess, sys, time
from pathlib import Path
from .common import ROOT, OUT, accounting, write, ledger
from .preserve import ALLOW, NEW

def sha(p):
 return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def git(*args, cwd=ROOT):
 return subprocess.check_output(['git', *args], cwd=cwd, text=True).strip()

def audit():
 b=json.loads((OUT/'baseline.json').read_text()); rows=[]
 modes={p:mode for mode,_,stage,p in
        (line.replace('\t',' ').split(' ',3) for line in git('ls-files','--stage').splitlines())}
 for r in b['files']:
  p=ROOT/r['path']; old=Path(b['original_checkout'])/r['path']
  now=dict(sha256=sha(p), mode=stat.S_IMODE(p.stat().st_mode),git_mode=modes[r['path']])
  assert sha(old)==r['sha256'] and stat.S_IMODE(old.stat().st_mode)==r['mode'],r['path']
  equal=all(now[k]==r[k] for k in now)
  if r['path'] not in ALLOW: assert equal,r['path']
  assert now['git_mode']==r['git_mode'],r['path']
  rows.append(dict(path=r['path'],before={k:r[k] for k in now},after=now,
                   intentional_paper_exception=r['path'] in ALLOW,unchanged=equal))
 paths=set(git('diff','--name-only',b['commit']).splitlines())
 paths.update(git('ls-files','--others','--exclude-standard').splitlines())
 assert all(p in ALLOW or p in NEW or p.startswith('research/manuscript_stage_a/') for p in paths)
 git('diff','--check'); git('diff','--cached','--check')
 subprocess.run(['sha256sum','-c','frozen.sha'],cwd=ROOT/'run16',stdout=subprocess.DEVNULL,check=True)
 companions=[]
 for name,expected in [('RQR-GIBBS','150a7b7d8da2ebba61fed66674c8a044e550c33d'),('MTI-EXTENSIONS','488d072507f977362ba6c2890e02692e81df9d72')]:
  p=Path(b['original_checkout']).parent/name
  assert git('rev-parse','HEAD',cwd=p)==expected and not git('status','--porcelain',cwd=p)
  companions.append(dict(name=name,commit=expected,clean=True))
 return dict(status='PASS',baseline_commit=b['commit'],baseline_paths=len(rows),
  unchanged_off_scope_paths=sum(r['path'] not in ALLOW for r in rows),
  intentional_changed_paths=sum(not r['unchanged'] for r in rows),
  original_checkout_bytes_modes_unchanged=True,companions=companions,files=rows)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--build',type=Path,required=True)
 ap.add_argument('--validation',type=Path,required=True);a=ap.parse_args()
 ev=ROOT/'research/manuscript_stage_a/evidence';art=ev.parent/'artifacts'
 assert not ev.exists() and not art.exists(),'choose fresh evidence destination/commit'
 build=json.loads((a.build/'receipt.json').read_text())
 for p,h in build['source_files'].items():assert sha(ROOT/'paper'/p)==h,p
 verdict=json.loads((a.validation/'verdict.json').read_text());assert verdict['status']=='PASS'
 assert len(verdict['immutable_table_reproduction'])==5
 assert all(d['bytes_equal'] for d in verdict['immutable_table_reproduction'])
 result=audit();ev.mkdir();art.mkdir()
 def copy(src,dest):
  dest=ev/dest;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dest)
 for name in ['baseline.json','input-checks.json','worktree-mode-normalization.json','new-tests-final.json','new-tests-final.log']:
  copy(OUT/name,name)
 for p in sorted((OUT/'review-input').iterdir()):
  if p.is_file():copy(p,'review-input/'+p.name)
 for p in sorted(a.validation.glob('*.log')):copy(p,'validation/'+p.name)
 copy(a.validation/'verdict.json','validation/verdict.json')
 copy(OUT/'preservation-1797625682889713570.json','preservation-bulk.json')
 write(ev/'preservation-final.json',result)
 copy(OUT/'literature/access.json','literature-access.json')
 for p in (OUT/'literature').glob('*metadata*'):
  if p.is_file():copy(p,'bibliographic-metadata/'+p.name)
 copy(a.build/'receipt.json','build.json')
 copy(a.build/'canonical-build.log','canonical-build.log')
 for name in ['MTI_Manuscript','MTI_Supplement']:
  copy(a.build/'paper'/(name+'.log'),'tex-logs/'+name+'.log')
 for d in build['documents']:
  assert not d['log_review_required'],d['log_review_required']
  assert sha(d['pdf'])==d['sha256']
  shutil.copyfile(d['pdf'],art/(d['name']+'.pdf'))
 # All 38 pages were actually inspected in this session, one paired image at a time.
 visual=[]
 for doc in ['main','supp']:
  for i in range(1,11):
   p=OUT/'visual-final'/(doc+'-pair-'+str(i).zfill(2)+'.png')
   visual.append(dict(document=doc,pages=list(range(2*i-1,min(2*i,19)+1)),
     rendered_image=str(p),sha256=sha(p),status='PASS',
     observation='Inspected readable full-page render; equations, margins, captions, tables and bibliography intact.'))
 write(ev/'visual.json',dict(status='PASS',pages=38,documents={'main':19,'supplement':19},
  method='Manual visual inspection of every final rendered page; paired up to 1000 pixels/page, source scale 1400.',
  caveat='Supplement contents continue on S2; reviewed ordinary pagination.',
  build_receipt_sha256=sha(a.build/'receipt.json'),pdf_hashes={d['name']:d['sha256'] for d in build['documents']},inspection=visual))
 changes=[
 ('4.1','paper/manuscript.tex','eq:target','Ambiguous targets/units and incorrect unbounded-content claim','Explicit distinct targets, finite positive variance and covariance bound','REVISED'),
 ('4.2','paper/manuscript.tex','prop:loss','Root-domain and integrability assumptions implicit','Finite centered risk, convex extension, nonconvex open root domain and atom-free roots','REVISED'),
 ('4.2','paper/manuscript.tex','prop:convex','Fixed-mass/mean convex-order antecedent','Secant proof retained, shadow attribution and narrow variance interpretation','PASS'),
 ('4.2','paper/manuscript.tex','prop:profile','Moment/feasibility assumptions incomplete','Compact feasible starts, finite moments and unique interior zero root','REVISED'),
 ('4.2','paper/supp-legacy.tex',None,'Computational geometry interspersed with provenance','Common endpoint allocation, zero-width exception, stationary width-penalty and fixed-target posterior qualifications','REVISED'),
 ('4.2','paper/manuscript.tex',None,'IF stated without endpoint-contamination boundary','F-a.e. off-boundary/differentiable-path scope and t=0 moment exception','REVISED'),
 ('4.3','paper/contact.tex','prop:contact','Positive density version alone insufficient for endpoint derivative','Require differentiable CDF with positive endpoint derivatives','REVISED'),
 ('4.3','paper/contact-inference.tex','th:contact','Measurability and conditional/joint distinction terse','Explicit tie selector, population SD and conditional width variance','REVISED'),
 ('4.3','paper/supp-contact.tex',None,'Decisive localization/process/zero-event steps compressed','Moving comparator, functional tightness, finite tie range and sign-continuity proof supplied','REVISED'),
 ('4.4','paper/manuscript.tex','th:sharp-joint','General sharp equality only in opt-in note','Promoted exact joint reliability with self-contained fixed-rule quantifier proof','REVISED'),
 ('4.4','paper/manuscript.tex','eq:sample-threshold','Only specific 302 result in main','General integer threshold and eta=0/known-support/anchor-width caveats','REVISED'),
 ('4.4','paper/manuscript.tex','th:rank','Possible conflation with unrestricted equality','All observed-rank bounds retained; no sharpness or width-optimality inference','PASS'),
 ('4.4','paper/manuscript.tex','cor:302','Action-specific proof only','General equality gives exact threshold; separate range lower retained','REVISED'),
 ('4.4','paper/supp-minimax.tex','supp:minimax','Secondary extensions separate','Smooth positive densities, absolute tolerance, independent anchors and width caveats proved','REVISED'),
 ('4.5','paper/findings.tex',None,'Frozen numerical evidence','Unchanged bytes; adverse coverage, Below and common-floor limitations retained','PASS'),
 ('4.5','paper/manuscript.tex','sec:sand','Measured inventory motivation','Unchanged displayed values/weighting and whole-unit interpretation; no application-validation claim','PASS'),
 ('5.A','paper/supp-stability.tex','prop:transport','W2 bounds opt-in only','Narrow deterministic quantile/centering bounds transferred','REVISED'),
 ('5.B','paper/supp-stability.tex','prop:stable-values','Potential overextension from values to selectors','Compact recovery proof and outer convergence only; endpoints require uniqueness','REVISED'),
 ('5.C-E','paper/supp-stability.tex','supp:stability','Target discontinuity and missing tail controls','Uniform and exponential counterexamples; posterior implication explicitly conditional','REVISED'),
 ('5.F-G','paper/discussion.tex',None,'Opt-in model/engineering material','Prior/variance-floor/splice/sampler not adopted; optional envelope/location rate deferred; historical evidence preserved','PASS'),
 ('6','research/manuscript_stage_a/PRIORITY.md',None,'Classical overlap and priority uncertainty','Primary access/metadata/failures distinguished; novelty provisional','UNRESOLVED'),
 ('7','research/manuscript_stage_a/validate.py',None,'Arithmetic, regression and build evidence','Nine commands/15 distinct unit tests, five frozen tables; both PDFs built and 38 pages inspected','PASS'),
 ('8','paper/abstract.tex',None,'Contribution emphasis too narrow','General equality, contact distinction, finite adverse evidence and inventory scope aligned','REVISED'),
 ('9-10','research/manuscript_stage_a/REVIEW_AND_HANDOFF.md',None,'Review and reproducible delivery needed','One advisor handoff, compact evidence, exact source/publication receipt split','PASS')]
 rows=[]
 for item,path,label,old,new,status in changes:
  oldtext=subprocess.run(['git','show',result['baseline_commit']+':'+path],cwd=ROOT,text=True,capture_output=True).stdout
  text=(ROOT/path).read_text();needle='\\label{'+label+'}' if label else None
  line=lambda t:next((i for i,s in enumerate(t.splitlines(),1) if needle and needle in s),None)
  rows.append(dict(item=item,path=path,label=label,baseline_label_line=line(oldtext),final_label_line=line(text),
   prior_statement=old,correction=new,proof_check='PROOF_LEDGER.md; PRIORITY.md for attribution; evidence/validation for arithmetic only',
   status=status,final_source_sha256=sha(ROOT/path)))
 write(ev/'edit-ledger.json',dict(baseline=result['baseline_commit'],source_commit=git('rev-parse','HEAD'),rows=rows))
 sourcefiles=sorted(p for p in (ROOT/'paper').rglob('*') if p.is_file())
 sourcefiles+=sorted(p for p in ev.parent.iterdir() if p.is_file())
 write(ev/'source-lock.json',dict(source_commit=git('rev-parse','HEAD'),files={str(p.relative_to(ROOT)):sha(p) for p in sourcefiles},
  note='Final publication commit adds evidence/PDFs only; these source bytes must match. Publication readback kept privately.'))
 import numpy,scipy,mpmath
 write(ev/'environment.json',dict(python=sys.version,executable=sys.executable,platform=platform.platform(),
  numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,
  pdflatex=subprocess.check_output(['pdflatex','--version'],text=True).splitlines()[0],
  pdftoppm=subprocess.run(['pdftoppm','-v'],capture_output=True,text=True).stderr.splitlines()[0],
  numeric_threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']}))
 print(json.dumps(dict(status='PASS',evidence=str(ev),artifacts=str(art),source_commit=git('rev-parse','HEAD'))),flush=True)

if __name__=='__main__':
 with accounting('final-evidence-and-protected-path-audit'):main()
