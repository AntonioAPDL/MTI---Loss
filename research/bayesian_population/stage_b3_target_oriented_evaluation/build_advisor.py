import json,os,subprocess,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import SOURCE,accounting,write,sha,git
def main():
 with accounting('B3-advisor-reproducible-build'):
  source=SOURCE/'docs/B3_ADVISOR_REPORT.tex';assert not git('status','--porcelain');dest=OUT/'builds'/str(time.time_ns());dest.mkdir(parents=True);env=dict(os.environ,SOURCE_DATE_EPOCH='1797830107',FORCE_SOURCE_DATE='1')
  for i in range(3):
   with (dest/('pass-'+str(i)+'.log')).open('x') as f:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory',str(dest),source.name],cwd=source.parent,env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=120)
  log=(dest/'B3_ADVISOR_REPORT.log').read_text();warnings=[line for line in log.splitlines() if any(key in line for key in ['Overfull','Underfull','LaTeX Warning','Package hyperref Warning','undefined'])];pdf=dest/'B3_ADVISOR_REPORT.pdf';info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);pages=int(next(line.split(':')[1] for line in info.splitlines() if line.startswith('Pages:')))
  r=dict(status='BUILT_PENDING_VISUAL_REVIEW',source_commit=git('rev-parse','HEAD'),source_TeX_SHA256=sha(source),PDF=str(pdf),PDF_SHA256=sha(pdf),pages=pages,warnings=warnings,SOURCE_DATE_EPOCH=1797830107,path_independent_trailer_ID=True,figures={p.name:sha(p) for p in (source.parent/'figures').glob('*.pdf')});write(dest/'receipt.json',r);write('BUILD-'+dest.name+'.json',dict(path=str(dest),receipt_SHA256=sha(dest/'receipt.json')));print(json.dumps(dict(path=str(dest),**r)),flush=True)

if __name__=='__main__':main()
