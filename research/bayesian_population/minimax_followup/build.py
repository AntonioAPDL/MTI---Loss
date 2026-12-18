"""Build protected documents in a fresh scratch copy, plus separate theory."""
import shutil,subprocess,time,json,resource,sys
from .common import ROOT,OUT,accounting,write_json,sha
if __name__=='__main__':
 with accounting('document-build-'+str(time.time_ns())):
  paper=OUT/'paper-build'
  if '--theory-only' not in sys.argv:shutil.copytree(ROOT/'paper',paper)
  with (OUT/('paper-build-check-'+str(time.time_ns())+'.log')).open('x') as log:subprocess.run(['bash','build.sh'],cwd=paper,stdout=log,stderr=subprocess.STDOUT,check=True,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_CPU,(300,301)))
  theory=OUT/('theory-build-'+str(time.time_ns()));theory.mkdir()
  source=ROOT/'research/bayesian_population/minimax_followup/doc/sharp-reliability.tex'
  for i in range(3):
   with (theory/f'pass{i}.log').open('x') as log:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory='+str(theory),str(source)],cwd=source.parent,stdout=log,stderr=subprocess.STDOUT,check=True)
  dest=source.with_suffix('.pdf');shutil.copyfile(theory/dest.name,dest)
  rows=[]
  for p in [paper/'MTI_Manuscript.pdf',paper/'MTI_Supplement.pdf',dest]:
   info=subprocess.run(['pdfinfo',str(p)],capture_output=True,text=True,check=True).stdout
   rows.append(dict(path=str(p),sha256=sha(p),pdfinfo=info))
  write_json(OUT/('document-build-'+str(time.time_ns())+'.json'),rows)
