"""Compile only new B.1 proof/report in fresh scratch, preserving old PDFs."""
import os,json,time,shutil,subprocess
from .common import OUT,SOURCE,write,sha

def main():
 attempt=OUT/'builds'/str(time.time_ns());attempt.mkdir(parents=True)
 shutil.copyfile(SOURCE/'PRIOR_THEORY.tex',attempt/'PRIOR_THEORY.tex')
 shutil.copyfile(SOURCE/'docs/PRIOR_REPORT.tex',attempt/'PRIOR_REPORT.tex')
 shutil.copytree(SOURCE/'docs/figures',attempt/'figures')
 env=dict(os.environ,SOURCE_DATE_EPOCH='1797595200',FORCE_SOURCE_DATE='1')
 docs=[]
 for name in ['PRIOR_THEORY','PRIOR_REPORT']:
  with (attempt/(name+'-build.log')).open('x') as f:
   for _ in range(3):subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',name+'.tex'],cwd=attempt,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=120,check=True)
  log=(attempt/(name+'.log')).read_text()
  warnings=[line for line in log.splitlines() if any(x in line for x in ['undefined','multiply defined','Overfull','Rerun to get'])]
  docs.append(dict(name=name,pdf=str(attempt/(name+'.pdf')),sha256=sha(attempt/(name+'.pdf')),source_sha256=sha(attempt/(name+'.tex')),bytes=(attempt/(name+'.pdf')).stat().st_size,pdfinfo=subprocess.check_output(['pdfinfo',str(attempt/(name+'.pdf'))],text=True),log_review_required=warnings))
 write(attempt/'receipt.json',dict(status='BUILT_PENDING_LOG_AND_ALL_PAGE_VISUAL_REVIEW',documents=docs,SOURCE_DATE_EPOCH=env['SOURCE_DATE_EPOCH'],FORCE_SOURCE_DATE='1',source_files={str(p.relative_to(SOURCE)):sha(p) for p in [SOURCE/'PRIOR_THEORY.tex',SOURCE/'docs/PRIOR_REPORT.tex',*sorted((SOURCE/'docs/figures').glob('*.pdf'))]}))
 print(attempt,flush=True)
