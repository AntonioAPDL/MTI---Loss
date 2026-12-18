"""Build new proof and private copies of the two protected documents."""
import shutil,subprocess,time
from pathlib import Path
from .common import OUT,ROOT,accounting,write_json,sha
if __name__=='__main__':
 with accounting('document-build'):
  out=OUT/'builds'/str(time.time_ns());out.mkdir(parents=True)
  paper=out/'paper';shutil.copytree(ROOT/'paper',paper)
  with (out/'paper.log').open('x') as f:subprocess.run(['bash','build.sh'],cwd=paper,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=300)
  src=Path(__file__).parent/'THEORY.tex';theory=out/'theory';theory.mkdir()
  for i in range(3):
   with (theory/f'pass{i}.log').open('x') as f:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory='+str(theory),str(src)],cwd=src.parent,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=120)
  shutil.copyfile(theory/'THEORY.pdf',src.with_suffix('.pdf'))
  rows=[]
  for p in [theory/'THEORY.pdf',paper/'MTI_Manuscript.pdf',paper/'MTI_Supplement.pdf']:
   info=subprocess.check_output(['pdfinfo',str(p)],text=True);rows.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p),pdfinfo=info))
  write_json(out/'receipt.json',dict(status='PASS',documents=rows));print(out,flush=True)
