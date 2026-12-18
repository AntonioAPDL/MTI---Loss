"""Canonical manuscript/supplement build in a clean private copy."""
import json,subprocess,shutil,time,os,hashlib
from .common import OUT,ROOT,accounting,write
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 attempt=OUT/'builds'/str(time.time_ns());attempt.mkdir(parents=True)
 paper=attempt/'paper';shutil.copytree(ROOT/'paper',paper)
 env=dict(os.environ,SOURCE_DATE_EPOCH='1797595200',FORCE_SOURCE_DATE='1')
 with (attempt/'canonical-build.log').open('x') as f:subprocess.run(['bash','build.sh'],cwd=paper,env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=300)
 documents=[]
 for name in ['MTI_Manuscript','MTI_Supplement']:
  log=(paper/(name+'.log')).read_text()
  fatal=[s for s in log.splitlines() if any(x in s for x in ['undefined','multiply defined','Rerun to get','Overfull'])]
  documents.append(dict(name=name,pdf=str(paper/(name+'.pdf')),bytes=(paper/(name+'.pdf')).stat().st_size,sha256=sha(paper/(name+'.pdf')),log_review_required=fatal,pdfinfo=subprocess.check_output(['pdfinfo',str(paper/(name+'.pdf'))],text=True)))
 write(attempt/'receipt.json',dict(status='BUILT_PENDING_VISUAL_AND_LOG_REVIEW',documents=documents,source_files={str(p.relative_to(ROOT/'paper')):sha(p) for p in sorted((ROOT/'paper').rglob('*')) if p.is_file()},SOURCE_DATE_EPOCH=env['SOURCE_DATE_EPOCH'],FORCE_SOURCE_DATE='1'));print(attempt,flush=True)
if __name__=='__main__':
 with accounting('canonical-document-build'):main()
