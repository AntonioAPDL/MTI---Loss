"""Explicit B.1R deterministic reanalysis surface; no posterior commands."""
import argparse,json,time
from pathlib import Path
from .common import OUT,accounting,require_registration,sha,write
def completed(command):
 names=dict(audit='INPUT_AUDIT.json',oracles='ORACLES.json',cheap='CHEAP_COMPLETE.json',profile='PROFILE.json',solve='SOLVE_COMPLETE.json',summarize='SUMMARY.json')
 if command not in names or not (OUT/names[command]).exists():return False
 receipt=json.loads((OUT/names[command]).read_text())
 if command=='audit':
  from .audit import preservation
  from .bank_reader import Reader
  p=preservation();r=Reader()
  for row in r.rows:r.original(row['id'])
  write('audits/'+str(time.time_ns())+'.json',dict(status='PASS',preservation=p,actual_old_inputs_verified=6144))
 if command=='cheap':assert sha(Path(receipt['path'])/'records.jsonl')==receipt['records_sha256']
 if command=='summarize':
  for name,key in [('cheap-banks.json','cheap_banks_sha256'),('functional-banks.json','functional_banks_sha256'),('paired-populations.csv','paired_csv_sha256')]:
   assert sha(Path(receipt['path'])/name)==receipt[key]
 print(json.dumps(dict(status='ALREADY_COMPLETE_READBACK',phase=command,receipt=names[command],N_new_independent_populations=0)),flush=True)
 return True
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['audit','test','oracles','cheap','profile','solve','summarize','build','deliver','status'])
 a=p.parse_args()
 if a.command=='status':
  for f in ['INPUT_AUDIT.json','ORACLES.json','CHEAP_COMPLETE.json','PROFILE.json','SOLVE_COMPLETE.json']:
   print(f, 'PRESENT' if (OUT/f).exists() else 'NOT RUN')
  return
 require_registration()
 with accounting('B1R-'+a.command,reserve=a.command not in ['build','deliver']):
  if completed(a.command):return
  if a.command=='audit':
   from .audit import main as run
  elif a.command=='test':
   from .validation import main as run
  elif a.command=='oracles':
   from .moment_oracle import main as run
  elif a.command=='cheap':
   from .analysis import cheap as run
  elif a.command=='profile':
   from .study import profile as run
  elif a.command=='solve':
   from .study import main as run
  elif a.command=='summarize':
   from .summaries import main as run
  elif a.command=='build':
   from .report_builder import build as run
  else:
   from .delivery import main as run
  run()
if __name__=='__main__':main()
