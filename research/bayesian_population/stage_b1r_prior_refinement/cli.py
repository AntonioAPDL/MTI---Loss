"""Explicit B.1R deterministic reanalysis surface; no posterior commands."""
import argparse
from .common import OUT,accounting,require_registration
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['audit','test','oracles','cheap','profile','solve','summarize','build','deliver','status'])
 a=p.parse_args()
 if a.command=='status':
  for f in ['INPUT_AUDIT.json','ORACLES.json','CHEAP_COMPLETE.json','PROFILE.json','SOLVE_COMPLETE.json']:
   print(f, 'PRESENT' if (OUT/f).exists() else 'NOT RUN')
  return
 require_registration()
 with accounting('B1R-'+a.command,reserve=a.command not in ['build','deliver']):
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
