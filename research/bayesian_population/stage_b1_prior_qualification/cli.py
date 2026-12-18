"""Explicit prior-only command surface. No posterior/SBC/scientific fit launch."""
import argparse,json
from .common import OUT,ScopeDenied,accounting

def main(argv=None):
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('command',choices=['status','validate','deterministic','timing-pilot','prior-banks','summarize','build'])
 a=p.parse_args(argv)
 if a.command=='status':
  x=OUT/'STATUS.json';print(x.read_text() if x.exists() else json.dumps(dict(phase='engineering',N_prior=0,N_scientific_R=0,workers_launched=0)));return
 if a.command=='validate':
  from .validate import main as run
 elif a.command in ['timing-pilot','prior-banks']:
  from .study import pilot,banks
  run=pilot if a.command=='timing-pilot' else banks
 elif a.command=='deterministic':
  from .engineering import main as run
 elif a.command=='summarize':
  from .analysis import main as run
 else:
  from .build import main as run
 with accounting('B1-'+a.command):run()

if __name__=='__main__':main()
