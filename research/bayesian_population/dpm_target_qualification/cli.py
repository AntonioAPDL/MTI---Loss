"""Read-only stage status and explicit execution refusal for closed phases."""
import argparse,json
from .gates import status,require_phase,ScopeDenied
from .common import OUT
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['status','qualification','sbc','mechanism','pilot','confirmation']);a=p.parse_args()
 if a.command=='status':print((OUT/'STATUS.json').read_text() if (OUT/'STATUS.json').exists() else json.dumps(status(),indent=2))
 else:
  try:require_phase(a.command)
  except ScopeDenied as exc:p.exit(2,str(exc)+'\n')
