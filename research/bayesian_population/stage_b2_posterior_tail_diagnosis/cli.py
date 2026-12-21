"""Explicit B2 phases; later phases fail closed on unqualified prerequisites."""
import argparse,json,platform,resource,subprocess,sys,time,unittest,io,os
from pathlib import Path
import numpy as np
from .common import OUT,SOURCE,CONFIG,accounting,write,git,sha,ledger,preservation

def tests():
 from . import tests as module
 dest=OUT/'tests'/str(time.time_ns());dest.mkdir(parents=True)
 stream=io.StringIO();suite=unittest.defaultTestLoader.loadTestsFromModule(module);result=unittest.TextTestRunner(stream=stream,verbosity=2).run(suite)
 (dest/'tests.log').write_text(stream.getvalue());verdict=dict(status='PASS' if result.wasSuccessful() else 'FAIL',tests_run=result.testsRun,failures=len(result.failures),errors=len(result.errors),skipped=len(result.skipped),source_commit=git('rev-parse','HEAD'),sources={p.name:sha(p) for p in SOURCE.glob('*.py')},log_sha256=sha(dest/'tests.log'))
 write(dest/'verdict.json',verdict);print(json.dumps(dict(path=str(dest),**verdict)),flush=True)
 if not result.wasSuccessful():raise RuntimeError('deterministic/engineering software checks failed; see retained log')
 gate=dict(status='PASS',verdict=str(dest/'verdict.json'),verdict_SHA256=sha(dest/'verdict.json'),source_commit=git('rev-parse','HEAD'),scope='Independent deterministic checks and bounded fixed-seed software fixtures; no MCMC convergence claim')
 name='G1_AMENDMENT_01.json' if (SOURCE/'AMENDMENT_01.json').exists() else 'G1.json'
 write(dest/'G1.json',gate)
 if not (OUT/name).exists():write(name,gate)

def profile():
 from .posterior import Sampler
 from .functionals import evaluate
 from .fixtures import fixture,coordinates
 rows=[]
 for spec in CONFIG['profile']:
  s=Sampler(fixture(spec),spec['domain'],CONFIG['seeds']['master']+110,0);threshold,action=coordinates(spec['domain']);start=time.process_time()
  for i in range(spec['sweeps']):s.step();evaluate(s,447+int(spec['domain']=='positive'),threshold,action)
  cpu=time.process_time()-start;rows.append(dict(id=spec['id'],domain=spec['domain'],N=spec['n'],sweeps=spec['sweeps'],CPU_seconds=cpu,CPU_per_sweep_and_draw=cpu/spec['sweeps']))
 write('PROFILE.json',dict(source_commit=git('rev-parse','HEAD'),rows=rows,projection_full_four_chain_n50_CPU_seconds=max(r['CPU_per_sweep_and_draw'] for r in rows)*4*(512+6144),scope='Actual collapsed sweep + occupied/residual/RB fixed-action output; diagnostics add separately. Not a qualified fit.'))
 print(json.dumps(rows),flush=True)

def audit():
 import scipy,mpmath
 p=preservation();refs=git('ls-remote','--heads','origin','main','research/mti-stage-b1r-prior-refinement')
 write('G0.json',dict(status='PASS',preservation=p,registration_commit=git('rev-parse','3195ad6'),config_sha256=sha(SOURCE/'config.json'),base=CONFIG['base'],remote_refs=refs,host=platform.node(),Python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,mpmath=mpmath.__version__,interpreter=sys.executable,
  site='Standalone Stat servers per /etc/motd; no scheduler detected; local bounded execution under fresh explicit author authorization',workers_limit=4,other_jobs_untouched=True,CPU_seconds_authorized=57600))
 print(json.dumps(p),flush=True)

def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['audit','test','profile','engineering','qualification','SBC','mechanisms','status']);a=p.parse_args()
 if a.command=='status':
  for name in ['G0','G1_AMENDMENT_01','PROFILE','engineering-r1','qualification-r1','G2','SBC_NOT_RUN','MECHANISMS_NOT_RUN','FINAL_TESTS']:
   q=OUT/(name+'.json');print(name,json.loads(q.read_text()).get('status','COMPLETE') if q.exists() else 'NOT RUN')
  from .later import qualification
  print('Full G2',qualification());print('Charged CPU hours',sum(r['CPU_seconds'] for r in ledger())/3600);return
 with accounting('B2-'+a.command):
  if a.command=='audit':audit()
  elif a.command=='test':tests()
  elif a.command=='profile':
   assert json.loads((OUT/'G1.json').read_text())['status']=='PASS';profile()
  elif a.command in ['engineering','qualification']:
   amendment=SOURCE/'AMENDMENT_01.json';active=json.loads(amendment.read_text()) if amendment.exists() else CONFIG
   assert json.loads((OUT/('G1_AMENDMENT_01.json' if amendment.exists() else 'G1.json')).read_text())['status']=='PASS' and (OUT/'PROFILE.json').exists()
   from .study import run_jobs
   specs=active['engineering' if a.command=='engineering' else 'locked'];run_jobs(specs,a.command+('-r1' if amendment.exists() else ''),cap=600 if a.command=='engineering' else 1200)
  else:
   from .later import run
   run(a.command)
if __name__=='__main__':main()
