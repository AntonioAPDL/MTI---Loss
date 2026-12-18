"""Bounded resumable eight-process reader; no simulation workers."""
import os,json,subprocess,sys,resource,threading
from concurrent.futures import ThreadPoolExecutor
from .common import OUT,OLD,ledger,write_json,verify,charge
def completed(dest):
 if not (dest/'manifest.json').exists():return False
 verify(dest);return True
def charge_unrecorded_failure(key,before,returncode,cap=600):
 # A killed child cannot reach accounting.finally. Charge its whole reserved
 # cap unless the child has already recorded this attempt (never double count).
 after=ledger()
 if returncode and not any(r['key'] not in before and r['key'].startswith('retrospective-v1-'+key+'-') for r in after):
  charge('reader-unrecorded-failure-'+key+'-'+str(len(after)),cap,returncode=returncode,conservative_hard_cap=True)
def main():
 rows=json.loads((OLD/'scientific/completed-registration.json').read_text())
 cores=sorted(os.sched_getaffinity(0))[:8];lock=threading.Lock();active=[0]
 def slot(i):
  for r in rows[i::len(cores)]:
   key=r['case'];dest=OUT/'retrospective'/key
   if completed(dest):continue
   with lock:
    used=sum(a['CPU_seconds'] for a in ledger())
    if used+active[0]+600+1800>32*3600:raise RuntimeError('stage budget reservation would fail')
    active[0]+=600
   before={a['key'] for a in ledger()}
   log=OUT/('reader-'+key+'-attempt'+str(len(list(OUT.glob('reader-'+key+'*.log'))))+'.log')
   try:
    with log.open('x') as f:
     p=subprocess.run([sys.executable,'-m','research.bayesian_population.minimax_followup.retrospective','--case',key,'--cpu',str(cores[i])],stdout=f,stderr=subprocess.STDOUT,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_CPU,(600,601)))
    charge_unrecorded_failure(key,before,p.returncode)
    if p.returncode:raise RuntimeError('reader failed, preserve log: '+str(log))
   finally:
    with lock:active[0]-=600
 with ThreadPoolExecutor(max_workers=len(cores)) as pool:list(pool.map(slot,range(len(cores))))
 write_json(OUT/'retrospective-complete.json',dict(cases=len(rows),workers=len(cores),read_only=True))
if __name__=='__main__':main()
