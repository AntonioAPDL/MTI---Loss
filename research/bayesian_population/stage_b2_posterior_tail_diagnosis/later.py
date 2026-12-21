"""Explicit downstream stop records for the released unqualified B2a branch.

No scientific runner is constructed after a failed prerequisite. CRP/rank/DGP
helpers remain separately tested engineering, never a claim of executed SBC.
"""
import json
from .common import CONFIG,OUT,SOURCE,write,sha

def qualification():
 amendment=json.loads((SOURCE/'AMENDMENT_01.json').read_text());rows=[]
 for spec in amendment['engineering']+amendment['locked']:
  p=OUT/'fits'/spec['id']/'result.json'
  rows.append(dict(id=spec['id'],domain=spec['domain'],status=json.loads(p.read_text())['status'] if p.exists() else 'NOT RUN',path=str(p),sha256=sha(p) if p.exists() else None))
 return dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'UNRESOLVED',rows=rows,N_requested=8,N_attempted=sum(r['status']!='NOT RUN' for r in rows),N_qualified=sum(r['status']=='PASS' for r in rows))

def run(phase):
 q=qualification()
 if q['status']=='PASS':raise RuntimeError('This stop-branch release has no qualified downstream scientific runner; reassess the registered scope and use a separately validated production implementation')
 if phase=='SBC':
  ids=[dict(id='S-'+domain+'-'+str(i),domain=domain,status='NOT RUN',reason='G2 registered full target/domain gate UNRESOLVED') for domain in CONFIG['SBC']['domains'] for i in range(CONFIG['SBC']['replicates_per_domain'])]
  name='SBC_NOT_RUN.json'
 elif phase=='mechanisms':
  ids=[dict(id='M-'+domain+'-'+cell+'-'+str(i),domain=domain,cell=cell,replicate=i,status='NOT RUN',reason='G2/G3 prerequisites not passed') for domain in CONFIG['mechanisms']['domains'] for cell in CONFIG['mechanisms']['cells'] for i in range(CONFIG['mechanisms']['replicates_per_cell'])]
  name='MECHANISMS_NOT_RUN.json'
 else:raise ValueError('explicit downstream phase required')
 record=dict(status='NOT RUN',phase=phase,N_requested=len(ids),N_generated=0,N_fits=0,N_qualified=0,N_failed=0,N_unresolved=0,N_not_run=len(ids),rows=ids,
  dependency=q,no_posterior_performance_verdict=True,no_posthoc_domain_narrowing=True)
 if not (OUT/name).exists():write(name,record)
 print(json.dumps(dict(status='NOT RUN',phase=phase,reason='Registered G2 prerequisite not met',N_not_run=len(ids))),flush=True)
 return record
