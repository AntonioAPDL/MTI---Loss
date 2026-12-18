"""Fail-closed stage artifacts and durable status; no submission capabilities."""
import json,os,time
from .common import OUT,ROOT,sha,write_json,ledger
STOCHASTIC={'prior_predictive_simulation','qualification','sbc','mechanism','pilot','confirmation'}
TAXONOMY=['NUMERICAL','TARGET/ALGORITHM','MIXING/PRECISION','MODEL ADEQUACY','DECISION','RESOURCE','INCONCLUSIVE']
class ScopeDenied(RuntimeError):pass

def require_phase(phase,required=()):
 if phase in STOCHASTIC:raise ScopeDenied('Author amendment01 prohibits stochastic qualification/scientific execution: '+phase)
 if phase not in {'theory','engineering','regression','build','delivery'}:raise ValueError('unknown phase')
 for path,expected in required:
  if sha(path)!=expected:raise RuntimeError('gate hash changed')
  r=json.loads(path.read_text())
  if r.get('status')!='PASS':raise RuntimeError('upstream gate absent or not PASS')
 return True

def status(phase='theory-and-engineering',complete=False):
 r=dict(phase=phase,complete=complete,last_heartbeat_UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),base='29e301acfde2ddd969160bc8d1953bdb275cada6',work=str(OUT),charged_CPU_hours=sum(x['CPU_seconds'] for x in ledger())/3600,engineering_cap_CPU_hours=2,approved_stochastic_CPU_hours=0,running_scientific_workers=0,queued_scientific_workers=0,submitted_job_ids=[],scientific_datasets=0,next_gate='Complete deterministic theory/engineering and integrity delivery',unrun={s:dict(status='NOT RUN',R=0,reason='author theory/engineering-only scope') for s in sorted(STOCHASTIC)},taxonomy=TAXONOMY)
 OUT.mkdir(parents=True,exist_ok=True);part=OUT/'STATUS.json.part';part.write_text(json.dumps(r,indent=2)+'\n');os.replace(part,OUT/'STATUS.json');return r
