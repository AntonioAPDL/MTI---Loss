"""Four-chain bounded fits; atomic deterministic chunks and separate job ledgers."""
import argparse,io,json,math,os,resource,signal,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from .common import OUT,ROOT,SOURCE,configuration,guards,read,write,install,sha,git,sources,ledger,accounting,charge
from .emissions import emit
from .diagnostics import diagnostics,summary
from ..stage_b2_posterior_tail_diagnosis.posterior import Sampler
from ..stage_b2_posterior_tail_diagnosis.study import identity_seed

def validate_spec(spec):
 forbidden=['truth','true_labels','true_weights','true_parameters','true_population','labels']
 if any(k in spec for k in forbidden):raise ValueError('ordinary fitter receives data only; no truth metadata')
 if 'oracle_labels' in spec and not(spec.get('oracle') is True and spec.get('phase')=='mechanism'):raise ValueError('explicit mechanism oracle role required')
 if spec['phase'] not in ['T','qualification','SBC','mechanism']:raise ValueError('registered phase')
 if spec['domain'] not in ['real','positive'] or len(spec['data'])!=spec['n']:raise ValueError('data/domain mismatch')
def pack_chunk(folder,arrays,state):
 end=state['iteration'];p=folder/('chunk-'+str(end)+'.npz');a={k:np.asarray(v) for k,v in arrays.items()}
 if p.exists():
  with np.load(p) as z:
   if set(z.files)!=set(a) or any(not np.array_equal(z[k],v) for k,v in a.items()):raise ValueError('orphan NPZ mismatch')
 else:
  buffer=io.BytesIO();np.savez_compressed(buffer,**a);install(p,buffer.getvalue())
 write(p.with_suffix('.json'),dict(state=state,NPZ_SHA256=sha(p),rows=len(a['raw'])))
def load_chain(folder):
 arrays={k:[] for k in ['raw','RB','RB_atoms','errors','state','labels']};last=None
 for p in sorted(folder.glob('chunk-*.json'),key=lambda r:int(r.stem.split('-')[-1])):
  record=read(p);assert sha(p.with_suffix('.npz'))==record['NPZ_SHA256']
  with np.load(p.with_suffix('.npz')) as z:
   assert all(len(z[k])==record['rows'] for k in arrays)
   for k in arrays:arrays[k].extend(z[k])
  last=record['state']
 return {k:np.asarray(v) for k,v in arrays.items()},last
def chain(spec,index,keep,cfg):
 folder=OUT/'fits'/spec['id']/('chain-'+str(index));folder.mkdir(parents=True,exist_ok=True)
 sampler=Sampler(spec['data'],spec['domain'],spec.get('continuation_seed',cfg['master_seed']+identity_seed(spec['id'])),index,fixed_labels=spec.get('oracle_labels'))
 arrays,state=load_chain(folder)
 if state:sampler.restore(state)
 elif spec.get('continuation_root'):
  old_folder=Path(spec['continuation_root'])/('chain-'+str(index));_,old_state=load_chain(old_folder);assert old_state is not None;sampler.restore(old_state)
 else:
  checkpoints=sorted(folder.glob('warm-*.json'),key=lambda r:int(r.stem.split('-')[-1]))
  if checkpoints:sampler.restore(read(checkpoints[-1])['state'])
  while sampler.iteration<cfg['sampler']['warmup']:
   sampler.step()
   if sampler.iteration%128==0:write(folder/('warm-'+str(sampler.iteration)+'.json'),dict(state=sampler.state()))
 seed=spec.get('continuation_emission_seed',cfg['master_seed']+identity_seed(spec['id']+'emission'))+index;pending={k:[] for k in arrays};total=len(arrays['raw'])
 for j in range(total,keep):
  for _ in range(cfg['sampler']['stride']):sampler.step()
  result=emit(sampler,seed,spec['threshold'],spec['actions'],cfg['sampler']['inner'],cfg['numerical'],spec.get('with_score',False))
  for k in ['raw','RB','RB_atoms','errors']:pending[k].append(result[k])
  pending['state'].append([sampler.g,result['clusters'],sampler.iteration]);pending['labels'].append(sampler.labels.astype(np.uint16))
  if len(pending['raw'])==cfg['sampler']['chunk_states'] or j==keep-1:
   pack_chunk(folder,pending,sampler.state())
   for k in arrays:
    arrays[k]=np.concatenate([arrays[k],np.asarray(pending[k])],axis=0) if len(arrays[k]) else np.asarray(pending[k])
   pending={k:[] for k in pending}
   with (folder.parent/'heartbeat.jsonl').open('a') as f:f.write(json.dumps(dict(chain=index,retained=j+1,iteration=sampler.iteration,UTC=time.time()))+'\n')
 return arrays
def tiny_oracle(spec,arrays,verdict,dest):
 from ..stage_b2_posterior_tail_diagnosis.oracles import partition_reference,canonical
 from ..stage_b2_posterior_tail_diagnosis.predictive_oracle import reference
 from ..dpm_target_qualification.model import design_a
 z=np.asarray(spec['data']);z=np.log(z) if spec['domain']=='positive' else z;p=design_a(spec['domain']);path=dest/'independent-tiny-reference.json'
 if path.exists():ref=read(path)
 else:ref=dict(partition=partition_reference(z,p),predictive=reference(z,p,spec['domain']));write(path,ref)
 counts={}
 for row in arrays['labels'].reshape(-1,len(z)):
  key=canonical(row);counts[key]=counts.get(key,0)+1
 N=arrays['labels'].shape[0]*arrays['labels'].shape[1];part=ref['partition'];error=max(abs(counts.get(tuple(row),0)/N-prob) for row,prob in zip(part['partitions'],part['probabilities']));table={r['variable']:r for r in verdict['rows']};results=[]
 for name in ['mu','M2']:
  r=table['RB0_'+name];delta=abs(r['mean']-ref['predictive'][name]);se=r['mcse_mean'];results.append(dict(target=name,observed=r['mean'],reference=ref['predictive'][name],MCSE=se,status='PASS' if se is not None and delta<=4*se+1e-8 else 'UNRESOLVED'))
 g=table['state_g'];gpassed=g['mcse_mean'] is not None and abs(g['mean']-part['E_g'])<=4*g['mcse_mean']+1e-8
 good=error<=.025 and gpassed and all(r['status']=='PASS' for r in results)
 verdict['independent_oracle']=dict(status='PASS' if good else 'UNRESOLVED',max_partition_probability_error=error,g_agreement=gpassed,predictive=results,reference_SHA256=sha(path))
 if not good:verdict['status']='UNRESOLVED';verdict['unresolved_required'].append('independent_tiny_oracle')
def load_fit(spec):
 rows=[load_chain(OUT/'fits'/spec['id']/('chain-'+str(c)))[0] for c in range(4)]
 return {k:np.asarray([r[k] for r in rows]) for k in ['raw','RB','RB_atoms','errors','state','labels']}
def stop_after(spec,keep,verdict):
 return keep>=3072 or (spec['phase']!='SBC' and verdict['status']=='QUALIFIED')
def can_start(spent,reserved,cap,cfg,phase='scientific'):
 ceiling=cfg['budget']['initial_CPU_seconds'] if phase=='T' else cfg['budget']['total_CPU_seconds']-cfg['budget']['delivery_reserve_seconds']
 return spent+reserved+cap+96+60<=ceiling
def fit(spec):
 validate_spec(spec);cfg=configuration();dest=OUT/'fits'/spec['id'];dest.mkdir(parents=True,exist_ok=True)
 if (dest/'result.json').exists():return read(dest/'result.json')
 identity=dict(spec=spec,config_SHA256=sha(SOURCE/'config.json'),source_commit=git('rev-parse','HEAD'),sources=sources(),data_SHA256=__import__('hashlib').sha256(np.asarray(spec['data'],dtype='<f8').tobytes()).hexdigest())
 if (dest/'identity.json').exists():assert read(dest/'identity.json')==identity
 else:write(dest/'identity.json',identity)
 before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.process_time()
 for keep in ([cfg['T']['additional_stored_states']] if spec.get('continuation_root') else cfg['sampler']['checkpoints']):
  arrays0=[chain(spec,c,keep,cfg) for c in range(4)];arrays={k:np.asarray([r[k] for r in arrays0]) for k in arrays0[0]};path=dest/('attempt-'+str(keep)+'.json')
  if spec.get('continuation_root'):
   oldrows=[load_chain(Path(spec['continuation_root'])/('chain-'+str(c)))[0] for c in range(4)];arrays={k:np.concatenate([np.asarray([r[k] for r in oldrows]),v],axis=1) for k,v in arrays.items()}
  if path.exists():verdict=read(path)['qualification']
  else:
   verdict=diagnostics(arrays,spec,cfg,dest/('diagnostics-'+str(keep)))
   if spec['kind']=='tiny':tiny_oracle(spec,arrays,verdict,dest)
   write(path,dict(retained_per_chain=keep,qualification=verdict))
  if stop_after(spec,keep,verdict):break
 after=resource.getrusage(resource.RUSAGE_CHILDREN)
 result=dict(completed=True,id=spec['id'],phase=spec['phase'],domain=spec['domain'],status=verdict['status'],source_commit=identity['source_commit'],identity_SHA256=sha(dest/'identity.json'),chains=4,retained_per_chain=keep,total_stored_states_per_chain=arrays['raw'].shape[1],transition_sweeps_per_chain=int(arrays['state'][0,-1,2]),new_transition_sweeps_per_chain=cfg['sampler']['stride']*keep+(0 if spec.get('continuation_root') else cfg['sampler']['warmup']),inner=cfg['sampler']['inner'],qualification=verdict,summary=summary(arrays),CPU_seconds=time.process_time()-start+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,peak_RSS_KiB=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,after.ru_maxrss),primary_mean_estimator='Conditional theta-integrated RB for linear targets; nested genuine draws for nonlinear means; genuine marginal draws for distribution/ranks')
 write(dest/'result.json',result);return result
def worker():
 parser=argparse.ArgumentParser();parser.add_argument('input');parser.add_argument('CPU_cap',type=int);parser.add_argument('--attempt-tag',default='single');args=parser.parse_args();cfg=configuration();guards(True);os.nice(5)
 resource.setrlimit(resource.RLIMIT_AS,(cfg['budget']['AS_per_worker_bytes'],cfg['budget']['AS_per_worker_bytes']));used=resource.getrusage(resource.RUSAGE_SELF);cap=math.ceil(used.ru_utime+used.ru_stime)+args.CPU_cap;resource.setrlimit(resource.RLIMIT_CPU,(cap,cap+2))
 signal.signal(signal.SIGXCPU,lambda *_:(_ for _ in ()).throw(TimeoutError('registered worker CPU cap')))
 signal.signal(signal.SIGTERM,lambda *_:(_ for _ in ()).throw(InterruptedError('external SIGTERM')))
 spec=read(args.input)
 with accounting('B3-worker-'+spec['id']+'-'+args.attempt_tag):
  try:r=fit(spec);print(json.dumps(dict(id=spec['id'],status=r['status'],CPU_seconds=r['CPU_seconds'])),flush=True)
  except BaseException as e:write('fits/'+spec['id']+'/interruption-'+str(time.time_ns())+'.json',dict(status='UNRESOLVED',exception=type(e).__name__,message=str(e),traceback=traceback.format_exc(),source_commit=git('rev-parse','HEAD')));raise

class AttachedWorker:
 """Read-only reattachment to an already registered orphan worker; never launch."""
 def __init__(self,pid,job):self.pid=pid;self.job=job
 def poll(self):
  p=Path('/proc')/str(self.pid)
  if not p.exists():return 0 if (OUT/'fits'/self.job.name/'result.json').exists() else -1
  cmd=(p/'cmdline').read_bytes().replace(b'\0',b' ')
  fields=(p/'stat').read_text().split(') ',1)[1].split();state=fields[0]
  launch=read(self.job/'launch.json')
  if str(fields[19])!=str(launch['start_ticks']):raise RuntimeError('Registered PID start identity differs')
  if state=='Z':return 0 if (OUT/'fits'/self.job.name/'result.json').exists() else -1
  if str(self.job/'input.json').encode() not in cmd or (__package__+'.study').encode() not in cmd:raise RuntimeError('Registered PID was reused; do not touch it')
  return None
 def wait(self,timeout=45):
  start=time.monotonic()
  while self.poll() is None:
   if time.monotonic()-start>timeout:raise subprocess.TimeoutExpired(str(self.pid),timeout)
   time.sleep(.25)
  return self.poll()

def run_jobs(specs,phase):
 cfg=configuration();phasefile=OUT/(phase+'.json')
 if phasefile.exists():return read(phasefile)
 start=time.process_time();queue=list(specs);running=[];results=[];ceiling=cfg['budget']['initial_CPU_seconds'] if phase=='T' else cfg['budget']['total_CPU_seconds']-cfg['budget']['delivery_reserve_seconds'];stopped=False
 try:
  while queue or running:
   while queue and len(running)<cfg['budget']['workers']:
    spec=queue[0];job=OUT/'jobs'/phase/spec['id'];job.mkdir(parents=True,exist_ok=True);cap=spec.get('continuation_CPU_cap') or (cfg['T']['CPU_caps'][0 if spec['n']==50 else 1] if phase=='T' else cfg['job_caps'][str(spec['n'])+'-'+str(len(spec['actions']))])
    if (job/'completion.json').exists():results.append(read(job/'completion.json')['result']);queue.pop(0);continue
    # A pre-existing launch without completion needs explicit reconciliation,
    # never duplicate work or silently lose the old reserved CPU.
    if (job/'launch.json').exists():
     old=read(job/'launch.json');assert read(job/'input.json')==spec
     if old['source_commit']!=git('rev-parse','HEAD'):raise RuntimeError('Resume requires exact recorded run-source checkout')
     proxy=AttachedWorker(old['pid'],job);proxy.poll();log=(job/'worker.log').open('ab');queue.pop(0);running.append((spec,proxy,log,job,old['CPU_cap']));print('REATTACH '+spec['id']+' pid='+str(old['pid']),flush=True);continue
    spent=sum(r['CPU_seconds'] for r in ledger());reserved=sum(r[4]+96 for r in running)
    if not can_start(spent,reserved,cap,cfg,phase):
     if running:break
     results.extend(dict(id=r['id'],domain=r['domain'],status='NOT RUN',reason='Aggregate CPU reservation limit') for r in queue);queue=[];stopped=True;break
    queue.pop(0);write(job/'input.json',spec);log=(job/'worker.log').open('xb');proc=subprocess.Popen([sys.executable,'-m',__package__+'.study',str(job/'input.json'),str(cap),'--attempt-tag',phase],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
    write(job/'launch.json',dict(pid=proc.pid,CPU_cap=cap,child_diagnostics_reserved_seconds=96,source_commit=git('rev-parse','HEAD'),UTC=time.time(),start_ticks=Path('/proc/'+str(proc.pid)+'/stat').read_text().split(') ',1)[1].split()[19],threads=1));running.append((spec,proc,log,job,cap));print('START '+spec['id']+' pid='+str(proc.pid),flush=True)
   for item in running[:]:
    spec,proc,log,job,cap=item;rc=proc.poll()
    if rc is None:continue
    log.close();path=OUT/'fits'/spec['id']/'result.json';result=read(path) if path.exists() else dict(id=spec['id'],domain=spec['domain'],status='UNRESOLVED',reason='Worker interruption; preserved chunks/log',exit_code=rc)
    if not any(r['label'].startswith('B3-worker-'+spec['id']+'-'+phase+'-') for r in ledger()):charge('B3-hard-interruption-reservation-'+spec['id'],cap+96,measured=False,note='No worker finally receipt; full reserved cap conservatively charged')
    write(job/'completion.json',dict(exit_code=rc,result=result,log_SHA256=sha(job/'worker.log')));results.append(result);running.remove(item);print('END '+spec['id']+' '+result['status'],flush=True)
   if running:time.sleep(2)
 finally:
  for spec,proc,log,job,cap in running:
   if proc.poll() is None:os.killpg(proc.pid,signal.SIGTERM)
  for spec,proc,log,job,cap in running:
   try:proc.wait(timeout=45)
   except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);proc.wait()
   log.close()
  charge('B3-supervisor-self-'+phase+'-'+str(time.time_ns()),time.process_time()-start,measured=True,note='Self CPU only; worker ledgers already include their R children, never double charge')
 result=dict(phase=phase,status='PASS' if len(results)==len(specs) and all(r.get('completed') for r in results) else 'UNRESOLVED',N_requested=len(specs),N_attempted=sum(r['status']!='NOT RUN' for r in results),N_completed=sum(bool(r.get('completed')) for r in results),N_qualified=sum(r['status']=='QUALIFIED' for r in results),N_unresolved=sum(r['status']=='UNRESOLVED' for r in results),N_not_run=sum(r['status']=='NOT RUN' for r in results),results=results,resource_stop=stopped)
 write(phasefile,result);return result
if __name__=='__main__':worker()
