"""Bounded, independently seeded four-chain fits and fail-closed diagnostics."""
import argparse,hashlib,json,math,os,resource,signal,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from .common import CONFIG,OUT,SOURCE,ROOT,sha,git,write,install,guards,ledger
from .posterior import Sampler
from .functionals import evaluate,NAMES
from .fixtures import fixture,coordinates
from .oracles import partition_reference,canonical
from .. import diagnostics as historical_diagnostics

def assess(values,names,output):
 import csv
 dest=Path(output);dest.mkdir(parents=True);a=np.asarray(values,float)
 if a.ndim!=3 or a.shape[0]!=4 or not np.isfinite(a).all():raise ValueError('four finite chains required')
 data=np.column_stack([np.repeat(np.arange(4),a.shape[1]),np.tile(np.arange(1,a.shape[1]+1),4),a.reshape(-1,len(names))])
 np.savetxt(dest/'diagnostic_input.csv',data,delimiter=',',header='chain,iteration,'+','.join(names),comments='',fmt='%.17g')
 def cap():resource.setrlimit(resource.RLIMIT_CPU,(30,32))
 process=subprocess.run(['Rscript',str(Path(historical_diagnostics.__file__).with_suffix('.R')),str(dest/'diagnostic_input.csv'),str(dest/'diagnostics.csv')],capture_output=True,text=True,timeout=60,check=True,preexec_fn=cap)
 with (dest/'R.log').open('x') as f:f.write(process.stdout+process.stderr)
 rows=[]
 with (dest/'diagnostics.csv').open() as f:
  for row in csv.DictReader(f):
   r={}
   for key,val in row.items():
    if key=='variable':r[key]=val
    else:
     try:x=float(val);r[key]=x if math.isfinite(x) else None
     except ValueError:r[key]=None
   rows.append(r)
 return dict(variables=rows,method='Unchanged historical diagnostics.R / installed posterior; stage-local bounded process wrapper',scope='four supplied chains; constant diagnostics remain unavailable')

def identity_seed(identity):return int.from_bytes(hashlib.sha256(identity.encode()).digest()[:4],'little')
def current_sources():return {p.name:sha(p) for p in SOURCE.glob('*.py')}
def classify(values,diagnostics):
 table={r['variable']:r for r in diagnostics['variables']};rows=[]
 primary=['mu','M2','SD','tail_mass','tail_M2','content','displacement','q_lower','q_upper','g','RB_mu','RB_M2','RB_tail_mass','RB_tail_M2','RB_content']
 cfg=CONFIG['gates'];ambiguity=float(np.mean(values[:,:,9]-values[:,:,8]));thresholds={
  'mu':cfg['MCSE_mu'],'M2':cfg['MCSE_M2_relative']*max(1,abs(float(values[:,:,1].mean()))),'SD':.01,
  'tail_mass':.001,'tail_M2':.02*max(1,abs(float(values[:,:,5].mean()))),'content':.001,'displacement':.002,
  'q_lower':.005,'q_upper':.005,'g':.02,'RB_mu':.01,'RB_M2':.02*max(1,abs(float(values[:,:,13].mean()))),
  'RB_tail_mass':.001,'RB_tail_M2':.02*max(1,abs(float(values[:,:,15].mean()))),'RB_content':.001}
 for name in primary:
  r=table[name];col=NAMES.index(name);a=values[:,:,col];constant=bool(np.unique(a).size<2)
  binary=name.startswith('q_')
  needed=['rhat','ess_bulk','mcse_mean'] if binary else ['rhat','ess_bulk','ess_tail','mcse_mean']
  finite=all(r[key] is not None and math.isfinite(float(r[key])) for key in needed)
  effective=r['ess_bulk'] if binary else min(r['ess_bulk'] or 0,r['ess_tail'] or 0)
  passed=finite and r['rhat']<=cfg['rhat'] and effective>=400 and r['mcse_mean']<=thresholds[name] and not constant
  if name.startswith('q_') and ambiguity>cfg['residual_ambiguity']:passed=False
  rows.append(dict(target=name,status='PASS' if passed else 'UNRESOLVED',constant=constant,MCSE_limit=thresholds[name],quantile_tail_ESS_scope='NOT APPLICABLE to binary mean' if binary else 'REQUIRED',**r))
 # A direct paired-RB check is a separate Monte Carlo expectation equality,
 # with per-chain variation; emission noise cannot qualify outer-chain ESS.
 agreement=[]
 for a,b in [(0,12),(1,13),(3,14),(5,15),(6,16)]:
  differences=(values[:,:,a]-values[:,:,b]).mean(axis=1);SE=float(differences.std(ddof=1)/2);mean=float(differences.mean())
  agreement.append(dict(target=NAMES[a],difference=mean,independent_chain_MCSE=SE,status='PASS' if abs(mean)<=4.604*SE+1e-7 else 'UNRESOLVED',interpretation='Four independent chain means; descriptive t3 criterion, not exact MCMC confidence'))
 return dict(status='PASS' if all(r['status']=='PASS' for r in rows) and all(r['status']=='PASS' for r in agreement) else 'UNRESOLVED',targets=rows,RB_agreement=agreement,numerical_ambiguity_fraction=ambiguity,
  q_chain_means=values[:,:,8:10].mean(axis=1).tolist(),q_switches=[int(np.count_nonzero(np.diff(a))) for a in values[:,:,8]],q_occurrences=[int(a.sum()) for a in values[:,:,8]])

def save_chunk(folder,values,labels,state):
 import io
 name='chunk-'+str(state['iteration']);npz=folder/(name+'.npz')
 a=np.asarray(values);b=np.asarray(labels,dtype=np.uint16)
 if npz.exists():
  # A crash after NPZ installation but before its JSON receipt can be resumed
  # only if deterministic replay reproduces the exact saved arrays.
  with np.load(npz) as old:
   if not np.array_equal(old['values'],a) or not np.array_equal(old['labels'],b):raise ValueError('orphan checkpoint differs from deterministic replay')
 else:
  buffer=io.BytesIO();np.savez_compressed(buffer,values=a,labels=b);install(npz,buffer.getvalue())
 write(folder/(name+'.json'),dict(state=state,npz_sha256=sha(npz),rows=len(values)))

def validate_spec(spec):
 if any(key in spec for key in ['truth','true_parameters','true_weights','true_labels','true_population']):raise ValueError('ordinary fitter refuses truth metadata')
 if 'oracle_labels' in spec and not (spec.get('phase')=='mechanism' and spec.get('oracle') is True):raise ValueError('known partition only allowed in explicit oracle role')

def chain(spec,index,keep):
 folder=OUT/'fits'/spec['id']/('chain-'+str(index));folder.mkdir(parents=True,exist_ok=True)
 domain=spec['domain'];data=np.asarray(spec['data'],float) if 'data' in spec else fixture(spec)
 sampler=Sampler(data,domain,CONFIG['seeds']['master']+identity_seed(spec['id']),index,fixed_labels=spec.get('oracle_labels'))
 threshold,action=coordinates(domain,spec.get('phase')=='mechanism')
 if spec.get('phase')=='SBC':threshold,action=coordinates(domain)
 chunks=sorted(folder.glob('chunk-*.json'),key=lambda p:int(p.stem.split('-')[-1]));V=[];L=[]
 if chunks:
  for p in chunks:
   r=json.loads(p.read_text());npz=p.with_suffix('.npz')
   if sha(npz)!=r['npz_sha256']:raise ValueError('corrupt chain chunk')
   with np.load(npz) as z:V.extend(z['values']);L.extend(z['labels'])
  sampler.restore(json.loads(chunks[-1].read_text())['state'])
 else:
  warm=sorted(folder.glob('warm-*.json'),key=lambda p:int(p.stem.split('-')[-1]))
  if warm:sampler.restore(json.loads(warm[-1].read_text())['state'])
  while sampler.iteration<CONFIG['sampler']['warmup']:
   sampler.step()
   if sampler.iteration%128==0:write(folder/('warm-'+str(sampler.iteration)+'.json'),dict(state=sampler.state()))
 remaining=keep-len(V);chunkV=[];chunkL=[];output_seed=CONFIG['seeds']['master']+identity_seed(spec['id']+'output')+index
 for j in range(max(0,remaining)):
  sampler.step();values,error,n,theta,v=evaluate(sampler,output_seed,threshold,action)
  chunkV.append(values);chunkL.append(sampler.labels.copy())
  if len(chunkV)==CONFIG['sampler']['checkpoint_sweeps'] or j==remaining-1:
   save_chunk(folder,chunkV,chunkL,sampler.state());V.extend(chunkV);L.extend(chunkL);chunkV=[];chunkL=[]
   with (OUT/'fits'/spec['id']/'heartbeat.jsonl').open('a') as f:f.write(json.dumps(dict(chain=index,retained=len(V),iteration=sampler.iteration,UTC=time.time()))+'\n')
 return np.asarray(V),np.asarray(L)

def fit(spec):
 validate_spec(spec)
 dest=OUT/'fits'/spec['id'];dest.mkdir(parents=True,exist_ok=True)
 if (dest/'result.json').exists():return json.loads((dest/'result.json').read_text())
 identity=dict(spec=spec,config_sha256=sha(SOURCE/'config.json'),amendment_sha256=sha(SOURCE/'AMENDMENT_01.json') if (SOURCE/'AMENDMENT_01.json').exists() else None,source_commit=git('rev-parse','HEAD'),sources=current_sources())
 if (dest/'identity.json').exists():
  old=json.loads((dest/'identity.json').read_text());assert old['spec']==spec and old['config_sha256']==identity['config_sha256'] and old['sources']==identity['sources']
 else:write(dest/'identity.json',identity)
 start=time.process_time();children=resource.getrusage(resource.RUSAGE_CHILDREN);limits=[CONFIG['sampler']['retained'],CONFIG['sampler']['retained']+CONFIG['sampler']['extension']]
 for attempt,keep in enumerate(limits):
  V=[];L=[]
  for c in range(4):
   v,l=chain(spec,c,keep);V.append(v);L.append(l)
  values=np.asarray(V);labels=np.asarray(L)
  diagnostics=assess(values,NAMES,dest/('diagnostics-'+str(attempt)))
  verdict=classify(values,diagnostics)
  oracle=None
  if spec['kind']=='tiny-exact':
   p=dest/'exact-partition-reference.json'
   if p.exists():oracle=json.loads(p.read_text())
   else:
    y=fixture(spec);z=np.log(y) if spec['domain']=='positive' else y;oracle=partition_reference(z,Sampler(y,spec['domain'],7,0).p);write(p,oracle)
   actual={canonical(row):0 for row in labels.reshape(-1,labels.shape[-1])}
   for row in labels.reshape(-1,labels.shape[-1]):actual[canonical(row)]+=1
   probs=[actual.get(tuple(part),0)/(4*keep) for part in oracle['partitions']]
   discrepancy=max(abs(a-b) for a,b in zip(probs,oracle['probabilities']))
   gMCSE=next(r['mcse_mean'] for r in diagnostics['variables'] if r['variable']=='g');E_K=float(values[:,:,11].mean());Eg=float(values[:,:,10].mean())
   oracle_agreement=discrepancy<=.025 and gMCSE is not None and abs(Eg-oracle['E_g'])<=4*float(gMCSE)+1e-8
   verdict['independent_partition_agreement']=dict(status='PASS' if oracle_agreement else 'UNRESOLVED',max_probability_error=discrepancy,empirical_E_K=E_K,reference_E_K=oracle['E_K'],empirical_E_g=Eg,reference_E_g=oracle['E_g'])
   if not oracle_agreement:verdict['status']='UNRESOLVED'
  write(dest/('attempt-'+str(attempt)+'.json'),dict(retained_per_chain=keep,diagnostics=diagnostics,qualification=verdict))
  if verdict['status']=='PASS':break
 after=resource.getrusage(resource.RUSAGE_CHILDREN)
 result=dict(id=spec['id'],phase=spec.get('phase','B2a'),domain=spec['domain'],status=verdict['status'],N_chains=4,retained_per_chain=keep,extension_used=attempt==1,qualification=verdict,
  posterior_fit=True,source_commit=identity['source_commit'],identity_sha256=sha(dest/'identity.json'),CPU_seconds=time.process_time()-start+after.ru_utime+after.ru_stime-children.ru_utime-children.ru_stime,peak_RSS_KiB=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,after.ru_maxrss),summary={name:dict(mean=float(values[:,:,i].mean()),median=float(np.median(values[:,:,i])),quantiles=np.quantile(values[:,:,i],[.025,.5,.975]).tolist()) for i,name in enumerate(NAMES)})
 write(dest/'result.json',result);return result

def worker():
 p=argparse.ArgumentParser();p.add_argument('job');p.add_argument('CPU_cap',type=int);args=p.parse_args();guards();os.nice(5)
 used=resource.getrusage(resource.RUSAGE_SELF);base=math.ceil(used.ru_utime+used.ru_stime);resource.setrlimit(resource.RLIMIT_CPU,(base+args.CPU_cap,base+args.CPU_cap+2))
 signal.signal(signal.SIGXCPU,lambda *_:(_ for _ in ()).throw(TimeoutError('registered job CPU cap')))
 spec=json.loads(Path(args.job).read_text())
 try:
  r=fit(spec);print(json.dumps(dict(id=spec['id'],status=r['status'],CPU_seconds=r['CPU_seconds'])),flush=True)
 except BaseException as e:
  dest=OUT/'fits'/spec['id'];dest.mkdir(parents=True,exist_ok=True);p=dest/('interruption-'+str(time.time_ns())+'.json');write(p,dict(status='UNRESOLVED',exception=type(e).__name__,message=str(e),traceback=traceback.format_exc(),CPU_cap=args.CPU_cap,source_commit=git('rev-parse','HEAD')));raise

def run_jobs(specs,label,cap=600):
 # Separate child processes avoid sharing model state or output. The enclosing
 # CLI accounting records all waited children exactly once; no per-worker
 # duplicate ledger charges. Each child has a hard CPU cap and unique log.
 if (OUT/(label+'.json')).exists():
  old=json.loads((OUT/(label+'.json')).read_text());assert old['N_requested']==len(specs)
  print('ALREADY COMPLETE '+label+'; no new fitting',flush=True);return old['results']
 queue=list(specs);running=[];results=[];start=time.monotonic();initial=sum(r['CPU_seconds'] for r in ledger());spent=0.;not_run=[]
 ceiling=3600 if label.startswith('engineering') else CONFIG['budget']['total_CPU_seconds']-CONFIG['budget']['delivery_reserve_seconds']
 while queue or running:
  while queue and len(running)<CONFIG['budget']['workers']:
   if initial+spent+(len(running)+1)*(cap+64)+100>ceiling:
    if running:break
    not_run.extend(dict(id=q['id'],domain=q['domain'],status='NOT RUN',reason='CPU reservation gate',CPU_cap_required=cap+64) for q in queue);queue=[];break
   spec=queue.pop(0);directory=OUT/'jobs'/label/spec['id'];directory.mkdir(parents=True)
   write(directory/'input.json',spec);log=(directory/'worker.log').open('xb')
   proc=subprocess.Popen([sys.executable,'-m','research.bayesian_population.stage_b2_posterior_tail_diagnosis.study',str(directory/'input.json'),str(cap)],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
   write(directory/'launch.json',dict(pid=proc.pid,CPU_cap=cap,source_commit=git('rev-parse','HEAD'),launched_UTC=time.time(),thread_env={k:os.environ[k] for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']}))
   running.append((spec,proc,log,directory));print('START '+spec['id']+' pid='+str(proc.pid),flush=True)
  for item in running[:]:
   spec,proc,log,directory=item;rc=proc.poll()
   if rc is None:continue
   log.close();p=OUT/'fits'/spec['id']/'result.json'
   result=json.loads(p.read_text()) if p.exists() else dict(id=spec['id'],domain=spec['domain'],status='UNRESOLVED',reason='Worker did not complete all registered chains; see retained interruption log',N_chains_completed=len(list((OUT/'fits'/spec['id']).glob('chain-*'))),exit_code=rc)
   write(directory/'completion.json',dict(exit_code=rc,result=result,log_sha256=sha(directory/'worker.log')));results.append(result);spent+=result.get('CPU_seconds',cap+64);running.remove(item);print('END '+spec['id']+' '+result['status'],flush=True)
  if running:time.sleep(1)
 write(label+'.json',dict(results=results+not_run,wall_seconds=time.monotonic()-start,N_requested=len(specs),N_attempted=len(results),N_not_run=len(not_run),N_qualified=sum(r['status']=='PASS' for r in results),N_unresolved=sum(r['status']!='PASS' for r in results)))
 return results+not_run
if __name__=='__main__':worker()
