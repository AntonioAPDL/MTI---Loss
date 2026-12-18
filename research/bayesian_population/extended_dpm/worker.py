"""Resumable immutable chain chunks and independent diagnostic jobs."""
import hashlib,json,os,resource,sys,time
from pathlib import Path
from dataclasses import asdict
import numpy as np
from ..storage import write_json,sha,seal,verify,canonical
from ..engines import generator,dpm
from ..diagnostics import assess
from ..distributions import MixtureDraw
from ..comp_validation.native import queries
from .numerics import quantiles
from .core import prior,Collapsed,Blocked

ROOT=Path(__file__).resolve().parents[3]
WORK=Path(os.environ.get('MTI_BP_WORK','/data/muscat_data/jaguir26/mti_bayesian_population_runs'))
OUT=Path(os.environ.get('MTI_EDPM_WORK',str(WORK/'edpm1')))
CONFIG=ROOT/'research/bayesian_population/extended-dpm-v1.json'


def config():return json.loads(CONFIG.read_text())


def source_map():
    base=Path(__file__).parent
    return {str(p.relative_to(ROOT)):sha(p) for p in sorted(base.iterdir()) if p.name in ['core.py','moments.py','worker.py','fast.py','allocation.cpp','numerics.py']}


def fixture(name):
    law='normal' if name.startswith('normal') else 'heavy';n=int(name[len(law):]);domain='real' if law=='normal' else 'positive'
    p=WORK/f'engineering-benchmark-v3/{law}-{n}/parameters.npz'
    # The historical observational data are in pv2; the engineering bank has
    # parameters only. Never regenerate those observations from guessed seeds.
    old=WORK/f'pv2/dpm-{name}/parameters.npz'
    if not old.exists():raise RuntimeError('missing archived fixture')
    return np.load(old)['data'],domain,sha(old)


def seed_for(phase,*coordinates):return int(generator(config()['entropy'],config()['phases'][phase],*coordinates).bit_generator.random_raw())


def pack(draws):
    if not draws:return dict(weights=np.empty((0,1)),location=np.empty((0,1)),variance=np.empty((0,1)))
    K=max(len(d.weights) for d in draws);N=len(draws)
    w=np.zeros((N,K));m=np.zeros((N,K));v=np.ones((N,K))
    for i,d in enumerate(draws):
        k=len(d.weights);w[i,:k]=d.weights;m[i,:k]=d.loc;v[i,:k]=d.variance
    return dict(weights=w,location=m,variance=v)


def unpack(z,i,domain,p,metadata=None):
    keep=z['weights'][i]>0
    saved=z['weights'][i,keep].copy()
    d=MixtureDraw(saved,z['location'][i,keep],z['variance'][i,keep],domain,p.offset,p.anchor,metadata)
    # The bank already contains normalized binary64 populations. Restore their
    # exact masses instead of silently normalizing them a second time.
    d.weights=saved
    means=d.loc if domain=='real' else np.exp(d.loc+d.variance/2)
    variances=d.variance if domain=='real' else np.exp(2*d.loc+d.variance)*np.expm1(d.variance)
    d.mu=float(p.offset+p.anchor*(d.weights@means))
    d.sigma=float(p.anchor*np.sqrt(d.weights@(variances+(means-d.weights@means)**2)))
    if not np.isfinite([d.mu,d.sigma]).all() or d.sigma<=0:raise ArithmeticError('invalid sealed population moments')
    return d


POP_NAMES=['mu','sigma','CDF_q10','CDF_q50','CDF_q90','density_median','Q05','Q50','Q95','tail_mass','tail_first','tail_second']
MODEL_NAMES=['g','occupancy','empty_weight','empty_second_share','occupied_max_variance','terminal']


def summaries(d,state,thresholds):
    q=queries(d,thresholds);qq=quantiles(d,np.array([.05,.5,.95]))[:,0]
    # Query raw moments include physical offset/anchor already.
    second=d.mu*d.mu+d.sigma*d.sigma
    tail1=d.mu-q[-1,2];tail2=second-q[-1,3]
    return [d.mu,d.sigma,*q[:3,0],q[1,4],*qq,q[-1,1],tail1,tail2]+[state[k] for k in MODEL_NAMES]


def chain(job):
    c=config();x,domain,digest=fixture(job['fixture']);p=prior(job['prior'],domain)
    dest=OUT/'chains'/job['key'];dest.mkdir(parents=True,exist_ok=True)
    seed=seed_for(job.get('phase','diagnosis'),c['fixtures'].index(job['fixture']),c['priors'].index(job['prior']),c['samplers'].index(job['sampler']),job.get('K',20))
    identity=dict(job={k:v for k,v in job.items() if k not in ['draws','cpu_reserve','key']},seed=seed,prior=asdict(p),data_sha256=hashlib.sha256(x.tobytes()).hexdigest(),input_sha256=digest,sources=source_map(),config_sha256=sha(CONFIG))
    write_json(dest/'identity.json',identity)
    cls=Blocked if job['sampler']=='blocked' else Collapsed
    kwargs={'K':job.get('K',20)} if cls is Blocked else {'splitmerge':job['sampler']=='splitmerge','native':True}
    sampler=cls(x,domain,p,seed,job['chain'],**kwargs);warmup=c['warmup']
    chunks=sorted(dest.glob('chunk-*/manifest.json'));iteration=0
    for m in chunks:verify(m.parent)
    if chunks:
        state=json.loads((chunks[-1].parent/'state.json').read_text());sampler.restore(state['state']);iteration=state['iteration']
    thresholds=np.quantile(x,[.1,.5,.9,.95]);start=time.monotonic();cpu=time.process_time();target=warmup+job['draws']
    while iteration<target:
        stop=min(target,iteration+250);chunk=dest/f'chunk-{stop:06d}';part=chunk.with_name(chunk.name+'.working')
        if part.exists():
            k=0
            while part.with_name(part.name+f'.interrupted{k}').exists():k+=1
            part.rename(part.with_name(part.name+f'.interrupted{k}'))
        part.mkdir();draws=[];rows=[];metadata=[];ids=[]
        for it in range(iteration,stop):
            sampler.step()
            if it>=warmup:
                from .numerics import COUNTS
                before_repairs=COUNTS['repairs']
                d,state=sampler.population(seed_for('qualification',seed,job['chain']),it-warmup)
                draws.append(d);rows.append(summaries(d,state,thresholds));ids.append(it-warmup)
                metadata.append(dict(state=state,population=d.metadata,diagnostic_quantile_repaired=COUNTS['repairs']>before_repairs))
        np.savez_compressed(part/'parameters.npz',**pack(draws),values=np.asarray(rows).reshape(-1,len(POP_NAMES+MODEL_NAMES)),draw_ids=np.asarray(ids,int))
        write_json(part/'population-metadata.json',metadata)
        write_json(part/'state.json',dict(iteration=stop,state=sampler.state()))
        seal(part,dict(identity_sha256=sha(dest/'identity.json'),iteration_start=iteration,iteration_stop=stop,retained=len(ids),CPU_seconds=time.process_time()-cpu,wall_seconds=time.monotonic()-start))
        os.rename(part,chunk);iteration=stop
        print(job['key'],iteration,flush=True)
    return dict(job=job,completed_iterations=iteration,retained=iteration-warmup,CPU_seconds=time.process_time()-cpu,wall_seconds=time.monotonic()-start)


def load_chain(key,B=None):
    d=OUT/'chains'/key;identity=json.loads((d/'identity.json').read_text());blocks=[];metadata=[]
    for p in sorted(d.glob('chunk-*/manifest.json')):
        verify(p.parent);z=dict(np.load(p.parent/'parameters.npz'))
        if len(z['draw_ids']):blocks.append(z);metadata+=json.loads((p.parent/'population-metadata.json').read_text())
    if not blocks:raise RuntimeError('no retained draws')
    names=list(blocks[0]);K=max(b['weights'].shape[1] for b in blocks)
    for b in blocks:
        for k,fill in [('weights',0),('location',0),('variance',1)]:b[k]=np.pad(b[k],((0,0),(0,K-b[k].shape[1])),constant_values=fill)
    z={k:np.concatenate([b[k] for b in blocks]) for k in names}
    if not np.array_equal(z['draw_ids'],np.arange(len(z['draw_ids']))):raise RuntimeError('missing or duplicate retained IDs')
    if B is not None:
        if len(z['draw_ids'])<B:raise RuntimeError('incomplete chain')
        z={k:v[:B] for k,v in z.items()};metadata=metadata[:B]
    return z,identity,metadata


def diagnose(job):
    c=config();out=OUT/'diagnostics'/job['key'];out.mkdir(parents=True,exist_ok=False)
    B=job['draws'];parts=[load_chain(k,B) for k in job['chain_keys']];identity=parts[0][1];x,domain,_=fixture(job['fixture']);p=prior(job['prior'],domain)
    names=POP_NAMES+MODEL_NAMES;values=np.stack([a[0]['values'] for a in parts]);exclude=['g'] if p.global_sd==0 else []
    mask=[k for k,n in enumerate(names) if n not in exclude];gate=assess(values[:,:,mask],[names[k] for k in mask],out/'rank')
    rows=gate['variables'];sd=float(np.std(x,ddof=1));thresholds={n:.01*sd for n in ['mu','sigma','Q05','Q50','Q95']}
    thresholds.update({n:.005 for n in ['CDF_q10','CDF_q50','CDF_q90','tail_mass','density_median']})
    thresholds.update(tail_first=.01*sd,tail_second=.01*sd*sd)
    precision=all(r['mcse_mean'] is not None and r['mcse_mean']<=thresholds[r['variable']] for r in rows if r['variable'] in thresholds)
    terminal=float(values[:,:,-1].max());terminal_passed=terminal<=c['terminal_max']
    finite=[r['rhat'] for r in rows if r['rhat'] is not None];ess=[r[k] for r in rows for k in ['ess_bulk','ess_tail'] if r[k] is not None]
    rec=dict(job=job,state_gate=gate['passed'],precision_passed=precision,terminal_max=terminal,terminal_passed=terminal_passed,maximum_Rhat=max(finite,default=1e99),minimum_ESS=min(ess,default=0),passed=gate['passed'] and precision and terminal_passed,variables=rows,excluded_fixed=exclude,source_sha256=source_map(),thresholds=thresholds,qualification_scope='registered model/population summaries; full MTI targets still required')
    write_json(out/'summary.json',rec);seal(out,dict(job=job));print(json.dumps({k:v for k,v in rec.items() if k not in ['variables','source_sha256']}),flush=True)
    return rec


def prior_job(job):
    from ..priors import prior_predictive
    out=OUT/'prior';out.mkdir(exist_ok=False);rows=[]
    for pi,name in enumerate(config()['priors']):
        for di,domain in enumerate(['real','positive']):
            p=prior(name,domain);r=prior_predictive(p,domain,256,40,seed_for('prior',pi,di));write_json(out/f'{name}-{domain}.json',r)
            rows.append(dict(prior=name,domain=domain,parameters=asdict(p),moments=r['analytic_predictive_moments'],elicited=False))
    write_json(out/'summary.json',rows);seal(out,dict(scope='pre-fit analytic and predictive assessments'));return rows


def reproduce(job):
    x,domain,_=fixture(job['fixture']);dest=OUT/'reproduction'/job['fixture'];dest.mkdir(parents=True,exist_ok=False)
    old=WORK/f'pv2/dpm-{job["fixture"]}';saved=np.load(old/'parameters.npz');record=json.loads((old/'summary.json').read_text());seed=record['seed'];p=prior('fixed',domain)
    fit=dpm(x,1000,1000,4,20,seed,domain,p,diagnostic_state=True)
    same={k:bool(np.array_equal(fit[k],saved[k])) for k in ['weights','location','variance','trace','sampler_states','allocation_counts']}
    values=np.concatenate([fit['trace'][...,:3],fit['sampler_states'][...,1:]],axis=2)
    gate=assess(values,['mu','sigma','CDF_data_median','occupied_components','empty_raw_second_share','occupied_max_variance','empty_weight'],dest/'rank')
    rec=dict(fixture=job['fixture'],seed=seed,parameter_bitwise_equal=same,gate=gate,original_state_gate=record['state_gate']['passed'])
    write_json(dest/'summary.json',rec);seal(dest,dict(fixture=job['fixture']));
    if not all(same.values()):raise ArithmeticError('historical replay differs')
    return rec


def reproduce_original(job):
    x,domain,_=fixture('normal100');dest=OUT/'reproduction/original-normal100';dest.mkdir(parents=True,exist_ok=False)
    old=WORK/'cv1/posterior/repeat-normal-100-K20';saved=np.load(old/'parameters.npz');record=json.loads(old.with_name(old.name+'-result.json').read_text())
    fit=dpm(x,1000,1000,4,20,record['seed'],domain,prior('original',domain),diagnostic_state=True)
    same={k:bool(np.array_equal(fit[k],saved[k])) for k in ['weights','location','variance','trace','sampler_states','allocation_counts']}
    rec=dict(seed=record['seed'],parameter_bitwise_equal=same,original_state_gate=record['state_gate']['passed'],original_variables=record['state_gate']['variables'])
    write_json(dest/'summary.json',rec);seal(dest,dict(scope='hierarchical original exact failure replay'))
    if not all(same.values()):raise ArithmeticError('original hierarchical replay differs')
    return rec


def benchmark(job):
    x,domain,_=fixture('normal500');p=prior('fixed',domain);s=Collapsed(x,domain,p,seed_for('scaling',job['replicate']),job['replicate']%4,True,native=True)
    for _ in range(job.get('sweeps',25)):s.step()
    return dict(state_sha256=hashlib.sha256(canonical(s.state())).hexdigest(),replicate=job['replicate'],sweeps=job.get('sweeps',25))


def main():
    path=Path(sys.argv[1]);job=json.loads(path.read_text());start=time.monotonic();cpu=time.process_time()
    if 'affinity' in job:os.sched_setaffinity(0,{job['affinity']})
    try:os.nice(10)
    except PermissionError:pass
    cap=int(job.get('cpu_reserve',7200));resource.setrlimit(resource.RLIMIT_CPU,(cap,cap+1));resource.setrlimit(resource.RLIMIT_AS,(config()['worker_memory_MiB']*1024**2,)*2)
    if job['kind']=='targets':
        from .targets import run
        rec=run(job)
    else:rec={'chain':chain,'diagnose':diagnose,'prior':prior_job,'reproduce':reproduce,'reproduce-original':reproduce_original,'benchmark':benchmark}[job['kind']](job)
    from .numerics import COUNTS
    write_json(path.with_suffix('.result.json'),dict(result=rec,CPU_seconds=time.process_time()-cpu,wall_seconds=time.monotonic()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,diagnostic_quantile_repairs=COUNTS['repairs']))


if __name__=='__main__':main()
