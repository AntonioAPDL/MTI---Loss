"""Explicit gated scientific generation, all-ID denominators and references."""
import math
import numpy as np
from scipy.stats import kstest
from .common import OUT,SOURCE,configuration,read,write,sha,git,accounting
from .study import run_jobs,load_fit
from .calibration import own_model,rank_records,ks_bounds,power
from .emissions import FULL,LINEAR
from ..engines import generator
from ..stage_b2_posterior_tail_diagnosis.fixtures import truth_linear

def require(gates,phase):
 if phase not in ['SBC','mechanism']:raise ValueError('Unknown scientific phase')
 needed=['R0','R1','R2']+(['R3'] if phase=='mechanism' else [])
 if any(gates.get(n)!='PASS' for n in needed):raise RuntimeError('Unmet scientific prerequisite: '+phase)
def sbc_specs(cfg):
 specs=[]
 for d in ['real','positive']:
  for i in range(cfg['SBC']['replicates_per_domain']):
   ident='B2R-SBC-'+d+'-'+str(i);path=OUT/'datasets'/ident/'truth.json';datapath=path.with_name('data.json')
   if path.exists():truth=read(path);data=read(datapath)['data'];t=2. if d=='real' else math.exp(1);actions=[[-1.6,1.6]] if d=='real' else [[math.exp(-1.6),math.exp(1.6)]]
   else:
    data,truth,t,actions=own_model(d,i,cfg);data=data.tolist();write(datapath,dict(data=data,source_commit=git('rev-parse','HEAD')));write(path,truth)
   specs.append(dict(id=ident,phase='SBC',domain=d,n=cfg['SBC']['n'],kind='own-model',replicate=i,data=data,threshold=t,actions=actions,with_score=True))
 return specs
def calibration_result(specs,phase,cfg):
 rows=[];perid=[];M=cfg['SBC']['rank_draws'];alpha=cfg['SBC']['family_alpha']/(2*len(cfg['SBC']['targets']))
 results={r['id']:r for r in phase['results']}
 for spec in specs:
  r=results[spec['id']];p=OUT/'datasets'/spec['id']/'rank.json'
  if r['status']=='PASS':
   if p.exists():ranks=read(p)
   else:ranks=rank_records(load_fit(spec),read(p.with_name('truth.json')),spec,cfg);write(p,ranks)
   perid.append(dict(id=spec['id'],domain=spec['domain'],qualified=True,rank_path=str(p),rank_SHA256=sha(p),ranks=ranks))
  else:perid.append(dict(id=spec['id'],domain=spec['domain'],qualified=False,reason=r.get('qualification',{}).get('unresolved_required',r.get('reason'))))
 for domain in ['real','positive']:
  subset=[r for r in perid if r['domain']==domain]
  for target in cfg['SBC']['targets']:
   intervals=[];missing=0;ambiguous=0;lags=[];rankhist=np.zeros(M+1,int);sensitive=[]
   for result in subset:
    if not result['qualified']:intervals.append([0.,1.]);sensitive.append([0.,1.]);missing+=1;continue
    row=next(r for r in result['ranks']['rows'] if r['target']==target);intervals.append(row['U_interval']);sensitive.append(row['sensitivity16']['U_interval']);ambiguous+=int(row['ambiguous'])
    if not row['ambiguous']:rankhist[row['rank'][0]]+=1
    correlations=[r['correlation'] for r in result['ranks']['correlations'] if r['target']==target and r['lag']==64 and r['correlation'] is not None]
    if correlations:lags.append(abs(float(np.mean(correlations))))
   bounds=ks_bounds(intervals);unknown=missing+ambiguous;dependence=not lags or max(lags)<=cfg['SBC']['lag64_abs_gate'];status='FAIL' if bounds['p_upper']<alpha else 'PASS' if bounds['p_lower']>=alpha and unknown<=cfg['SBC']['missing_allowed'] and dependence else 'UNRESOLVED'
   a=np.asarray(intervals);coverage90=[float(np.mean((a[:,0]>=.05)&(a[:,1]<=.95))),float(np.mean((a[:,1]>=.05)&(a[:,0]<=.95)))];row=dict(domain=domain,target=target,status=status,N_requested=len(subset),N_attempted=len(subset),N_qualified=len(subset)-missing,N_missing=missing,N_ambiguous=ambiguous,KS=bounds,sensitivity16_KS=ks_bounds(sensitive),rank_histogram=rankhist.tolist(),randomized_rank_central90_fraction_enclosure=coverage90,rank_U_mean_enclosure=a.mean(axis=0).tolist(),max_absolute_mean_chain_lag64=max(lags) if lags else None,per_family_alpha=alpha,scope='Approximate MCMC ranks with conservative full-denominator unknown-rank sensitivity; PASS only at tested gross-defect resolution, not proof of calibration or practical suitability')
   rows.append(row)
 status='FAIL' if any(r['status']=='FAIL' for r in rows) else 'PASS' if all(r['status']=='PASS' for r in rows) else 'UNRESOLVED'
 return dict(status=status,outer_datasets=len(specs),config_SHA256=sha(SOURCE/'config.json'),source_commit=git('rev-parse','HEAD'),rows=rows,per_ID=perid,scope='Own-model calibration only. Missing/ambiguous datasets remain in every denominator. Mechanisms need all registered families, no domain selection.')
def mechanism_specs(cfg):
 specs=[];c=cfg['mechanisms']
 for domain in c['domains']:
  design=c['actions'][domain]
  for cell_index,cell in enumerate(c['cells']):
   for i in range(c['replicates_per_cell']):
    ident='B2R-M-'+domain+'-'+cell+'-'+str(i);path=OUT/'datasets'/ident/'truth.json';datafile=path.with_name('data.json');count=0 if cell=='body-only' else int(cell[-1]);eps=0 if cell=='body-only' else c['epsilon']
    if path.exists():truth=read(path);data=read(datafile)['data']
    else:
     rng=generator(cfg['master_seed'],940,domain=='positive',cell_index,i);n=c['n'];z=np.r_[rng.normal(size=n-count),rng.normal(c['separation'][domain],.5,count)];labels=np.r_[np.zeros(n-count,int),np.ones(count,int)];order=rng.permutation(n);z=z[order];labels=labels[order];data=(z if domain=='real' else np.exp(z)).tolist();law=dict(weights=[1-eps,eps],theta=[0.,c['separation'][domain]],variance=[1.,.25]);actions=[design['main_action'],design['informative_action']]
     truth=dict(law=law,labels=labels.tolist(),conditional_count=count,conditional_count_design=True,values=[truth_linear(law,domain,design['threshold'],action) for action in actions],source_commit=git('rev-parse','HEAD'));write(datafile,dict(data=data));write(path,truth)
    spec=dict(id=ident,phase='mechanism',domain=domain,kind='conditional-count',n=c['n'],cell=cell,replicate=i,data=data,threshold=design['threshold'],actions=[design['main_action'],design['informative_action']],with_score=False);specs.append(spec)
    if i==c['oracle_replicate'] and cell!='body-only':specs.append(dict(spec,id=ident+'-oracle',oracle=True,oracle_labels=truth['labels'],paired_id=ident))
 return specs
def bb_reference(spec,cfg):
 data=np.asarray(spec['data']);d=OUT/'datasets'/spec.get('paired_id',spec['id']);path=d/'BB.json'
 if path.exists():return read(path)
 rng=generator(cfg['master_seed'],950,spec['domain']=='positive',cfg['mechanisms']['cells'].index(spec['cell']),spec['replicate']);values=[];prev=0
 for count in cfg['mechanisms']['BB_checkpoints']:
  w=rng.dirichlet(np.ones(len(data)),size=count-prev);mu=w@data;M2=w@(data*data);sd=np.sqrt(np.sum(w*(data[None,:]-mu[:,None])**2,axis=1));tail=data>spec['threshold'];tm=w@tail;tm2=w@(data*data*tail);actions=[]
  for L,U in spec['actions']:
   inc=(data>=L)&(data<=U);C=w@inc;A=w@(data*inc);D=np.divide(A,C,out=np.full_like(A,np.nan),where=C>0)-mu;D/=sd;q=(C>=.9)&(np.abs(D)<=.1);actions.append(np.column_stack([mu,M2,sd,tm,tm2,C,D,q]))
  values.extend(np.stack(actions,axis=1));a=np.asarray(values);previous=prev;prev=count;rows=[];done=True
  for j in range(len(spec['actions'])):
   q=a[:,j,-1];p=float(q.mean());se=math.sqrt(p*(1-p)/count);D=a[:,j,6];finite=np.isfinite(D);meanD=float(D[finite].mean()) if finite.any() else None
   # Independent BB draws justify a binomial interval; constants do not receive
   # certainty. Ordinary DPM MCMC constants remain separately UNRESOLVED.
   from scipy.stats import beta
   k=int(q.sum());interval=[0. if k==0 else float(beta.ppf(.005,k,count-k+1)),1. if k==count else float(beta.ppf(.995,k+1,count-k))]
   status='PASS' if se<=.005 and interval[1]-interval[0]<=.02 and finite.all() else 'UNRESOLVED';done&=status=='PASS'
   means={name:float(np.mean(a[:,j,k])) for k,name in enumerate(['mu','M2','SD','tail_mass','tail_M2','content'])};MCSEs={name:float(np.std(a[:,j,k],ddof=1)/math.sqrt(count)) for k,name in enumerate(['mu','M2','SD','tail_mass','tail_M2','content'])};inc=(data>=L)&(data<=U)
   exact=dict(mu=float(data.mean()),M2=float(np.mean(data*data)),tail_mass=float(np.mean(data>spec['threshold'])),tail_M2=float(np.mean(data*data*(data>spec['threshold']))),content=float(inc.mean()));means.update(exact)
   rows.append(dict(action=j,status=status,q=p,MCSE_q=se,binomial99_interval=interval,displacement_mean=meanD,MCSE_displacement=float(D[finite].std(ddof=1)/math.sqrt(finite.sum())) if finite.sum()>1 else None,undefined_displacement=int((~finite).sum()),means=means,linear_means_exact=True,MCSEs_MC_means=MCSEs,quantiles={name:np.quantile(a[:,j,k],[.05,.5,.95]).tolist() for k,name in enumerate(['mu','M2','SD','tail_mass','tail_M2','content'])},displacement_quantiles=np.quantile(D[finite],[.05,.5,.95]).tolist() if finite.any() else None))
  if done:break
 empirical=[]
 for L,U in spec['actions']:
  inc=(data>=L)&(data<=U);mu=float(data.mean());sd=float(data.std(ddof=0));C=float(inc.mean());D=float((data[inc].mean()-mu)/sd) if inc.any() and sd>0 else None;empirical.append(dict(mu=mu,M2=float(np.mean(data*data)),SD=sd,tail_mass=float(np.mean(data>spec['threshold'])),tail_M2=float(np.mean(data*data*(data>spec['threshold']))),content=C,displacement=D,q=bool(C>=.9 and D is not None and abs(D)<=.1)))
 result=dict(status='PASS' if done else 'UNRESOLVED',draws=len(a),rows=rows,empirical=empirical,scope='Frozen Bayesian bootstrap on exact same data/actions; sample variance denominator n. Separate independent BB draws, not DPM samples or datasets.');write(path,result);return result
def mechanism_result(specs,phase,cfg):
 rows=[];results={r['id']:r for r in phase['results']}
 for spec in specs:
  result=results[spec['id']];original=spec.get('paired_id',spec['id']);truth=read(OUT/'datasets'/original/'truth.json');bb=bb_reference(spec,cfg);actions=[]
  for j in range(len(spec['actions'])):
   T=truth['values'][j];est=result.get('summary',[{}]*len(spec['actions']))[j];errors={}
   for target in ['mu','M2','SD','tail_mass','tail_M2','content','displacement']:
    E=est.get(target,{});value=E.get('primary_RB_mean',E.get('full_mean'));errors[target]=dict(estimate=value,truth=T[target],error=None if value is None else value-T[target],relative_floor1_error=None if value is None else (value-T[target])/max(1,abs(T[target])),BB=bb['rows'][j].get('means',{}).get(target,bb['rows'][j].get('displacement_mean') if target=='displacement' else None),empirical=bb['empirical'][j][target])
   event=result.get('qualification',{}).get('events',[{}]*len(spec['actions']))[j];wrong=bool(not T['q'] and event.get('status')=='PASS' and event['working_3MCSE_enclosure'][0]>.95)
   actions.append(dict(action=j,truth=T,errors=errors,event=event,confidently_wrong_at_95=wrong,qualified=result['status']=='PASS'))
  decomposition=None
  if (OUT/'fits'/spec['id']/'result.json').exists():
   from .decomposition import decompose
   decomposition=decompose(spec,cfg=cfg)
  rows.append(dict(id=spec['id'],domain=spec['domain'],cell=spec['cell'],replicate=spec['replicate'],oracle=spec.get('oracle',False),status=result['status'],actions=actions,BB_path=str(OUT/'datasets'/original/'BB.json'),decomposition=decomposition))
 return dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'UNRESOLVED',ordinary_independent_datasets=sum(not r['oracle'] for r in rows),additional_oracle_fits=sum(r['oracle'] for r in rows),rows=rows,scope='Conditional count strata, four independent replicates per cell; no unconditional reliability or superiority conclusion. All requested/failed fits retained; descriptive tail share not promoted.')
