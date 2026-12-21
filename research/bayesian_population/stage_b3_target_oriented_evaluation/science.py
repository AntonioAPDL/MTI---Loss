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
 if gates.get('systemic_correctness')!='PASS':raise RuntimeError('Systemic correctness must pass')
 if gates.get('resource_safety')!='PASS':raise RuntimeError('Resource safety must pass')
def sbc_specs(cfg):
 specs=[]
 for d in ['real','positive']:
  for i in range(cfg['SBC']['replicates_per_domain']):
   ident='B3-SBC-'+d+'-'+str(i);path=OUT/'datasets'/ident/'truth.json';datapath=path.with_name('data.json')
   if path.exists():truth=read(path);data=read(datapath)['data'];t=2. if d=='real' else math.exp(1);actions=[[-1.6,1.6]] if d=='real' else [[math.exp(-1.6),math.exp(1.6)]]
   else:
    data,truth,t,actions=own_model(d,i,cfg);data=data.tolist();write(datapath,dict(data=data,source_commit=git('rev-parse','HEAD')));write(path,truth)
   specs.append(dict(id=ident,phase='SBC',domain=d,n=cfg['SBC']['n'],kind='own-model',replicate=i,data=data,threshold=t,actions=actions,with_score=True))
 return specs
def mechanism_specs(cfg):
 specs=[];c=cfg['mechanisms']
 for domain in c['domains']:
  design=c['actions'][domain]
  for cell_index,cell in enumerate(c['cells']):
   for i in range(c['replicates_per_cell']):
    ident='B3-M-'+domain+'-'+cell+'-'+str(i);path=OUT/'datasets'/ident/'truth.json';datafile=path.with_name('data.json');count=0 if cell=='body-only' else int(cell[-1]);eps=0 if cell=='body-only' else c['epsilon']
    if path.exists():truth=read(path);data=read(datafile)['data']
    else:
     rng=generator(cfg['master_seed'],940,domain=='positive',cell_index,i);n=c['n'];z=np.r_[rng.normal(size=n-count),rng.normal(c['separation'][domain],.5,count)];labels=np.r_[np.zeros(n-count,int),np.ones(count,int)];order=rng.permutation(n);z=z[order];labels=labels[order];data=(z if domain=='real' else np.exp(z)).tolist();law=dict(weights=[1-eps,eps],theta=[0.,c['separation'][domain]],variance=[1.,.25]);actions=[design['main_action'],design['informative_action']]
     truth=dict(law=law,labels=labels.tolist(),conditional_count=count,conditional_count_design=True,values=[truth_linear(law,domain,design['threshold'],action) for action in actions],source_commit=git('rev-parse','HEAD'));write(datafile,dict(data=data));write(path,truth)
    spec=dict(id=ident,phase='mechanism',domain=domain,kind='conditional-count',n=c['n'],cell=cell,replicate=i,data=data,threshold=design['threshold'],actions=[design['main_action'],design['informative_action']],with_score=False);specs.append(spec)
    if i==c['oracle_replicate'] and cell!='body-only':specs.append(dict(spec,id=ident+'-oracle',oracle=True,oracle_labels=truth['labels'],paired_id=ident))
 return specs
def bb_reference(spec,cfg):
 """Same-data BB, exact linear means, genuine nonlinear Dirichlet draws."""
 from scipy.stats import beta
 data=np.asarray(spec['data']);d=OUT/'datasets'/spec.get('paired_id',spec['id']);path=d/'BB.json'
 if path.exists():return read(path)
 rng=generator(cfg['master_seed'],950,spec['domain']=='positive',cfg['mechanisms']['cells'].index(spec['cell']),spec['replicate']);parts=[];prev=0;tail=data>spec['threshold'];names=['mu','M2','SD','tail_mass','tail_M1','tail_M2','content','A','displacement','q']
 for count in cfg['mechanisms']['BB_checkpoints']:
  w=rng.dirichlet(np.ones(len(data)),size=count-prev);mu=w@data;M2=w@(data*data);sd=np.sqrt(np.sum(w*(data[None,:]-mu[:,None])**2,axis=1));tm=w@tail;t1=w@(data*tail);t2=w@(data*data*tail);actions=[]
  for L,U in spec['actions']:
   inc=(data>=L)&(data<=U);C=w@inc;A=w@(data*inc);D=np.divide(A,C,out=np.full_like(A,np.nan),where=C>0)-mu;D/=sd;q=(C>=.9)&(np.abs(D)<=.1);actions.append(np.column_stack([mu,M2,sd,tm,t1,t2,C,A,D,q]))
  parts.append(np.stack(actions,axis=1));a=np.concatenate(parts);prev=count;rows=[];done=True
  for j,(L,U) in enumerate(spec['actions']):
   q=a[:,j,-1];p=float(q.mean());se=math.sqrt(p*(1-p)/count);D=a[:,j,8];finite=np.isfinite(D);k=int(q.sum());alpha=.01/len(cfg['mechanisms']['BB_checkpoints']);interval=[0. if k==0 else float(beta.ppf(alpha/2,k,count-k+1)),1. if k==count else float(beta.ppf(1-alpha/2,k+1,count-k))]
   status='QUALIFIED' if se<=.005 and interval[1]-interval[0]<=.02 and finite.all() else 'EVENT_UNRESOLVED';done &= status=='QUALIFIED';inc=(data>=L)&(data<=U)
   means={n:float(np.nanmean(a[:,j,i])) if np.isfinite(a[:,j,i]).any() else None for i,n in enumerate(names[:-1])};MCSEs={n:float(np.nanstd(a[:,j,i],ddof=1)/math.sqrt(np.isfinite(a[:,j,i]).sum())) if np.isfinite(a[:,j,i]).sum()>1 else None for i,n in enumerate(names[:-1])};exact=dict(mu=float(data.mean()),M2=float(np.mean(data*data)),tail_mass=float(tail.mean()),tail_M1=float(np.mean(data*tail)),tail_M2=float(np.mean(data*data*tail)),content=float(inc.mean()),A=float(np.mean(data*inc)));means.update(exact)
   for key in exact:MCSEs[key]=0.
   rows.append(dict(action=j,status=status,q=p,MCSE_q=se,binomial99_interval=interval,interval_scope='Bonferroni .01/3 per-look binomial intervals, simultaneous across registered3 looks; not a confidence sequence',means=means,MCSEs=MCSEs,linear_means_exact=True,undefined_displacement=int((~finite).sum()),quantiles={name:np.nanquantile(a[:,j,i],[.05,.5,.95]).tolist() if np.isfinite(a[:,j,i]).any() else None for i,name in enumerate(names[:-1])}))
  if done:break
 empirical=[]
 for L,U in spec['actions']:
  inc=(data>=L)&(data<=U);mu=float(data.mean());sd=float(data.std(ddof=0));C=float(inc.mean());D=float((data[inc].mean()-mu)/sd) if inc.any() and sd>0 else None;empirical.append(dict(mu=mu,M2=float(np.mean(data*data)),SD=sd,tail_mass=float(tail.mean()),tail_M1=float(np.mean(data*tail)),tail_M2=float(np.mean(data*data*tail)),content=C,A=float(np.mean(data*inc)),displacement=D,q=bool(C>=.9 and D is not None and abs(D)<=.1)))
 result=dict(status='QUALIFIED' if done else 'UNRESOLVED',draws=len(a),rows=rows,empirical=empirical,scope='Independent Dirichlet BB on same observations/actions, exact linear means, variance denominator n.');write(path,result);return result
