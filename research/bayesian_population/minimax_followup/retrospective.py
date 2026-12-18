"""All saved DPM populations at actual sealed intervals; no fitting or RNG."""
import argparse,json,os,time
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from .common import OUT,OLD,accounting,write_json,seal,verify,sha,ledger
from ..populations import truth
FIELDS=['mass','retained_first','retained_mean','mu','sigma','displacement','within_variance','between_variance','tail_mass','tail_first','tail_second','gap_mass','remote_mass','remote_first','remote_second','occupied_weight','residual_weight','occupied_first','residual_first','occupied_second','residual_second','represented_joint_success']
def interval(w,m,v,low,high,positive,order=0):
 s=np.sqrt(v)
 if positive:
  l=np.log(low) if low>0 else -np.inf;u=np.log(high) if high>0 else -np.inf
  a=(l-m-order*v)/s;b=(u-m-order*v)/s
  prob=np.maximum(ndtr(b)-ndtr(a),ndtr(-a)-ndtr(-b))
  return np.sum(w*np.exp(order*m+.5*order*order*v)*prob,axis=1)
 a=(low-m)/s;b=(high-m)/s
 prob=np.maximum(ndtr(b)-ndtr(a),ndtr(-a)-ndtr(-b))
 if order==0:parts=prob
 elif order==1:parts=m*prob+s*(np.exp(-a*a/2)-np.exp(-b*b/2))/np.sqrt(2*np.pi)
 elif order==2:
  phi=lambda z:np.exp(-z*z/2)/np.sqrt(2*np.pi)
  ap=np.where(np.isfinite(a),np.nan_to_num(a)*phi(a),0.)
  bp=np.where(np.isfinite(b),np.nan_to_num(b)*phi(b),0.)
  parts=(m*m+v)*prob+2*m*s*(phi(a)-phi(b))+v*(ap-bp)
 else:raise ValueError('raw order0/1/2 only')
 return np.sum(w*parts,axis=1)
def quantities(z,domain,I,metadata,cutoff,gap):
 w,m,v=[z[k] for k in ['weights','location','variance']]
 positive=domain=='positive'
 means=np.exp(m+v/2) if positive else m
 variances=np.exp(2*m+v)*np.expm1(v) if positive else v
 mu=np.sum(w*means,axis=1);within=np.sum(w*variances,axis=1)
 between=np.sum(w*(means-mu[:,None])**2,axis=1);sigma=np.sqrt(within+between)
 mass=interval(w,m,v,*I,positive);r=interval(w,m,v,*I,positive,1)
 retained=np.divide(r,mass,out=np.full_like(r,np.nan),where=mass>0)
 d=(retained-mu)/sigma
 tail=[interval(w,m,v,cutoff,np.inf,positive,k) for k in range(3)]
 if gap:
  gapmass=interval(w,m,v,*gap,positive)
  remote=[interval(w,m,v,gap[1],np.inf,positive,k) for k in range(3)]
 else:gapmass=np.full(len(w),np.nan);remote=[np.full(len(w),np.nan)]*3
 occupied=np.array([a['population']['occupied'] for a in metadata])
 mask=np.arange(w.shape[1])[None,:]<occupied[:,None]
 weightedfirst=w*means;weightedsecond=w*(variances+means*means)
 ow=(w*mask).sum(axis=1);of=(weightedfirst*mask).sum(axis=1);os=(weightedsecond*mask).sum(axis=1)
 result=np.column_stack([mass,r,retained,mu,sigma,d,within,between,*tail,gapmass,*remote,ow,1-ow,of,mu-of,os,weightedsecond.sum(axis=1)-os,(mass>=.9)&(abs(d)<=.1)])
 if not np.isfinite(result[:,:11]).all():raise ArithmeticError('invalid saved-population query')
 return result
def run(case):
 dest=OUT/'retrospective'/case
 if (dest/'manifest.json').exists():verify(dest);return json.loads((dest/'summary.json').read_text())
 if dest.exists():
  quarantine=OUT/'reader-interrupted';quarantine.mkdir(exist_ok=True)
  dest.rename(quarantine/(case+'-'+str(time.time_ns())))
 rows=json.loads((OLD/'scientific/completed-registration.json').read_text());reg=next(r for r in rows if r['case']==case)
 root=OLD/'scientific/cases'/case/'prediction';prediction=json.loads((root/'prediction.json').read_text())
 dpm=prediction['models'][0];I=dpm['interval'];x=np.load(root/'data.npy');scale=reg['metadata']['multiplier']
 dest.mkdir(parents=True);allbanks={};inputs={};audit=[]
 cutoff=float(np.quantile(x,.95));gap=[10*scale,100*scale] if reg['law']=='Below' else [scale,3*scale] if reg['law']=='split' else None
 for bank in ['search','check']:
  arrays=[];chain_counts=[];drawkeys=[]
  for chain in range(4):
   ident=root/'DPM'/bank/f'chain{chain}'/'identity.json'
   if ident.exists():
    identity=json.loads(ident.read_text())
    assert identity['prior']['anchor']==1 and identity['prior']['offset']==0
   values=[];ids=[];ci=[]
   for p in sorted((root/'DPM'/bank/f'chain{chain}').glob('chunk-*/manifest.json')):
    if not p.parent.name[6:].isdigit():continue
    manifest=verify(p.parent);q=p.parent/'parameters.npz'
    with np.load(q,allow_pickle=False) as zz:z={k:zz[k] for k in ['weights','location','variance','draw_ids','values']}
    if not len(z['draw_ids']):continue
    meta=json.loads((p.parent/'metadata.json').read_text())
    a=quantities(z,reg['domain'],I,meta,cutoff,gap)
    if np.max(abs(a[:,3]-z['values'][:,0]))>1e-10*(1+abs(a[:,3]).max()) or np.max(abs(a[:,4]-z['values'][:,1]))>1e-10*(1+a[:,4].max()):raise ArithmeticError('saved moment mismatch')
    if not values:
     from ..extended_dpm.worker import unpack
     from ..extended_dpm.core import prior
     from ..comp_validation.native import queries
     draw=unpack(z,0,reg['domain'],prior('fixed',reg['domain']),meta[0]['population'])
     ref=queries(draw,np.asarray(I))
     native_mass=max(ref[1,0]-ref[0,0],ref[0,1]-ref[1,1]);native_first=ref[1,2]-ref[0,2]
     delta=[abs(a[0,0]-native_mass),abs(a[0,1]-native_first)]
     if delta[0]>1e-10 or delta[1]>1e-10*(1+abs(native_first)):raise ArithmeticError('independent native endpoint audit mismatch')
     audit.append(dict(bank=bank,chain=chain,draw=0,differences=delta,passed=True))
    values.append(a);ids.extend(z['draw_ids'].tolist());ci.extend([chain]*len(a));inputs[str(p.relative_to(OLD))]=sha(p)
   chain_counts.append(len(ids))
   if values:
    if ids!=list(range(len(ids))):raise RuntimeError('missing or duplicate retained IDs')
    arrays.append(np.concatenate(values));drawkeys.extend(zip(ci,ids))
  if arrays:
   a=np.concatenate(arrays);np.savez_compressed(dest/(bank+'.npz'),values=a,draw_keys=np.asarray(drawkeys,dtype=int))
   corr=np.corrcoef(a[:,[0,2,3,4,5]].T)
   summaries={}
   for k,name in enumerate(FIELDS):
    good=a[:,k][np.isfinite(a[:,k])]
    summaries[name]=dict(available=len(good),mean=float(good.mean()) if len(good) else None,quantiles=np.quantile(good,[.025,.5,.975]).tolist() if len(good) else None)
   allbanks[bank]=dict(draws=len(a),chain_retained=chain_counts,summaries=summaries,correlation_fields=['mass','retained_mean','mu','sigma','displacement'],correlation=np.where(np.isfinite(corr),corr,None).tolist(),constant_correlation_fields=[FIELDS[k] for k in [0,2,3,4,5] if np.ptp(a[:,k])==0])
 tmu,tsd=truth(reg['law'],np.array([0.]))[2:]
 rec=dict(case=case,law=reg['law'],n=reg['n'],index=reg['index'],latent_count=reg['metadata']['latent_count'],multiplier=scale,interval=I,domain=reg['domain'],status=dpm['status'],posterior_approved=dpm['posterior_approved'],fallback=dpm['fallback'],prediction_sha256=sha(root/'prediction.json'),registration=reg,fields=FIELDS,banks=allbanks,independent_native_checks=audit,input_manifests=inputs,true_mu=float(tmu*scale),true_sigma=float(tsd*scale),sample_mean=float(x.mean()),sample_SD=float(x.std(ddof=1)),tail_cutoff=cutoff,gap=gap,scope='All completed retained original populations including unqualified banks; represented finite-mixture statistics, not residual-certified posterior probabilities. No warmup, duplicate quarantines, refits, tuning or new observations.')
 write_json(dest/'summary.json',rec);seal(dest,dict(case=case,source=sha(Path(__file__))))
 return rec
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--case',required=True);p.add_argument('--cpu',type=int);a=p.parse_args()
 if a.cpu is not None:os.sched_setaffinity(0,{a.cpu})
 attempt=sum(r['key'].startswith('retrospective-v1-'+a.case) for r in ledger())
 with accounting('retrospective-v1-'+a.case+'-'+str(attempt)):
  r=run(a.case);print(json.dumps(dict(case=a.case,draws={k:v['draws'] for k,v in r['banks'].items()})),flush=True)
