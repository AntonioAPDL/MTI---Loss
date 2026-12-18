"""Reproducible deterministic summary and actual saved-allocation tracing."""
import csv,json,time,math
from collections import Counter
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from .common import OUT,OLD,accounting,write_json,verify,sha
from .retrospective import interval,FIELDS

def csvout(path,rows):
 with path.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 scores={r['case']:r for r in json.loads((OLD/'scientific/rows.json').read_text()) if r['model']=='DPM'}
 rows=[];checks=0;draws=0;banks=0;chains=0;proof=[]
 for p in sorted((OUT/'retrospective').glob('*/summary.json')):
  a=json.loads(p.read_text());verify(p.parent);q=scores[a['case']];b=a['banks'].get('check');search=a['banks'].get('search')
  v=lambda name,k=1:b['summaries'][name]['quantiles'][k] if b and b['summaries'][name]['quantiles'] is not None else None
  r=dict(case=a['case'],law=a['law'],n=a['n'],replicate=a['index'],latent_count=a['latent_count'],status=a['status'],approved=a['posterior_approved'],fallback=a['fallback'],joint_success=q['joint_success'],content=q['true_content'],displacement=q['true_standardized_displacement'],sample_sigma_ratio=a['sample_SD']/a['true_sigma'],sample_mu=a['sample_mean'],true_mu=a['true_mu'],true_sigma=a['true_sigma'],search_draws=search['draws'] if search else 0,check_draws=b['draws'] if b else 0)
  for name in ['mass','retained_mean','mu','sigma','displacement','within_variance','between_variance','gap_mass','remote_mass','remote_first','remote_second','occupied_first','residual_first','occupied_second','residual_second']:
   r['posterior_median_'+name]=v(name)
  r['posterior_sigma_ratio']=v('sigma')/a['true_sigma'] if b else None
  r['represented_q']=b['summaries']['represented_joint_success']['mean'] if b else None
  prediction=json.loads((OLD/'scientific/cases'/a['case']/'prediction/prediction.json').read_text())['models'][0]
  r['stored_q']=next((v['q_lower'] for v in prediction.get('attempts',[]) if v.get('approved')),None);r['search_population_gate']=prediction.get('search_gate',{}).get('passed');r['check_population_gate']=prediction.get('check_gate',{}).get('passed')
  if b and r['stored_q'] is not None and a['posterior_approved']:assert abs(r['represented_q']-r['stored_q'])<1e-10
  rows.append(r);checks+=len(a['independent_native_checks'])
  for bb in a['banks'].values():banks+=1;draws+=bb['draws'];chains+=sum(k>0 for k in bb['chain_retained'])
  # One original saved population per case, independent physical-density quadrature.
  if a['banks']:
   bank=next(iter(a['banks']));root=OLD/'scientific/cases'/a['case']/'prediction/DPM'/bank
   first=next(x for x in sorted(root.glob('chain*/chunk-*/parameters.npz')) if len(np.load(x)['draw_ids']))
   with np.load(first) as z:w,m,vv=[z[k][0] for k in ['weights','location','variance']]
   L,U=a['interval'];pos=a['domain']=='positive'
   def density(y):
    if pos:
     if y<=0:return 0.
     return float(np.sum(w*norm.pdf(np.log(y),m,np.sqrt(vv))/y))
    return float(np.sum(w*norm.pdf(y,m,np.sqrt(vv))))
   # Split physical integration at all component modes/centers to avoid missing narrow peaks.
   pts=np.exp(m-vv) if pos else m;points=sorted(set(float(x) for x in pts if L<x<U))
   got=[]
   for order in [0,1]:got.append(quad(lambda y:y**order*density(y),L,U,points=points,epsabs=2e-10,epsrel=2e-10,limit=400)[0])
   ref=[interval(w[None,:],m[None,:],vv[None,:],L,U,pos,k)[0] for k in [0,1]]
   errors=np.abs(np.array(got)-ref);assert np.all(errors<2e-8*(1+np.abs(ref))), (a['case'],got,ref)
   proof.append(dict(case=a['case'],source=str(first.relative_to(OLD)),mass_error=float(errors[0]),first_error=float(errors[1])))
 csvout(OUT/'case-review.csv',rows);csvout(OUT/'approved-n100-failures.csv',[r for r in rows if r['n']==100 and r['approved'] and not r['joint_success']])
 write_json(OUT/'retrospective-audit.json',dict(cases=len(rows),cases_with_banks=sum(r['search_draws']+r['check_draws']>0 for r in rows),banks=banks,nonempty_chain_banks=chains,retained_populations=draws,native_checks=checks,physical_density_checks=len(proof),statuses=dict(Counter(r['status'] for r in rows)),approved_n100_failures=sum(r['n']==100 and r['approved'] and not r['joint_success'] for r in rows),empty_cases=[r['case'] for r in rows if not r['search_draws'] and not r['check_draws']],scope='All complete original retained DPM banks; unqualified/partial chains included, no warmup; absence is not success; represented finite mixtures only. BB/DP populations were not retained in these DPM chunk archives.'))
 write_json(OUT/'retrospective-density-quadrature.json',proof)
 trace_below()

def trace_below():
 case='27601905f976855dae2f';root=OLD/'scientific/cases'/case/'prediction';x=np.load(root/'data.npy');i=int(x.argmax());logx=np.log(x);rows=[]
 for path in sorted((root/'DPM').glob('*/chain*/chunk-*/state.json')):
  with np.load(path.parent/'parameters.npz') as z:
   if not len(z['draw_ids']):continue
   record=json.loads(path.read_text());state=record['state'];labels=np.array(state['labels']);ids=np.unique(labels);cluster=int(labels[i]);rank=list(ids).index(cluster);members=logx[labels==cluster];n=len(members);g=state['g'];k=2+n
   center=(2*g+members.sum())/k;last=json.loads((path.parent/'metadata.json').read_text())[-1]
   assert last['population']['iteration']==int(z['draw_ids'][-1]);assert record['iteration']-2001==int(z['draw_ids'][-1]);assert len(ids)==last['population']['occupied']
   w,m,v=[float(z[a][-1,rank]) for a in ['weights','location','variance']]
   # Last represented population corresponds to this exact post-sweep partition.
   predmean=math.exp(center+.5*(1+1/k)*v);componentmean=math.exp(m+v/2);componentsecond=math.exp(2*m+2*v)
   rows.append(dict(bank=path.parts[-4],chain=path.parts[-3],iteration=record['iteration'],draw_id=int(z['draw_ids'][-1]),cluster_label=cluster,cluster_size=n,cluster_log_xbar=float(members.mean()),global_location=g,conditional_location_mean=center,conditional_location_variance=v/k,saved_location=m,saved_variance=v,saved_weight=w,conditional_predictive_mean_given_saved_variance=predmean,saved_kernel_mean=componentmean,weighted_first=w*componentmean,weighted_second=w*componentsecond,singleton_predictive_upper=math.exp(2/3)*x[i]**(1/3) if n==1 else None,source_sha256=sha(path)))
 csvout(OUT/'below10-actual-allocation-checkpoints.csv',rows)
 counts=Counter(r['cluster_size'] for r in rows)
 write_json(OUT/'below10-allocation-summary.json',dict(case=case,observed_tail_value=float(x[i]),raw_index=i,checkpoints=len(rows),cluster_size_counts=dict(counts),by_bank={b:dict(Counter(r['cluster_size'] for r in rows if r['bank']==b)) for b in ['search','check']},weighted_first_quantiles=np.quantile([r['weighted_first'] for r in rows],[.025,.5,.975]).tolist(),weighted_second_quantiles=np.quantile([r['weighted_second'] for r in rows],[.025,.5,.975]).tolist(),conditional_predictive_mean_quantiles=np.quantile([r['conditional_predictive_mean_given_saved_variance'] for r in rows],[.025,.5,.975]).tolist(),saved_kernel_mean_quantiles=np.quantile([r['saved_kernel_mean'] for r in rows],[.025,.5,.975]).tolist(),scope='Actual post-warmup saved partitions and last population of each chunk, not every retained allocation or independent observations. Mechanism evidence, not a causal prior comparison.'))
if __name__=='__main__':
 with accounting('retrospective-summary-'+str(time.time_ns())):main()
