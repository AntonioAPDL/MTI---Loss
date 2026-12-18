"""Same-prefix review with registered CDF budget; no outward certification."""
import json,math,time
from pathlib import Path
import numpy as np
from ..distributions import MixtureDraw
from .common import OUT,CONFIG,write,sha,accounting
from .study import record_path

def review_mixture(d,r,probabilities,epsilon):
 if not 0<epsilon<1e-6 or not 0<=r<1:raise ValueError('registered positive CDF budget/residual')
 q=np.array(probabilities,float);lp=(q-r)/(1-r)-epsilon;up=q/(1-r)+epsilon
 if np.any(lp<=0) or np.any(up>=1):raise ArithmeticError('query outside supported interior CDF region')
 probs=np.r_[lp,up];values=d.quantile(probs);residual=np.abs(d.cdf(values)-probs)
 if np.any(residual>epsilon/2):raise ArithmeticError('inverse CDF residual exceeds registered half-budget')
 rows={}
 for j,p in enumerate(probabilities):
  point=float(d.quantile(p));lo,hi=float(values[j]),float(values[len(q)+j])
  if not lo<=point<=hi:rows[str(p)]=dict(point=point,lower=None,upper=None,status='UNRESOLVED',reason='CDF-budget bracket failed ordering/point containment')
  else:rows[str(p)]=dict(point=point,lower=lo,upper=hi,status='REFINED_APPROXIMATION',scope='Conditional on total CDF evaluation+inversion error <= registered epsilon; not an outward certificate')
 return rows,float(residual.max())

def main():
 destination=OUT/'quantile-review'/str(time.time_ns());destination.mkdir(parents=True)
 rows={};original_reversed=0;original_point_outside=0;unresolved=0;max_residual=0.
 for domain in CONFIG['domains']:
  for prior in CONFIG['priors']:
   for bank in CONFIG['banks']:
    for i in range(512):
     r=json.loads(record_path(domain,prior,bank,i).read_text());key='/'.join(map(str,r['id']))
     if not r.get('prefix_checkpoint'):
      rows[key]=dict(status='UNRESOLVED',reason='Population has no prefix');unresolved+=len(CONFIG['quantiles']);continue
     cp=json.loads(Path(r['prefix_checkpoint']).read_text())
     if sha(cp['arrays'])!=cp['array_sha256']:raise RuntimeError('corrupt prior prefix')
     for q in r.get('quantiles',{}).values():
      original_reversed+=q['lower']>q['upper'];original_point_outside+=not q['lower']<=q['point']<=q['upper']
     with np.load(cp['arrays'],allow_pickle=False) as z:d=MixtureDraw(z['w']/math.fsum(z['w']),z['theta'],z['v'],domain)
     try:
      reviewed,res=review_mixture(d,r['residual'],CONFIG['quantiles'],CONFIG['quantile_CDF_atol'])
      max_residual=max(max_residual,res);unresolved+=sum(v['status']=='UNRESOLVED' for v in reviewed.values())
      rows[key]=dict(quantiles=reviewed,status='REVIEWED',original_record_sha256=sha(record_path(domain,prior,bank,i)))
     except (ArithmeticError,OverflowError,FloatingPointError) as exc:
      rows[key]=dict(status='UNRESOLVED',reason=repr(exc));unresolved+=len(CONFIG['quantiles'])
 write(destination/'quantiles.json',dict(rows=rows))
 receipt=dict(status='REVIEWED',N_prior_existing=6144,N_queries=6144*len(CONFIG['quantiles']),N_new_independent_prior_populations=0,original_reversed_brackets=original_reversed,original_point_outside_bracket=original_point_outside,unresolved_quantiles=unresolved,max_inverse_CDF_residual=max_residual,CDF_error_budget=CONFIG['quantile_CDF_atol'],data=str(destination/'quantiles.json'),sha256=sha(destination/'quantiles.json'),scope='Same prefixes; deterministic queries at registered CDF budget. No prior/stick/atom/target/tolerance change. Conditional numerical accuracy only, formal certificates=0. Original records preserved.')
 write('QUANTILE_REVIEW.json',receipt);print(json.dumps(receipt),flush=True)

if __name__=='__main__':
 with accounting('B1-same-prefix-quantile-review'):main()
