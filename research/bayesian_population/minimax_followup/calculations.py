"""Exact arithmetic, independent prior integrals and bounded kernel profiling."""
import time,json,math
from dataclasses import asdict
import mpmath as mp
import numpy as np
from .common import OUT,OLD,accounting,write_json
from . import theory as t,sampler
from ..priors import predictive_moment

def main():
 rows=[]
 for c,e in [('.9','.1'),('.95','.5'),('.8','.5'),('.5','2')]:
  rho=t.threshold(c,e);n=t.minimum_n(c,e,'.05')
  rows.append(dict(c=c,eta=e,rho=str(rho),regime='content' if rho==t.rational(c) else 'mean',minimum_n=n,previous_power_exceeds_delta=bool(rho**(n-1)>t.rational('.05')),power_le_delta=bool(rho**n<=t.rational('.05'))))
 exact={str(n):str(float(t.reliability('.9','.1',n))) for n in [100,301,302,500]}
 write_json(OUT/'exact-calculations.json',dict(regimes=rows,primary=exact,range_at_rho_n302=float(t.ordinary_range_content_guarantee(t.threshold('.9','.1'),302)),mean_critical_mass='1/101',notes='Exact Fraction inequalities decide integer thresholds. General equality does not qualify a deployed policy.'))
 moments=[]
 for name in ['original','fixed']:
  for domain in ['real','positive']:
   p=sampler.prior(name,domain);rec=dict(name=name,domain=domain,prior=asdict(p),moments={})
   for order in [1,2,4]:
    got=predictive_moment(p,domain,order)
    with mp.workdps(80):
     a,b,l,h,k,sg,center=[mp.mpf(str(x)) for x in [p.variance_shape,p.variance_scale,p.variance_min,p.variance_max,p.mean_precision,p.global_sd,p.center]]
     density=lambda v:b**a/mp.gamma(a)*v**(-a-1)*mp.exp(-b/v)
     norm=mp.quad(density,[l,.01,.1,h])
     if domain=='positive':f=lambda v:mp.exp(order*center+order**2*(sg**2+(1+1/k)*v)/2)
     elif order==1:f=lambda v:center
     elif order==2:f=lambda v:center**2+sg**2+(1+1/k)*v
     else:f=lambda v:center**4+6*center**2*(sg**2+(1+1/k)*v)+3*(sg**2+(1+1/k)*v)**2
     expected=float(mp.quad(lambda v:f(v)*density(v),[l,.01,.1,h])/norm)
    assert abs(got-expected)<1e-8*max(1,abs(expected));rec['moments'][str(order)]=dict(value=got,mpmath_reference=expected,relative_error=abs(got-expected)/max(1,abs(expected)))
   moments.append(rec)
 write_json(OUT/'prior-moment-oracles.json',moments)
 # Same observations/seed/initial allocation, timing only; no scientific fit.
 from ..extended_dpm.core import Collapsed,prior
 profile=[]
 for n in [4,100]:
  x=np.linspace(-2,2,n);p=prior('fixed','real')
  for label,cls,kwargs in [('v1-python',Collapsed,{}),('v1-native',Collapsed,dict(native=True)),('v2-python',sampler.Collapsed,{})]:
   c=cls(x,'real',p,713,0,True,**kwargs);start=time.process_time()
   for _ in range(20):c.step()
   profile.append(dict(n=n,implementation=label,sweeps=20,CPU_seconds=time.process_time()-start))
 write_json(OUT/'kernel-profile.json',profile)
 from ..extended_dpm.comparison_truth import oracle
 write_json(OUT/'below-oracle.json',oracle('Below'))
if __name__=='__main__':
 with accounting('deterministic-calculations-'+str(time.time_ns())):main()
