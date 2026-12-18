"""Independent deterministic prior integrals and fixed-allocation contrasts."""
import json,math,os,platform,subprocess,sys
from dataclasses import asdict,replace
import numpy as np
from .common import OUT,ROOT,SOURCE,CONFIG,write,sha
from .prior import *
from ..dpm_target_qualification.model import _variance_expectation
from ..dpm_target_qualification.moments import raw_interval

def main():
 priors=[];conditional=[];contrasts=[]
 for domain in CONFIG['domains']:
  for name in CONFIG['priors']:
   p=specification(name,domain);r=population_identities(p,domain)
   priors.append(dict(domain=domain,name=name,parameters=asdict(p),**r,
    quadrature_relative_error={str(k):gamma_expectation(p,coefficient=.5*k*k*(1+1/p.mean_precision))[1] if domain=='positive' else gamma_expectation(p,power=k//2)[1] for k in [2,4,8]}))
   for g in CONFIG['conditional_grid']['g']:
    for separation in CONFIG['conditional_grid']['separation']:
     for n in CONFIG['conditional_grid']['n']:
      for scatter in CONFIG['conditional_grid']['scatter_variances']:
       row=dict(domain=domain,prior=name,g=g,separation=separation,n=n,scatter_variance=scatter)
       if n==1 and scatter:
        conditional.append(dict(**row,status='NOT APPLICABLE',reason='Singleton cannot have positive within-cluster scatter'));continue
       deviations=np.linspace(-1,1,n) if n>1 else np.array([0.])
       if scatter:deviations*=math.sqrt(scatter/float(np.mean(deviations**2)))
       else:deviations*=0
       x=g+separation+deviations
       try:
        rec=cluster_diagnostic(x,g,p,domain)
        k,m,a,b=cluster_posterior(x,g,p)
        threshold=4 if domain=='real' else math.exp(4)
        tail={str(j):_variance_expectation(a,b,p,lambda v:raw_interval(threshold,math.inf,m,v*(1+1/k),j,domain)) for j in [0,1,2]}
        conditional.append(dict(**row,status='PASS',**rec,right_tail_threshold=threshold,right_tail_moments=tail,
         observed_center_transformed=float(x.mean()),observed_center_physical=float(x.mean()) if domain=='real' else math.exp(float(x.mean())),
         interpretation='Exact conditional cluster algebra with fixed assumed allocation/global center; not sampled or marginal DP posterior, not causal attribution.'))
       except (ArithmeticError,OverflowError,FloatingPointError) as exc:conditional.append(dict(**row,status='UNRESOLVED',reason=repr(exc)))
  p=specification('analytical-A',domain)
  variants=[('A-baseline',p,0.),('kappa-only-2',replace(p,mean_precision=2),0.),('global-only-minus1',p,-1.),('global-only-plus1',p,1.),('variance-floor-only',replace(p,variance_min=.0009),0.)]
  historical_max=specification('original',domain).variance_max
  variants.append(('variance-max-only-historical',replace(p,variance_max=historical_max),0.))
  for label,pp,g in variants:
   for n in [1,2,10]:
    rec=cluster_diagnostic([4.]*n,g,pp,domain)
    changed={k:dict(baseline=asdict(p)[k],contrast=v) for k,v in asdict(pp).items() if v!=asdict(p)[k]}
    contrasts.append(dict(domain=domain,label=label,parameters_changed=changed,global_condition=g,observed_transformed_coordinate=4.,n=n,**rec,scope='Deterministic one-factor conditional contrast only; not a prior model to simulate/select.'))
 decomposition=[dict(rare_mass=e,separation=d,within_variance=1.,between_variance=e*(1-e)*d*d,total_variance=1+e*(1-e)*d*d,no_rare_probability={str(n):(1-e)**n for n in [100,500]},scope='Hypothetical real-coordinate algebra, not observed fit or positive-log physical separation.') for e in [.001,.01,.05] for d in [2,5,10,20]]
 write('analytic-priors.json',dict(status='PASS',rows=priors,scope='Unconditional one-observation predictive integrals versus random-F identities; no application bounds'))
 write('conditional-mechanisms.json',dict(rows=conditional,contrasts=contrasts,decomposition=decomposition,posterior_samples=0,mechanism_experiments=0))
 import scipy,mpmath
 write('environment.json',dict(host=platform.node(),platform=platform.platform(),python=sys.version,executable=sys.executable,numpy=np.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']},BLAS=np.__config__.CONFIG,compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],pdflatex=subprocess.check_output(['pdflatex','--version'],text=True).splitlines()[0],no_installation=True))
 print(json.dumps(dict(priors=len(priors),conditional_rows=len(conditional),conditional_unresolved=sum(r['status']=='UNRESOLVED' for r in conditional),conditional_not_applicable=sum(r['status']=='NOT APPLICABLE' for r in conditional),one_factor_rows=len(contrasts),scope='Deterministic only',scientific_R=0)),flush=True)
