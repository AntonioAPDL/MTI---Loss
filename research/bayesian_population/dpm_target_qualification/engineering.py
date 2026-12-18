"""Deterministic prior/counterexample/power evidence; no observation generator."""
import json,math,os,platform,subprocess,sys
from pathlib import Path
from dataclasses import asdict
import numpy as np
from . import model as m,moments as moments
from .common import OUT,ROOT,accounting,write_json,sha
from .counterexamples import uniform_profile,exponential_profile

def main():
 from ..extended_dpm.core import prior
 rows=[];tails=[]
 for domain in ['real','positive']:
  for name in ['original','fixed','analytical-A']:
   p=m.design_a(domain) if name=='analytical-A' else m.AnalyticalPrior(**asdict(prior(name,domain)))
   values={}
   for k in [1,2,4]:
    if domain=='positive':value=m.physical_positive_moment(k,p)
    elif k==1:value=p.center
    elif k==2:value=p.center**2+p.global_sd**2+(1+1/p.mean_precision)*m._variance_expectation(p.variance_shape,p.variance_scale,p,lambda v:v)
    else:value=m._variance_expectation(p.variance_shape,p.variance_scale,p,lambda v:p.center**4+6*p.center**2*(p.global_sd**2+(1+1/p.mean_precision)*v)+3*(p.global_sd**2+(1+1/p.mean_precision)*v)**2)
    values[str(k)]=value
   rows.append(dict(name=name,domain=domain,parameters=asdict(p),raw_moments=values,statistical_qualification='NOT RUN'))
   if domain=='positive':
    for threshold in [math.exp(-2),math.exp(2),math.exp(4)]:
     vals={str(k):m._variance_expectation(p.variance_shape,p.variance_scale,p,lambda v:moments.raw_interval(threshold,math.inf,p.center,p.global_sd**2+(1+1/p.mean_precision)*v,k,'positive')) for k in [0,1,2]}
     tails.append(dict(name=name,threshold=threshold,tail_raw_contributions=vals,interpretation='unconditional base predictive, not a random-population quantile'))
 conditional=[]
 for domain in ['real','positive']:
  p=m.design_a(domain)
  for g in [-1.,1.]:
   for z in [-2.,2.]:
    for n in [1,2,10]:
     x=[z]*n;k,loc,a,b=m.cluster_posterior(x,g,p)
     rec=dict(domain=domain,g=g,z=z,n=n,posterior_center=loc,kappa=k,IG_shape=a,IG_rate=b,posterior_mean_variance=m._variance_expectation(a,b,p,lambda v:v),center_weight_on_global=p.mean_precision/k)
     if domain=='positive':rec['predictive_moments']={str(k):m.physical_positive_moment(k,p,g,x) for k in [1,2,4]}
     conditional.append(rec)
 examples=dict(uniform=[uniform_profile(e) for e in [0,.01,.001,.0001]],exponential=[dict(regime=regime,**exponential_profile(e,e**(-power))) for regime,power in [('second-moment',.5),('mean',1.)] for e in [.01,.001,.0001]],exponential_limit=exponential_profile())
 write_json(OUT/'prior-integrals.json',dict(priors=rows,tails=tails,conditional=conditional,scope='Deterministic quadrature only; no physical plausibility thresholds or stochastic model qualification'))
 write_json(OUT/'counterexamples.json',examples)
 power=[]
 for comparisons in [1,12,36]:
  for sides in [1,2]:
   alpha=.05/(comparisons*sides);n=math.ceil(math.log(alpha)/math.log(.95))
   power.append(dict(comparisons=comparisons,sides=sides,all_success_R_needed=n,lower_limit_at_R16=alpha**(1/16),alpha_per_tail=alpha,meaning='best possible all-success lower limit; not expected-power calculation'))
 write_json(OUT/'power-feasibility.json',dict(rows=power,paired_confirmatory_power='NOT DESIGNED: no independent pilot discordance, paired width variance or justified scientific margins; no stochastic phase approved',old_16_of_16_two_sided_95_lower=.025**(1/16)))
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,ax=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
 u=examples['uniform'][1:];ax[0].plot([r['epsilon'] for r in u],[r['critical_allowance'] for r in u],'o-',label='perturbed critical allowance');ax[0].axhline(0,color='k',ls='--',label='limit law: critical allowance 0');ax[0].set(xscale='log',xlabel='density perturbation epsilon',ylabel='critical allowance',title='Tied free optima: discontinuity');ax[0].legend(fontsize=7)
 for reg in ['second-moment','mean']:
  rr=[r for r in examples['exponential'] if r['regime']==reg];ax[1].plot([r['epsilon'] for r in rr],[r['price'] for r in rr],'o-',label=reg+' contamination')
 ax[1].axhline(examples['exponential_limit']['price'],color='k',ls='--',label='uncontaminated exponential');ax[1].set(xscale='log',xlabel='contamination epsilon (TV upper bound)',ylabel='width price in declared units',title='Density convergence is insufficient');ax[1].legend(fontsize=7)
 dest=Path(__file__).parent/'figures';dest.mkdir(exist_ok=True);fig.savefig(dest/'deterministic-counterexamples.pdf');fig.savefig(dest/'deterministic-counterexamples.png',dpi=160);plt.close(fig)
 configs=dict(author_scope='theory and engineering only',stochastic_authorized=False,stochastic_CPU_hours=0,engineering_cap_CPU_hours=2,primary='analytical-A',candidate_status='analytical definition only; practical/model/sampler qualification NOT RUN',models={d:asdict(m.design_a(d)) for d in ['real','positive']},protocol_sha256=sha(Path(__file__).parent/'PROTOCOL.md'),amendment01_sha256=sha(Path(__file__).parent/'SCOPE_AMENDMENT_01.md'),amendment02_sha256=sha(Path(__file__).parent/'SCOPE_AMENDMENT_02.md'),default_changed=False)
 write_json(OUT/'config.json',configs)
 environment=dict(host=platform.node(),platform=platform.platform(),python=sys.version,executable=sys.executable,packages=subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True),compiler=subprocess.check_output(['g++','--version'],text=True),tex=subprocess.check_output(['pdflatex','--version'],text=True),threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']},scheduler='none of sbatch/srun/qsub/bsub discovered; no local scientific execution permission',BLAS=np.__config__.CONFIG)
 write_json(OUT/'environment.json',environment)
 print(json.dumps(dict(prior_rows=len(rows),conditional_rows=len(conditional),counterexample_rows=11,scientific_datasets=0)),flush=True)
if __name__=='__main__':
 with accounting('deterministic-analytical-evidence'):main()
