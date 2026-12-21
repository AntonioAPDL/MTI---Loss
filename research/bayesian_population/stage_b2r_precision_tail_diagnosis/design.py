"""Truth-only action design and prospective cost/scope registration."""
import math,time
import numpy as np
from scipy.special import ndtri
from .common import OUT,SOURCE,read,write,sha,git,accounting
from .engineering import fixture,NUMERICAL
from .emissions import emit
from ..stage_b2_posterior_tail_diagnosis.posterior import Sampler
from ..stage_b2_posterior_tail_diagnosis.fixtures import truth_linear

def action_design(domain):
 d=6. if domain=='real' else 2.5;t=d/2 if domain=='real' else math.exp(d/2)
 body=dict(weights=[1.],theta=[0.],variance=[1.]);mixture=dict(weights=[.99,.01],theta=[0.,d],variance=[1.,.25]);main=[-2.,2.] if domain=='real' else [math.exp(-2),math.exp(2)]
 candidates=[]
 for low in np.linspace(-2.6,-1.7,19):
  for high in np.linspace(1.7,2.6,19):
   action=[float(low),float(high)] if domain=='real' else [math.exp(low),math.exp(high)]
   B=truth_linear(body,domain,t,action);M=truth_linear(mixture,domain,t,action)
   if B['content']>.91 and M['content']>.91 and B['q'] and not M['q']:
    margin=min(.1-abs(B['displacement']),abs(M['displacement'])-.1,B['content']-.9,M['content']-.9)
    candidates.append((margin,action,B,M))
 if not candidates:raise RuntimeError('No informative truth-designed action in prospectively stated analytic menu')
 best=max(candidates,key=lambda r:r[0]);assert best[0]>.001
 return dict(threshold=t,main_action=main,informative_action=best[1],selection='Analytic known-law grid low[-2.6,-1.7], high[1.7,2.6], 19x19; maximize minimum distance to c=.9 / eta=.1, body feasible and mixture mean-infeasible. No data/posterior outcomes.',margin=best[0],body_informative=best[2],mixture_informative=best[3],body_main=truth_linear(body,domain,t,main),mixture_main=truth_linear(mixture,domain,t,main))
def draft():
 p=read(OUT/'PROFILE.json');actions={d:action_design(d) for d in ['real','positive']};master=202612207319
 cfg=dict(stage='B.2R-v1',base='d1ff7e2c12de9a91dee8a9364b062eb9fce98a13',model='target-analytical-A-v1',master_seed=master,
  budget=dict(total_CPU_seconds=230400,initial_CPU_seconds=21600,delivery_reserve_seconds=23040,workers=8,threads=1,AS_per_worker_bytes=1073741824,disk_bytes=12884901888),numerical=NUMERICAL,
  sampler=dict(warmup=512,stride=2,inner=4,checkpoints=[1024,2048,3072],chunk_states=128,chains=4,max_sweeps_per_chain=6656),
  precision=dict(rhat=1.01,ess=400,CDF_MCSE=.01,CDF_levels=[.05,.5,.95],mu=.01,M2_relative=.02,tail_M2_relative=.02,tail_mass=.001,content=.001,tail_M1=.01,A=.01,SD=.01,displacement=.002,q=.005,ambiguity=.001,g=.02),
  SBC=dict(n=50,replicates_per_domain=32,targets=['mu','M2','SD','tail_mass','tail_M2','content','displacement','score'],rank_draws=32,rank_spacing_outer_states=64,per_chain_draws=8,family_alpha=.05,power_repetitions=2048,power_min=.8,alternatives=[[.15,.15],[15.,15.],[1.,12.],[12.,1.]],missing_allowed=0,ambiguous_allowed=0,dependence='Approximate MCMC SBC. Eight first-inner genuine draws/chain spaced64 stored states (=128 sweeps), plus lag32/64/128 correlation and 16-draw spacing128 sensitivity. No pseudoreplication or RB ranks.'),
  mechanisms=dict(n=100,domains=['real','positive'],cells=['body-only','tail0','tail1','tail3'],replicates_per_cell=4,epsilon=.01,body_variance=1.,remote_variance=.25,separation=dict(real=6.,positive=2.5),oracle_replicate=0,skip_redundant_body_oracle=True,ordinary_datasets=32,additional_oracle_fits=6,BB_draws=8192,BB_max_draws=32768,BB_checkpoints=[8192,16384,32768],scientific_M2_relative_margin=.10,scientific_tail_mass_absolute_margin=.005,tail_share='descriptive only, no primary claim',actions=actions),
  scope=dict(Q='All eight fixtures, both domains. R1 target/numerics and R2 exploration plus expectation/distribution gates must PASS. Event q is separately qualified per-action; optional unresolved q is not a blocker for continuous/rank claims.',SBC='All 64 datasets retained; eight rank targets per domain, no missing/ambiguous permitted for family PASS. Rank-specific precision/exploration required, not redundant raw or RB mean precision. Nonpassing family closes corresponding mechanism science; no success-only filtering.',mechanism='Both domain R2 and all primary SBC families required. Per-target computational status separate from scientific error. q precision separate and required for any approval/false-confidence claim.',prior='NOT ESTABLISHED',B3='NOT RUN',main_manuscript='unchanged'))
 cases=[('real','tiny',4),('positive','tiny',4),('positive','central',8),('real','remote',25),('real','central',50),('positive','central',50),('real','remote',100),('positive','remote',100)];hold=[]
 for i,(domain,kind,n) in enumerate(cases):
  if kind=='tiny':z=np.array([-.45,-.05,.25,1.45 if domain=='real' else .95]);y=z if domain=='real' else np.exp(z)
  else:
   y=fixture(domain,n,kind=='remote');z=y if domain=='real' else np.log(y);z=z+.013*np.sin(np.arange(n)+1);y=z if domain=='real' else np.exp(z)
  sbc_action=[-1.6,1.6] if domain=='real' else [math.exp(-1.6),math.exp(1.6)];ad=actions[domain]
  hold.append(dict(id='B2R-Q-'+str(i)+'-'+domain,phase='qualification',domain=domain,kind=kind,n=n,data=y.tolist(),threshold=2. if domain=='real' else math.exp(1),actions=[sbc_action,ad['main_action'],ad['informative_action']],with_score=True))
 cfg['qualification']=hold
 cfg['SBC'].update(missing_allowed=2,ambiguous_allowed=2,lag64_abs_warning=.1,lag64_abs_gate=.2)
 cfg['scope']['SBC']='All64 datasets retained. At most2 missing+ambiguous ranks per target/domain (6.25%) allowed only if full32 worst-case KS sensitivity still passes; no replacement/qualified-only null test. Target/exploration precision required, not redundant arithmetic-mean precision. All16 families required for mechanisms; approximate MCMC limits explicit.'
 # Menu-specific timing on the exact predeclared profile families, no holdouts.
 menu=[]
 for domain in ['real','positive']:
  ad=actions[domain]
  for n,count in [(50,1),(100,2),(100,3)]:
   sam=Sampler(fixture(domain,n,True),domain,202612204713,2)
   for _ in range(8):sam.step()
   menu_actions=hold[0 if domain=='real' else 1]['actions'] if count==3 else ([ad['main_action'],ad['informative_action']] if count==2 else [hold[0 if domain=='real' else 1]['actions'][0]])
   start=time.process_time()
   for i in range(20):sam.step();emit(sam,818927,ad['threshold'],menu_actions,4,NUMERICAL,True)
   cost=(time.process_time()-start)/20;menu.append(dict(domain=domain,n=n,actions=count,combined_sweep_plus_output_CPU=cost))
 cfg['menu_profile']=menu
 maxsweep={n:max(r['sweep_CPU'] for r in p['rows'] if r['n']==n) for n in [8,50,100]}
 maxemit={1:max(r['schedules'][-1]['CPU_per_output'] for r in p['rows']),2:max(r['combined_sweep_plus_output_CPU']-maxsweep[100] for r in menu if r['actions']==2),3:max(r['combined_sweep_plus_output_CPU']-maxsweep[100] for r in menu if r['actions']==3)}
 def predicted(n,menus=1):
  sweep=maxsweep[8 if n<=8 else 50 if n<=50 else 100]
  return 4*(6656*sweep+3072*maxemit[menus])*1.10+20
 q=sum(predicted(r['n'],3) for r in hold);sbc=64*predicted(50);mechanism=38*predicted(100,2);total=q+sbc+mechanism+max(600,sum(r['CPU_seconds'] for r in __import__(__package__+'.common',fromlist=['ledger']).ledger()))+23040
 cfg['projection']=dict(Q_CPU_seconds=q,SBC_CPU_seconds=sbc,mechanism_CPU_seconds=mechanism,delivery_reserved_seconds=23040,total_conservative_CPU_seconds=total,total_conservative_CPU_hours=total/3600,method='Max matched sweep and menu costs, all scheduled extensions in every fit; 10% CPU inflation +20 seconds/fit diagnostics/startup/I-O; no early-stop savings assumed. Tiny n/25 conservatively costed at n8/n50. Four chains per fit. Six nonredundant oracle fits.')
 cfg['job_caps']={str(n)+'-'+str(m):int(math.ceil(predicted(n,m)*1.15+64)) for n in [4,8,25,50,100] for m in [1,2,3]}
 if total>64*3600:raise RuntimeError('Whole-workflow maximum projection exceeds64h; do not lock/launch')
 (SOURCE/'config.json').write_text(__import__('json').dumps(cfg,indent=2,sort_keys=True)+'\n');write('DESIGN_AND_PROJECTION.json',dict(status='PASS',source_commit=git('rev-parse','HEAD'),config_SHA256=sha(SOURCE/'config.json'),projection=cfg['projection'],actions=actions,menu_profile=menu));print(__import__('json').dumps(cfg['projection']),flush=True)
if __name__=='__main__':
 with accounting('B2R-truth-design-and-menu-cost-projection'):draft()
