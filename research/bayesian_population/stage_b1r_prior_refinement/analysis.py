"""Nonselective paired raw/centered/conditional estimates of the existing banks."""
import json,math,time
from pathlib import Path
import numpy as np
from .common import OUT,SOURCE,CONFIG,write,sha,git,require_checks,require_budget
from .bank_reader import Reader
from .moment_oracle import normal_moment,CM_component_values
from .conditional_mc import tail_event,mean_event,integrated_tail
from .numerical_enclosures import Law,Envelope,residual_enclosure,divide_interval
from ..distributions import MixtureDraw
from ..stage_b1_prior_qualification.prior import specification,absolute_component_first
from ..stage_b1_prior_qualification.analysis import interval_row

def serializable(x):
 if isinstance(x,dict):return {str(k):serializable(v) for k,v in x.items()}
 if isinstance(x,(list,tuple,np.ndarray)):return [serializable(v) for v in x]
 if isinstance(x,(float,np.floating)):return float(x) if math.isfinite(x) else None
 if isinstance(x,np.integer):return int(x)
 return x

def physical_bounds(d,res,g):
 r=res['residual'];A={int(k):v for k,v in res['omitted_abs'].items()}
 if d.domain=='real':
  pd=MixtureDraw(d.weights,d.loc+g,d.variance,'real')
  mu=[m+g for m in res['mu']];sd=res['sd']
  aa={1:A[1]+r*abs(g),2:A[2]+2*abs(g)*A[1]+g*g*r}
 else:
  pd=MixtureDraw(d.weights,d.loc+g,d.variance,'positive')
  mu=[math.exp(g)*m for m in res['mu']];sd=[math.exp(g)*s for s in res['sd']]
  aa={k:math.exp(k*g)*A[k] for k in [1,2]}
 return pd,dict(mean=mu,sd=sd,omitted=aa)

def action_event(d,res,g,action):
 pd,b=physical_bounds(d,res,g);r=res['residual'];keep=1-r
 lo,hi=action;prob=float(pd.interval_raw(lo,hi,0));first=float(pd.interval_raw(lo,hi,1))
 C=[keep*prob,min(1.,keep*prob+r)]
 if C[0]<=0 or b['sd'][0]<=0:
  return dict(definite=0,possible=1,content=C,displacement=None,status='UNRESOLVED_BOUNDARY',prefix_content=prob)
 first_bounds=[keep*first-b['omitted'][1],keep*first+b['omitted'][1]]
 if d.domain=='positive':first_bounds[0]=keep*first
 inside=divide_interval(first_bounds,C)
 D=divide_interval([inside[0]-b['mean'][1],inside[1]-b['mean'][0]],b['sd'])
 c,eta=CONFIG['primary']['c'],CONFIG['primary']['eta']
 definite=int(C[0]>=c and D[0]>=-eta and D[1]<=eta)
 possible=int(C[1]>=c and D[0]<=eta and D[1]>=-eta)
 return dict(definite=definite,possible=possible,content=C,displacement=D,prefix_content=prob,
  prefix_displacement=float(pd.closed_interval_stats(lo,hi)['standardized_displacement']),status='DEFINITE' if definite else 'IMPOSSIBLE' if not possible else 'AMBIGUOUS')

def tail(d,res,name,cutoff,left=False):
 lo,hi=(-math.inf,cutoff) if left else (cutoff,math.inf)
 vals=[float(d.interval_raw(lo,hi,k)) for k in [0,1,2]]
 r=res['residual'];keep=1-r
 ab=math.fsum(float(w*a) for w,a in zip(d.weights,absolute_component_first(d.loc,d.variance))) if d.domain=='real' else d.mu
 absolute=-vals[1] if left and cutoff<=0 else vals[1]
 central=vals[2]-2*d.mu*vals[1]+d.mu*d.mu*vals[0]
 raw2=d.sigma*d.sigma+d.mu*d.mu
 row=dict(name=name,probability=vals[0],signed_first=vals[1],absolute_first=absolute,raw_second=vals[2],
  raw_second_share=vals[2]/raw2,absolute_first_share=absolute/ab,centered_variance_share=central/(d.sigma*d.sigma))
 a=res['omitted_abs']
 record=dict(status='REFINED_APPROXIMATION',domain=d.domain,residual=r,
  prefix_raw=dict(mean=d.mu,sd=d.sigma,variance=d.sigma*d.sigma,absolute_first=ab,raw={'2':raw2}),
  residual_bounds=dict(omitted_abs_moments_upper=a,mean_interval=res['mu'],sd_interval=res['sd'],
   second_interval=[keep*raw2,keep*raw2+a['2']],variance_interval=[res['sd'][0]**2,res['sd'][1]**2]),tail_queries=[row])
 intervals={q:interval_row(record,'tail:'+name+':'+q)[0] for q in ['probability','absolute_first_share','raw_second_share','centered_variance_share']}
 return dict(point=row,intervals=intervals,structural_fallbacks=[q for q in ['absolute_first_share','raw_second_share','centered_variance_share'] if not 0<=row[q]<=1])

def one(reader,ident):
 pop=reader.load(ident,32);d=pop.centered();p=specification(ident[1],ident[0]);g=pop.g
 risk=CONFIG['residual_risk']['K32_per_order'];res=residual_enclosure(pop,risk)
 law=Law(d);env=Envelope(law,.9,.1,res)
 if d.domain=='positive':
  centered={r:math.fsum(float(w*math.exp(r*t+.5*r*r*v)) for w,t,v in zip(d.weights,d.loc,d.variance)) for r in [1,2,3,4]}
  raw={r:math.exp(r*g)*centered[r] for r in [1,2,4]}
 else:
  centered={r:math.fsum(float(w*normal_moment(r,float(t),float(v))) for w,t,v in zip(d.weights,d.loc,d.variance)) for r in [1,2,3,4]}
  raw={r:math.fsum(math.comb(r,k)*g**(r-k)*(1 if k==0 else centered[k]) for k in range(r+1)) for r in [1,2,4]}
 cm={r:math.fsum(float(w*v) for w,v in zip(d.weights,CM_component_values(d,p,r))) for r in [1,2,4]}
 qs={q:law.q(q) for q in [.01,.05,.25,.5,.75,.95,.99]}
 qq={q:env.qbounds(q) for q in qs}
 iqr_point=qs[.75]-qs[.25];iqr=[qq[.75][0]-qq[.25][1],qq[.75][1]-qq[.25][0]]
 iqr=divide_interval(iqr,res['relative_sd']) if res['relative_sd'][0]>0 else [0,math.inf]
 numerator=[qq[.75][0]+qq[.25][0]-2*qq[.5][1],qq[.75][1]+qq[.25][1]-2*qq[.5][0]]
 denominator=[qq[.75][0]-qq[.25][1],qq[.75][1]-qq[.25][0]]
 asym=divide_interval(numerator,denominator) if denominator[0]>0 else [-1,1]
 # Intersect with the exact ordered-quantile support, explicitly recorded.
 asym=[max(-1,asym[0]),min(1,asym[1])]
 if asym[0]>asym[1]:asym=[-1,1]
 if d.domain=='positive':
  cv=divide_interval(res['sd'],res['mu']) if res['mu'][0]>0 else [0,math.inf]
  within=math.fsum(float(w*math.exp(2*t+v)*math.expm1(v)) for w,t,v in zip(d.weights,d.loc,d.variance))
  tails=[tail(d,res,'right_exp4',math.exp(4))]
  threshold=math.exp(4);action=[.5,2]
 else:
  cv=None;within=float(d.weights@d.variance)
  tails=[tail(d,res,'left_4',-4,True),tail(d,res,'right_4',4)]
  threshold=4.;action=[-2,2]
 qcenter=[law.mu+law.sigma*x for x in qq[.99]]
 joint=action_event(d,res,g,action)
 old=json.loads(Path(reader.index[tuple(ident)]['record_path']).read_text())
 return dict(id=list(ident),status='L1_CONDITIONAL_NUMERICS',K=32,original_K=pop.original_K,g=g,residual=pop.residual,
  residual_enclosure=res,weights_sum_squares=float(d.weights@d.weights),centered_moments=centered,raw_fixed32_moments=raw,
  CM_fixed32_moments=cm,historical_raw_fourth=old['prefix_raw']['raw']['4'],
  centered_mean=d.mu,centered_sd=d.sigma,positive_CV= d.sigma/d.mu if d.domain=='positive' else None,CV_bounds=cv,
  within=within,between=d.sigma*d.sigma-within,IQR_sigma=iqr_point,IQR_sigma_bounds=iqr,
  quantile_asymmetry=(qs[.75]+qs[.25]-2*qs[.5])/iqr_point,asymmetry_bounds=asym,
  asymmetry_structural_intersection='[-1,1] ordered-quantile bound',quantiles_normalized=qs,quantile_enclosures_prefix_units=qq,
  centered_tails=tails,conditional_fixed_tail_event=tail_event(qcenter,p,d.domain,threshold),
  conditional_mean_event=mean_event(res['mu'],p,d.domain,2),
  conditional_linear_tail_moments={str(k):integrated_tail(d,p,threshold,k) for k in [0,1,2]},
  fixed_action=joint,max_CDF_residual=law.max_CDF_residual,
  source_record_sha256=reader.index[tuple(ident)]['record_sha256'])

def cheap():
 require_checks()
 if not (OUT/'INPUT_AUDIT.json').exists() or not (OUT/'ORACLES.json').exists():raise RuntimeError('verified inputs/oracles required')
 attempt=OUT/'cheap'/str(time.time_ns());attempt.mkdir(parents=True)
 reader=Reader();start=time.process_time();failures=0
 lock=dict(source_commit=git('rev-parse','HEAD'),source_files={n:sha(SOURCE/n) for n in ['analysis.py','bank_reader.py','moment_oracle.py','numerical_enclosures.py','conditional_mc.py']},config_sha256=sha(SOURCE/'config.json'),N_requested=6144,new_independent_populations=0)
 write(attempt/'run-lock.json',lock)
 with (attempt/'records.jsonl').open('x') as f:
  for i,row in enumerate(reader.rows):
   if i%64==0:require_budget()
   ident=row['id']
   try:result=one(reader,ident)
   except (ArithmeticError,FloatingPointError,OverflowError,ValueError) as exc:
    result=dict(id=ident,status='UNRESOLVED',reason=repr(exc),source_record_sha256=row['record_sha256']);failures+=1
   f.write(json.dumps(serializable(result),separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
   if (i+1)%512==0:print(json.dumps(dict(completed=i+1,requested=6144,unresolved=failures,CPU_seconds=time.process_time()-start)),flush=True)
 receipt=dict(status='COMPLETE',path=str(attempt),records_sha256=sha(attempt/'records.jsonl'),N_requested=6144,N_attempted=6144,N_unresolved=failures,N_new_independent_populations=0,source_lock_sha256=sha(attempt/'run-lock.json'),CPU_seconds=time.process_time()-start)
 write(attempt/'receipt.json',receipt);write('CHEAP_COMPLETE.json',receipt);print(json.dumps(receipt),flush=True)
