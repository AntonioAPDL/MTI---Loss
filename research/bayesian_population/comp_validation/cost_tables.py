"""Read-only derived evidence tables; no sampling or gap filling."""
import csv,json
from pathlib import Path
from .resources import directory

def write_cost_tables(destination):
    w=directory();out=Path(destination)
    weighted=json.loads((w/'weighted-cost-v3/results.json').read_text());full=json.loads((w/'fullpaths-v2/results.json').read_text());decision=json.loads((w/'decision-cost/results.json').read_text());operational=json.loads((w/'operational/results.json').read_text());old=list(csv.DictReader(open('research/bayesian_population/evidence/benchmark.csv')))
    components=[]
    for model in ['BB','DP','DPM']:
     for law in ['normal','heavy']:
      if model!='DPM':
       r=next(x for x in weighted if x['model']==model and x['law']==law);factor=1000/64*(2 if model=='DP' else 1)
       fit=r['fit_cpu']*factor;extraction=r['extraction_cpu']*factor
      else:
       fit=float(next(x for x in old if x['law']==law and x['n']=='500')['fit_cpu_seconds']);extraction=next(x['cpu_seconds'] for x in full if x['law']==law and x['n']==500 and x['draws']==4000)
      components.append(dict(target='functional',model=model,law_proxy=law,fit_CPU_s=fit,extraction_CPU_s=extraction,q_CPU_s=0,independent_banks=1,kind='mechanical projection' if model!='DPM' else 'measured fit and extraction from same fixture in separate runs',includes_DP_refinement=model=='DP',qualified_study_cost=False))
     if model!='DPM':
      zz=[r for r in operational if r.get('model')==model and 'bank' in r]
      for case in ['ordinary','remote_tail']:
       z=[r for r in zz if r['case']==case];components.append(dict(target='operational',model=model,law_proxy=case,fit_CPU_s=sum(r['fit_cpu'] for r in z),extraction_CPU_s=0,q_CPU_s=sum(r['reference_cpu'] for r in z),independent_banks=2,kind='two full measured768 banks;direct q retained',includes_DP_refinement=False,qualified_study_cost=False))
     else:
      qproxy=next(r for r in operational if r.get('case')=='saved heavy DPM')['cached_wall']*4000/64*2
      for law in ['normal','heavy']:
       fit=next(r['fit_CPU_s'] for r in components if r['target']=='functional' and r['model']=='DPM' and r['law_proxy']==law)
       r=next(r for r in decision if r['law']==law)
       components.append(dict(target='operational',model=model,law_proxy=law,fit_CPU_s=fit*2,extraction_CPU_s=r['cpu_seconds']*4000/64*2,q_CPU_s=None,q_wall_cached_proxy_s=qproxy,q_wall_reference_proxy_s=next(r for r in operational if r.get('case')=='saved heavy DPM')['reference_wall']*4000/64*2,independent_banks=2,kind='mechanical extrapolation;DPM cache wall proxy separate fromCPU;state/target validation fails',includes_DP_refinement=False,qualified_study_cost=False))
    def write(name,rows):
     fields=list(dict.fromkeys(k for r in rows for k in r))
     with (out/name).open('w',newline='') as f:
      writer=csv.DictWriter(f,fields,lineterminator='\n');writer.writeheader();writer.writerows(rows)
    write('cost_components.csv',components)
    rows=[]
    for target,counts in [('functional',{'development':512,'confirmation_reduced':3200,'confirmation_full':6400}),('operational',{'development':192,'confirmation_reduced':9000,'confirmation_full':18000})]:
     for model in ['BB','DP','DPM']:
      zz=[r for r in components if r['target']==target and r['model']==model]
      for phase,N in counts.items():
       for scenario,factor in [('no_retry',1),('one_full_repeat',2),('sequential_extensions_upper_proxy',15)] if model=='DPM' else [('no_retry',1),('one_full_repeat',2)]:
        vals=[(r['fit_CPU_s']+r['extraction_CPU_s']+(r['q_CPU_s'] or 0))*N*factor/3600 for r in zz]
        rows.append(dict(phase=phase,target=target,model=model,datasets_per_model=N,scenario=scenario,mechanical_CPU_hours_min=min(vals),mechanical_CPU_hours_max=max(vals),q_CPU_missing=model=='DPM' and target=='operational',basis='two fixed engineering proxies only;not a bound across laws',MC_quality_qualified=False,run_enabled=False,qualified_cost='NOT ESTIMABLE' if model=='DPM' else 'NOT STUDY VALIDATED',notes='DPfunctional includescoarse+fine;operational two banks;MCMC15xproxy overestimatesfit relative9.5xbutdoesnotboundfailedmixing'))
    write('cost_estimate.csv',rows)
