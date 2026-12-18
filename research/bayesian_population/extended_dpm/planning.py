"""Read-only variance/resource planning after a sealed study; never simulates."""
import json,math,time
import numpy as np
import pandas as pd
from scipy.stats import binom
from .worker import OUT,config
from .controller import records,charge
from ..storage import verify,write_json


def floor_power(alpha,p0=.95,p1=.98,power=.8):
    for n in range(1,20001):
        k=int(binom.isf(alpha,n,p0))+1
        while k>0 and binom.sf(k-2,n,p0)<=alpha:k-=1
        while k<=n and binom.sf(k-1,n,p0)>alpha:k+=1
        achieved=float(binom.sf(k-1,n,p1)) if k<=n else 0.
        if achieved>=power:return dict(n=n,critical_successes=k,null=p0,assumed_alternative=p1,power=achieved,alpha=alpha)
    raise ArithmeticError('planning search cap')


def run():
    start=time.process_time();verify(OUT/'scientific');data=pd.DataFrame(json.loads((OUT/'scientific/rows.json').read_text()));rows=[]
    for (law,n),df in data.groupby(['law','n']):
        for target in ['joint_success','normalized_width']:
            wide=df.pivot(index='case',columns='model',values=target)
            for comparator in ['BB','DP','Strict','Dense','Trim1','Range']:
                if 'DPM' not in wide or comparator not in wide:continue
                pair=wide[['DPM',comparator]].dropna().astype(float);d=(pair.DPM-pair[comparator]).to_numpy()
                if len(d)<2:continue
                rows.append(dict(law=law,n=int(n),target=target,contrast='DPM-'+comparator,paired_cases=len(d),sample_variance=float(np.var(d,ddof=1)),constant=bool(np.ptp(d)==0),planning_status='UNRESOLVED: zero empirical variance is not zero uncertainty' if np.ptp(d)==0 else 'exploratory variance estimate; small-sample uncertainty remains'))
    pd.DataFrame(rows).to_csv(OUT/'planning-paired-variances.csv',index=False)
    forecast=json.loads((OUT/'scientific/resource-forecast.json').read_text());ledger=records();used=sum(r['CPU_seconds'] for r in ledger);casekeys={'scientific-'+r['case'] for r in json.loads((OUT/'scientific/completed-registration.json').read_text())};observed=[sum(r['CPU_seconds'] for r in ledger if r['key']==key) for key in casekeys];upper=max([forecast['case_measured_upper_forecast']]+observed)*1.5
    pointwise=floor_power(.05);family=floor_power(.05/36)
    for r in [pointwise,family]:r.update(cells=12,illustrative_policy_datasets=12*r['n'],projected_CPU_hours=12*r['n']*upper/3600,within_remaining_current_ceiling=12*r['n']*upper+used+7200<=config()['cpu_cap_seconds'])
    rec=dict(status='PLANNING ONLY; not a registered confirmatory design or authorization',best_case_all_successes_for_two_sided95_percent_lower_ge_95_percent=math.ceil(math.log(.025)/math.log(.95)),pointwise_binary_floor_test=pointwise,illustrative_36_test_Bonferroni_binary_floor=family,case_CPU_upper_with_headroom=upper,already_charged_CPU_hours=used/3600,remaining_current_CPU_hours=max(0,(config()['cpu_cap_seconds']-used)/3600),width_confirmation='effect sizes and joint floor/noninferiority criteria require a new independent design; never plug zero empirical contrast variance into a power calculation',limitations='assumed alternative .98 is illustrative, not estimated from the panel; current numerical failures/functional gaps must be resolved first; repaired fits may cost more than current failed fits; Dense bounded scores are not binomial',CPU_seconds=time.process_time()-start)
    write_json(OUT/'confirmation-feasibility.json',rec);charge(dict(key='read-only-confirmation-feasibility',exit_code=0,CPU_seconds=rec['CPU_seconds']+1));print(json.dumps(rec,indent=2))


if __name__=='__main__':run()
