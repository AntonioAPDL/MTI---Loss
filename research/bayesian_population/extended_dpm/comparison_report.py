"""Exploratory AFTER-seal summaries; never imported by fitting code."""
import json
import numpy as np
import pandas as pd
from scipy.stats import beta,t


def binary_interval(successes,n,alpha=.05):
    return (0. if successes==0 else float(beta.ppf(alpha/2,successes,n-successes+1)),1. if successes==n else float(beta.ppf(1-alpha/2,successes+1,n-successes)))


def export(source,dest):
    p=source/'rows.json'
    if not p.exists():
        (dest/'scientific_status.json').write_text(json.dumps(dict(status='NOT RUN',evidence=[json.loads(q.read_text()) for q in source.glob('*NOT_RUN.json')]),indent=2)+'\n');return
    data=pd.DataFrame(json.loads(p.read_text()));data.to_csv(dest/'scientific_cases.csv',index=False);rows=[];pairs=[]
    data.groupby(['law','n','model','status'],dropna=False).size().rename('cases').reset_index().to_csv(dest/'scientific_status_counts.csv',index=False)
    latent=data.copy();latent['latent_stratum']=np.where(latent.latent_count<0,'not applicable',np.where(latent.latent_count==0,'zero represented rare-component observations','one or more represented rare-component observations'))
    latent.groupby(['law','n','model','latent_stratum'],dropna=False).agg(cases=('case','count'),available=('available','sum'),joint_success=('joint_success','mean'),normalized_width=('normalized_width','mean')).reset_index().to_csv(dest/'scientific_latent_strata_descriptive.csv',index=False)
    for (law,n,model),df in data.groupby(['law','n','model']):
        row=dict(law=law,n=int(n),model=model,replications=len(df),available=int(df.available.sum()))
        for field in ['joint_success','content_success','mean_success']:
            a=df[field].dropna().astype(float).to_numpy()
            if not len(a):continue
            mean=float(a.mean());binary=bool(np.isin(a,[0,1]).all() and model!='Dense')
            if binary:lo,hi=binary_interval(int(a.sum()),len(a));kind='exact pointwise binomial95%'
            else:e=np.sqrt(np.log(40)/(2*len(a)));lo,hi=max(0,mean-e),min(1,mean+e);kind='bounded Hoeffding95%'
            row.update({field:mean,field+'_lower':lo,field+'_upper':hi,field+'_uncertainty':kind})
        for field in ['normalized_width','posterior_approved','fallback','functional_available','functional_qualified','functional_case_gate_passed','posterior_predictive_CDF_discrepancy','CPU_seconds','L_error','U_error','width_error','tilt_error','price_error','L_credible_cover','U_credible_cover','width_credible_cover','tilt_credible_cover','price_credible_cover','L_unique_fraction','U_unique_fraction','L_near_observation_fraction','U_near_observation_fraction']:
            if field in df:
                a=df[field].dropna().astype(float)
                if len(a):
                    row[field+'_mean']=float(a.mean());row[field+'_available']=len(a)
                    if field.endswith('_error'):row[field+'_MAE']=float(abs(a).mean());row[field+'_RMSE']=float(np.sqrt(np.mean(a*a)))
        rows.append(row)
    for (law,n),df in data.groupby(['law','n']):
        for comparator in ['BB','DP','Strict','Dense','Trim1','Range']:
            for field in ['joint_success','normalized_width']:
                wide=df.pivot(index='case',columns='model',values=field)
                if 'DPM' not in wide or comparator not in wide:continue
                pair=wide[['DPM',comparator]].dropna().astype(float);d=(pair.DPM-pair[comparator]).to_numpy()
                if not len(d):continue
                mean=float(d.mean());lo=hi=None;kind='unresolved constant contrast'
                if field=='joint_success' and comparator!='Dense' and np.isin(pair.to_numpy(),[0,1]).all():
                    # Bound both discordance probabilities; Bonferroni gives
                    # coverage>=95% for their difference, including zero events.
                    lp,up=binary_interval(int((d==1).sum()),len(d),.025);lm,um=binary_interval(int((d==-1).sum()),len(d),.025);lo,hi=lp-um,up-lm;kind='conservative exact paired discordance95%'
                elif len(d)>1 and np.std(d,ddof=1)>0:
                    e=float(t.ppf(.975,len(d)-1)*np.std(d,ddof=1)/np.sqrt(len(d)));lo,hi=mean-e,mean+e;kind='descriptive paired Student95%'
                pairs.append(dict(law=law,n=int(n),contrast='DPM-'+comparator,target=field,paired_cases=len(d),mean=mean,lower=lo,upper=hi,uncertainty=kind,exploratory=True))
    pd.DataFrame(rows).to_csv(dest/'scientific_cells.csv',index=False);pd.DataFrame(pairs).to_csv(dest/'scientific_paired.csv',index=False)
