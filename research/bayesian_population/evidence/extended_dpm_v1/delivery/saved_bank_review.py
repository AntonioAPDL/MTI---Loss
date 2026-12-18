"""Retrospective summaries from saved diagnostics; no sampling or new fitting."""
import csv,json,hashlib,time,sys,argparse
from pathlib import Path
import numpy as np
import pandas as pd
from research.bayesian_population.populations import truth
from research.bayesian_population.storage import sha
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--work',type=Path,required=True,help='Extracted archive work directory or original edpm1 root')
parser.add_argument('--output',type=Path,required=True,help='New JSON path; existing outputs are never overwritten')
args=parser.parse_args()
o=args.work;dest=args.output
if dest.exists():raise RuntimeError('refusing to replace an existing review')
dest.parent.mkdir(parents=True,exist_ok=True)
rows=list(csv.DictReader((o/'report/scientific_cases.csv').open()))
val=lambda s: 1. if s=='True' else 0. if s=='False' else float(s)
dpm=[r for r in rows if r['model']=='DPM' and r['n']=='100']
failed=[r for r in dpm if val(r['posterior_approved']) and not val(r['joint_success'])]
assert len(failed)==10
chosen=[(r,'approved_failure') for r in failed]
for law in sorted({r['law'] for r in failed}):
 for approved in [True,False]:
  group=sorted([r for r in dpm if r['law']==law and bool(val(r['posterior_approved']))==approved and val(r['joint_success'])],key=lambda r:int(r['index']))
  if group:chosen.append((group[0],'first_approved_success' if approved else 'first_backup_success'))
reg={r['case']:r for r in json.loads((o/'scientific/completed-registration.json').read_text())}
start=time.process_time();out=[]
for row,selection in chosen:
 case=row['case'];r=reg[case];d=o/'scientific/cases'/case/'prediction'
 pred=json.loads((d/'prediction.json').read_text())['models'][0]
 multiplier=r['metadata']['multiplier'];mu,sd=truth(r['law'],np.array([0.]))[2:]
 mu=float(mu*multiplier);sd=float(sd*multiplier)
 rec=dict(case=case,law=r['law'],index=r['index'],selection=selection,status=row['status'],
          true_content=val(row['true_content']),true_displacement=val(row['true_standardized_displacement']),
          true_mu=mu,true_sigma=sd,multiplier=multiplier,
          attempts=pred.get('attempts',[]),posterior_banks={},
          prediction_sha256=sha(d/'prediction.json'))
 x=np.load(d/'data.npy',allow_pickle=False)
 rec.update(observations_file_sha256=sha(d/'data.npy'),sample_mu_error_true_SD=float((x.mean()-mu)/sd),sample_SD_over_true_SD=float(np.std(x,ddof=1)/sd))
 for bank in ['search','check']:
  p=d/'DPM'/bank/'diagnostics/raw/diagnostic_input.csv'
  if not p.exists():continue
  frame=pd.read_csv(p,usecols=['chain','iteration','mu','sigma'])
  assert len(frame)==32000 and frame.chain.nunique()==4
  a=frame.mu.to_numpy();b=frame.sigma.to_numpy()
  rec['posterior_banks'][bank]=dict(draws=len(frame),input_sha256=sha(p),
    mu_error_in_true_SD_quantiles=np.quantile((a-mu)/sd,[.025,.5,.975]).tolist(),
    sigma_ratio_quantiles=np.quantile(b/sd,[.025,.5,.975]).tolist(),
    mu_truth_inside_descriptive95=bool(np.quantile(a,.025)<=mu<=np.quantile(a,.975)),
    sigma_truth_inside_descriptive95=bool(np.quantile(b,.025)<=sd<=np.quantile(b,.975)))
 out.append(rec)
summary=dict(schema='mti-edpm-posthoc-saved-bank-review/1',
 scope='Retrospective explanatory subset: all ten approved n100 failures, plus first-index approved/backup successes within their laws when available. Not independent validation or causal isolation. Quantiles describe dependent saved draws; no IID precision or calibrated coverage claim.',
 inputs=dict(cases_sha256=sha(o/'report/scientific_cases.csv'),registration_sha256=sha(o/'scientific/completed-registration.json')),
 script_sha256=sha(Path(__file__)),scoring_source_sha256=sha(Path(sys.modules[truth.__module__].__file__)),cases=out,CPU_seconds=time.process_time()-start)
data=json.dumps(summary,sort_keys=True,indent=2,allow_nan=False)+'\n'
with dest.open('x') as f:f.write(data)
for r in out:
 b=r['posterior_banks'].get('check',r['posterior_banks'].get('search'))
 print(r['law'],r['index'],r['selection'],'true_d',round(r['true_displacement'],6),
       'q',[(a.get('q_lower'),a.get('approved')) for a in r['attempts']],
       'mu_err95',None if b is None else [round(x,4) for x in b['mu_error_in_true_SD_quantiles']],
       'sd_ratio95',None if b is None else [round(x,4) for x in b['sigma_ratio_quantiles']])
print('CPU_seconds',summary['CPU_seconds'],'cases',len(out),str(dest))
