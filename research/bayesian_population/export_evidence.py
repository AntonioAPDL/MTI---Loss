"""Deterministic compact export from archived engineering evidence; never fit."""
import argparse,csv,hashlib,json,re,subprocess
from pathlib import Path
import numpy as np
from .native import ROOT,workdir
from .storage import sha,source_hashes,canonical
from .populations import FUNCTIONAL,OPERATIONAL


def export(destination):
    w=workdir();out=Path(destination);out.mkdir(parents=True,exist_ok=True)
    c=json.loads(Path(__file__).with_name('config.json').read_text())
    used={}
    def read(name):
        p=w/name;used[name]=sha(p);return json.loads(p.read_text())
    def table(name,rows):
        fields=list(dict.fromkeys(k for row in rows for k in row))
        with (out/name).open('w',newline='') as f:
            writer=csv.DictWriter(f,fields);writer.writeheader();writer.writerows(rows)
    b=read('engineering-benchmark-v3/benchmark.json')
    table('benchmark.csv',[{k:v for k,v in r.items() if k not in ['diagnostics','solver_results']} for r in b])
    rows=[]
    for r in read('chain-extensions/results.json'):
        for d in r['diagnostics']['variables']:
            rows.append(dict(law=r['law'],n=100,retained=r['retained'],chains=r['chains'],state_passed=r['state_passed'],**d))
    table('chain_diagnostics.csv',rows)
    rows=[]
    for r in read('K40/results.json'):
        rows.append({k:v for k,v in r.items() if k not in ['diagnostics','target_width_timing_subset']})
    table('K40.csv',rows)
    rows=[]
    for variant in ['primary','stronger','weaker']:
        for domain in ['real','positive']:
            r=read(f'prior-bp-dev-2/{variant}-{domain}.json');q=np.array([v['Q999'] for v in r['rows']]);t=np.array([v['tail_first_moment'] for v in r['rows']])
            rows.append(dict(variant=variant,domain=domain,draws=r['draws'],moment1=r['analytic_predictive_moments']['1'],
                             moment2=r['analytic_predictive_moments']['2'],moment4=r['analytic_predictive_moments']['4'],
                             Q999_p05=np.quantile(q,.05),Q999_median=np.median(q),Q999_p95=np.quantile(q,.95),
                             tail_first_moment_median=np.median(t),tail_first_moment_p95=np.quantile(t,.95)))
    table('prior_summary.csv',rows)
    table('sbc_ranks.csv',read('sbc/ranks.json'))
    rehearsal=read('engineering-rehearsal-release/results.json')
    table('rehearsal.csv',[dict(model=r['model'],seed=r['seed'],draws=r['posterior_draws'],path_rows=r['path_rows'],**r['quality']) for r in rehearsal])
    tests=w/'release-tests.log';used['release-tests.log']=sha(tests)
    names=re.findall(r'^(test_\w+) \(__main__\.(\w+)\.\1\) \.\.\. ok$',tests.read_text(),re.M)
    if 'Ran 21 tests' not in tests.read_text() or not tests.read_text().rstrip().endswith('OK') or len(names)!=21:
        raise RuntimeError('final independent suite not fully passed; refusing misleading export')
    matrix=[dict(check=n,group=g,status='PASS',source='release-tests.log',scope='engineering fixture; not study performance') for n,g in names]
    matrix += [dict(check='all_14_population_moments',group='quadrature',status='PASS',source='oracle-checks.json',scope='analytic generator/oracle comparison'),
               dict(check='K20_target_mixing',group='posterior',status='UNRESOLVED',source='chain-extensions/results.json',scope='n100 state gate fails even at 8000/chain; full W/price/q not passed'),
               dict(check='DP_functional_refinement',group='numerics',status='UNRESOLVED',source='engineering-rehearsal/results.json',scope='original 1000-draw fixture max scaled change .4961605194'),
               dict(check='K40_target_stability',group='posterior',status='UNRESOLVED',source='K40/results.json',scope='state diagnostics fail; timing subset insufficient for W/price/q'),
               dict(check='development_and_confirmation',group='scientific',status='NOT EVALUATED',source='engineering_gate.json',scope='author resource decision; R=0')]
    table('test_matrix.csv',matrix)
    read('oracle-checks.json');read('engineering-rehearsal/results.json')
    gate=read('engineering_gate.json');(out/'engineering_gate.json').write_text(json.dumps(gate,indent=2)+'\n')
    table('functional_results.csv',[dict(phase=phase,law=law,n=n,model=model,eta=.1,R=0,available=0,
             status='NOT EVALUATED',planned_R=32 if phase=='development' else 'unselected (400 or 800)',
             L_error='',U_error='',width_MAE='',price_error='',width_coverage='',CI_length='',reason='engineering/resource gates closed')
             for phase in ['development','confirmation'] for law in FUNCTIONAL
             for n in ([100,500] if phase=='development' else [500]) for model in ['BB','DP','DPM']])
    table('operational_results.csv',[dict(phase=phase,law=law,method=method,n=500,R=0,available=0,status='NOT EVALUATED',
             joint='',content='',mean='',joint_lower='',width_mean='',width_median='',width_p90='',width_p99='',
             paired_width='',paired_reliability='',fallbacks='',reason='engineering/resource gates closed')
             for phase in ['development','confirmation'] for law in OPERATIONAL for method in c['confirmation']['primary_methods']])
    commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    config_hash=hashlib.sha256(canonical(c)).hexdigest()
    claims=[('C1','mathematics','verified','Independent LP/quadrature/conditional checks pass','21 engineering tests; oracle checks','No theorem of nonregular posterior calibration'),
            ('C2','proper priors','narrowed','Finite analytic first/second/fourth moments; positive fourth moment remains large','768 prior draws total','Proper and finite does not imply scientifically elicited or tail-accurate'),
            ('C3','DPM posterior','blocked','n100 state convergence and K40 target checks unresolved','4 base fits; 6 extensions; 2 K40 fits','No validated K20 posterior functional inference'),
            ('C4','direct DP','blocked','Conjugacy/Beta identities pass; optimizer refinement unresolved','3000 fixed-interval draws; original 1000-draw path fixture','DP residual moments do not bound endpoint instability'),
            ('C5','functional inference','not evaluated','No width/price/endpoint error or coverage estimates','R=0 in all 8 laws','No DPM vs BB or DP superiority evidence'),
            ('C6','operational protection','not evaluated','No joint reliability or paired width estimates','R=0 in all 42 method-law cells','No DPM vs BB/DP/Strict/Dense gain, noninferiority or floor claim'),
            ('C7','resources','narrowed','1.31--5.65 hours per full path forecast','16 timed solves per 4 fixtures','Forecast; not measured full panel or approved CPU allocation'),
            ('C8','preservation','verified','Tracked paper/run16 bytes match protected map','all protected files','No new main-paper scientific revision')]
    table('claim_evidence.csv',[dict(claim_id=i,target=t,scope='engineering extension',cell='all relevant cells',method='BB/DP/DPM',
              denominator=d,effect_or_CI='',gate=s,status=s,result=r,source='test_matrix.csv; benchmark.csv; chain_diagnostics.csv; prior_summary.csv; engineering_gate.json',
              config_sha256=config_hash,code_commit=commit,caveat=v) for i,t,s,r,d,v in claims])
    (out/'provenance.json').write_text(json.dumps(dict(engine_commit=commit,config_sha256=config_hash,source_hashes=source_hashes(),
              evidence_sources=used,seeds=c['seeds'],scientific_R=0,confirmation_lock=False),indent=2)+'\n')
    return out


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('destination',type=Path);a=ap.parse_args();print(export(a.destination))
