"""Read-only engineering export/report; never fits, samples or fills gaps."""
import csv,json,re,shutil,subprocess
from pathlib import Path
import numpy as np
from .resources import directory,config
from ..storage import sha

PACKAGE=Path(__file__).resolve().parents[1]


def collect(destination):
    w=directory();out=Path(destination);out.mkdir(parents=True,exist_ok=True);lineage={}
    def read(name,required=True):
        p=w/name
        if not p.exists():
            if required:raise RuntimeError('missing evidence; report never regenerates it: '+name)
            return None
        lineage[name]=sha(p);return json.loads(p.read_text())
    def table(name,rows):
        fields=list(dict.fromkeys(k for r in rows for k in r))
        with (out/name).open('w',newline='') as f:
            wr=csv.DictWriter(f,fields,lineterminator='\n');wr.writeheader();wr.writerows(rows)
    comparison=read('compare/results.json');table('backend_comparison.csv',comparison)
    final=read('final-parity-v3/results.json');table('final_parity.csv',final)
    table('full_paths.csv',read('fullpaths-v2/results.json'))
    table('full_paths_initial.csv',read('fullpaths/results.json'))
    table('root_correction.csv',read('failure-recheck-v2/results.json'))
    table('native_failures.csv',read('native-failures/results.json'))
    table('weighted_cost.csv',read('weighted-cost-v3/results.json'))
    dp=read('dp/summary.json');(out/'dp_summary.json').write_text(json.dumps(dp,indent=2)+'\n')
    ties=read('ties/summary.json');(out/'ties_summary.json').write_text(json.dumps(ties,indent=2)+'\n')
    table('dp_refinement.csv',read('dp/rows.json'))
    table('weighted_tie_summary.csv',[dict(model=r['model'],draws=r['draws'],changed_rows=r['endpoint_changed_rows'],feasible_rows=r['changed_feasible_rows'],**r['max_scaled_errors']) for r in ties['fixed_law']])
    posterior=read('posterior/results.json');diagnostics=[]
    for r in posterior:
        gate=r.get('state_gate',r.get('state_and_tail_gate'))
        for v in gate['variables']:
            diagnostics.append(dict(cohort=r['id'],law=r['law'],n=r['n'],K=r['K'],passed=gate['passed'],terminal_max=r['terminal_max'],**v))
    table('posterior_diagnostics.csv',diagnostics)
    collapsed=read('collapsed/results.json');rows=[]
    for r in collapsed:
        for v in r['state']['variables']:rows.append(dict(cohort=f"{r['law']}-{r['n']}-K{r['K']}",law=r['law'],n=r['n'],K=r['K'],state_terminal_passed=r['state_terminal_passed'],fit_cpu=r['fit_cpu'],terminal_max=r['terminal_max'],**v))
    table('collapsed_diagnostics.csv',rows)
    table('collapsed_summary.csv',[{k:v for k,v in r.items() if k not in ['state','subset_errors']} for r in collapsed])
    coupling=read('coupling/results.json');(out/'coupling.json').write_text(json.dumps(coupling,indent=2)+'\n')
    positive=read('positive-dp/manifest.json');(out/'positive_dp.json').write_text(json.dumps(positive['metadata'],indent=2)+'\n')
    table('decision_cost.csv',read('decision-cost/results.json'))
    heavy_targets=read('targets-heavy/results.json')
    table('heavy500_complete_targets.csv',heavy_targets['quality']['variables'])
    table('heavy500_fixed_action_diagnostics.csv',heavy_targets['fixed_action_quality']['variables'])
    (out/'heavy500_target_summary.json').write_text(json.dumps({k:v for k,v in heavy_targets.items() if k not in ['quality','fixed_action_quality']},indent=2)+'\n')
    prior=read('prior/results.json');rows=[]
    for r in prior:
        for order,m in r['moments'].items():rows.append(dict(variant=r['variant'],domain=r['domain'],order=order,**m))
    table('prior_moments.csv',rows)
    table('prior_paths.csv',[{k:v for k,v in r.items() if k not in ['widths','prices','etas']} for r in read('prior/paths.json')])
    op=read('operational/results.json');table('fixed_action.csv',op)
    sensitivity=read('sensitivity-recovery-v2/results.json');table('prior_sensitivity.csv',[{k:v for k,v in r.items() if k!='state'} for r in sensitivity])
    safety=[]
    for name in ['sanitizers/results.json','ubsan/results.json','debug-current/results.json']:
        for r in read(name):safety.append(dict(source=name,**r))
    table('compiler_checks.csv',safety)
    usage=w/'usage.jsonl';lineage['usage.jsonl']=sha(usage)
    table('resource_usage.csv',[json.loads(s) for s in usage.read_text().splitlines()])
    gate_paths=list((w/'fullpaths-v2').glob('*-target-quality.json'))
    for p in gate_paths:
        z=json.loads(p.read_text());table(p.stem+'.csv',z['variables'])
    targets=read('targets-audit-v2/results.json')
    table('normal500_complete_targets.csv',targets['quality']['variables'])
    table('normal500_fixed_action_diagnostics.csv',targets['fixed_action_quality']['variables'])
    (out/'normal500_target_summary.json').write_text(json.dumps({k:v for k,v in targets.items() if k not in ['quality','fixed_action_quality','heavy_full_targets']},indent=2)+'\n')
    root=PACKAGE.parents[1]
    def portable_log(name):
        text=(w/name).read_text().replace(str(root),'$REPO').replace(str(w.parent),'$WORK')
        text=re.sub(r'/home/[^/]+/projects/interval-coverage/MTI-Jerez/scratch/venv','$VENV',text)
        text=re.sub(r'(?<![A-Za-z0-9_$])/(?:home|data|usr|lib64|tmp|opt)/[^\s\"\',:]+',lambda m:'$SYSTEM/'+Path(m.group()).name,text)
        return text
    for name in ['tests-release-current.log','regression-v2.log']:
        (out/name).write_text(portable_log(name));lineage[name]=sha(w/name)
    failed=[r for r in [json.loads(s) for s in usage.read_text().splitlines()] if r.get('exit_code',0)]
    (out/'failed-stages.log').write_text('\n'.join('STAGE '+r['stage']+'\n'+portable_log(r['stage']+'.log') for r in failed))
    provenance={p.name:json.loads(p.read_text()) for p in sorted(w.glob('*-provenance.json'))}
    (out/'stage_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    oracles=read('regression-oracles.json');table('oracle_checks.csv',oracles)
    (out/'lineage.json').write_text(json.dumps(dict(schema='mti-cv1-evidence/1',sources=lineage,config=config(),scientific_R=0,confirmation_lock=False),indent=2)+'\n')
    from .cost_tables import write_cost_tables
    from .release_tables import write_release_tables
    write_cost_tables(out);write_release_tables(out)
    return out


def generate():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    evidence=PACKAGE/'evidence/comp_validation_v1'
    if not evidence.exists():raise RuntimeError('reviewed evidence export required; report never fills it')
    out=directory()/'report';out.mkdir(parents=True,exist_ok=True)
    shutil.copytree(evidence,out/'evidence',dirs_exist_ok=True)
    for name in ['VALIDATION_REPORT.md','validation_report.tex']:
        shutil.copy2(PACKAGE/name,out/name)
    df=pd.read_csv(evidence/'backend_comparison.csv');fig,axes=plt.subplots(1,2,figsize=(9,3.4),layout='constrained')
    labels=[];xs=np.arange(4)
    for k,(law,n) in enumerate([('normal',100),('normal',500),('heavy',100),('heavy',500)]):labels.append(f'{law}\nn={n}')
    for j,backend in enumerate(['reference','cached_python','native']):
        subset=df[df.backend==backend]
        values=[subset[(subset.law==law)&(subset.n==n)].cpu_seconds.sum() for law,n in [('normal',100),('normal',500),('heavy',100),('heavy',500)]]
        axes[0].bar(xs+(j-1)*.24,values,width=.24,label=backend)
    axes[0].set(xticks=xs,xticklabels=labels,ylabel='CPU seconds, identical full-grid subset',yscale='log');axes[0].legend(fontsize=7,frameon=False)
    dp=json.loads((evidence/'ties_summary.json').read_text());axes[1].bar(['Old endpoint','Exact endpoint','Old width'],[dp['old_paired_max']['L'],0,dp['old_paired_max']['width']],color='0.4')
    axes[1].set_ylabel('Maximum scaled paired-refinement change');axes[1].text(.98,.95,'Endpoint and objective stability differ',ha='right',va='top',transform=axes[1].transAxes,fontsize=8)
    fig.savefig(out/'speed-and-refinement.pdf');plt.close(fig)
    d=pd.read_csv(evidence/'posterior_diagnostics.csv');fig,axes=plt.subplots(1,2,figsize=(9,3.2),layout='constrained')
    selected=d[(d.cohort.str.startswith('repeat-'))&(d.variable=='sigma')]
    for K,marker in [(20,'o'),(40,'s')]:
        z=selected[selected.K==K];x=np.arange(len(z));axes[0].plot(x,z.rhat,marker=marker,label=f'K={K}');axes[1].plot(x,z.ess_bulk,marker=marker,label=f'K={K}')
    axes[0].axhline(1.01,color='black',ls='--');axes[1].axhline(400,color='black',ls='--')
    for ax in axes:ax.set_xticks(range(4),['normal100','normal500','heavy100','heavy500']);ax.tick_params(axis='x',labelsize=8);ax.legend(frameon=False)
    axes[0].set_ylabel('Rank split R-hat, population SD');axes[1].set_ylabel('Bulk ESS, population SD')
    fig.savefig(out/'posterior-diagnostics.pdf');plt.close(fig)
    for iteration in range(2):
        with (out/f'latex-{iteration+1}.log').open('w') as log:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','validation_report.tex'],cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
    manifest={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file() and p.suffix in ('.tex','.pdf','.md','.csv','.json') and p.name!='build-manifest.json'}
    (out/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return out/'validation_report.pdf'
