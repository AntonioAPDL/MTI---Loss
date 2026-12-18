"""Read-only evidence export; never samples, fits or repairs a chain."""
import json,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from .worker import ROOT,OUT,config,load_chain,POP_NAMES,MODEL_NAMES
from ..storage import sha,write_json,seal


def state_rows():
    for p in sorted((OUT/'diagnostics').glob('*/summary.json')):
        r=json.loads(p.read_text());j=r['job']
        group=j['key'].rsplit('-B',1)[0]
        common=dict(group=group,fixture=j['fixture'],prior=j['prior'],sampler=j['sampler'],K=j['K'],draws=j['draws'],state_gate=r['state_gate'],precision_passed=r['precision_passed'],terminal_passed=r['terminal_passed'],terminal_max=r['terminal_max'],passed=r['passed'],summary_sha256=sha(p))
        yield common,[dict(common,**v,mcse_limit=r['thresholds'].get(v['variable'])) for v in r['variables']]


def latest_states():
    latest={}
    for common,variables in state_rows():
        if common['group'] not in latest or common['draws']>latest[common['group']][0]['draws']:latest[common['group']]=(common,variables)
    return latest


def export(label='report'):
    if not (OUT/'scientific/manifest.json').exists() and not list((OUT/'scientific').glob('*NOT_RUN.json')):raise RuntimeError('final evidence export requires a sealed study or explicit NOT RUN decision')
    audit_path=OUT/'functional-boundary-audit.json'
    if not audit_path.exists():
        from .boundary_audit import run as boundary_audit
        boundary_audit()
    audit=json.loads(audit_path.read_text());boundary={(r['group'],r['draws']):r for r in audit['engineering']}
    start=time.process_time();dest=OUT/label;dest.mkdir(exist_ok=False);fig=dest/'figures';fig.mkdir()
    states=[];variables=[]
    for r,v in state_rows():states.append(r);variables+=v
    pd.DataFrame(states).to_csv(dest/'cohorts.csv',index=False);pd.DataFrame(variables).to_csv(dest/'diagnostics.csv',index=False)
    unitrows=[];unitvariables=[]
    for p in sorted((OUT/'unit-diagnostics').glob('*/summary.json')):
        r=json.loads(p.read_text());j=r['job'];group=j['key'].rsplit('-B',1)[0]
        common=dict(group=group,phase=group.split('-',1)[0],fixture=j['fixture'],prior=j['prior'],sampler=j['sampler'],K=j['K'],draws=j['draws'],raw_passed=r['raw_passed'],state_gate=r['state_gate'],precision_passed=r['precision_passed'],terminal_passed=r['terminal_passed'],passed=r['passed'])
        unitrows.append(common);unitvariables.extend(dict(common,**v) for v in r['variables'])
    pd.DataFrame(unitrows).to_csv(dest/'unit_corrected_cohorts.csv',index=False);pd.DataFrame(unitvariables).to_csv(dest/'unit_corrected_diagnostics.csv',index=False)
    latest=latest_states();verdicts=[];chains=[];efficiency=[]
    model_names=set(MODEL_NAMES)
    for group,(r,v) in latest.items():
        failed=[a['variable'] for a in v if a['rhat'] is None or a['rhat']>1.01 or a['ess_bulk'] is None or a['ess_bulk']<400 or a['ess_tail'] is None or a['ess_tail']<400]
        precision=[a['variable'] for a in v if a['mcse_limit'] is not None and (a['mcse_mean'] is None or a['mcse_mean']>a['mcse_limit'])]
        verdicts.append(dict(r,failed_variables=';'.join(failed),failed_population=';'.join(x for x in failed if x not in model_names),failed_model=';'.join(x for x in failed if x in model_names),failed_precision=';'.join(precision)))
        cpu=0.
        for c in range(4):
            key=group+f'-c{c}';p=OUT/'jobs'/f'{key}.result.json'
            if not p.exists():raise RuntimeError('missing completed chain '+key)
            rec=json.loads(p.read_text());identity=json.loads((OUT/'chains'/key/'identity.json').read_text());used=rec['CPU_seconds']
            ext=OUT/'jobs'/f'{key}-extend16000.result.json'
            if ext.exists():used+=json.loads(ext.read_text())['CPU_seconds']
            cpu+=used
            states0=sorted(p for p in (OUT/'chains'/key).glob('chunk-*/state.json') if p.parent.name[6:].isdigit());last=json.loads(states0[-1].read_text())['state'];warm=json.loads((OUT/'chains'/key/f'chunk-{config()["warmup"]:06d}'/'state.json').read_text())['state'];proposals=last['proposals']-warm['proposals'];accepts=last['accepts']-warm['accepts']
            chains.append(dict(group=group,chain=c,retained=r['draws'],seed=identity['seed'],CPU_seconds=used,peak_RSS_KiB=rec['peak_RSS_KiB'],quantile_repairs=rec.get('diagnostic_quantile_repairs',0),retained_splitmerge_proposals=proposals,retained_splitmerge_accepts=accepts,retained_splitmerge_acceptance=accepts/proposals if proposals else None,data_sha256=identity['data_sha256'],identity_sha256=sha(OUT/'chains'/key/'identity.json')))
        ess=[min(a['ess_bulk'] or 0,a['ess_tail'] or 0) for a in v];popess=[min(a['ess_bulk'] or 0,a['ess_tail'] or 0) for a in v if a['variable'] in POP_NAMES]
        efficiency.append(dict(group=group,fixture=r['fixture'],prior=r['prior'],sampler=r['sampler'],K=r['K'],draws=r['draws'],passed=r['passed'],fit_reconstruction_summary_CPU_seconds=cpu,minimum_registered_ESS=min(ess),minimum_population_ESS=min(popess),minimum_ESS_per_CPU=min(ess)/cpu,minimum_population_ESS_per_CPU=min(popess)/cpu,scope='descriptive if unqualified; includes sampling/reconstruction/summary cost, not complete target extraction'))
    pd.DataFrame(verdicts).to_csv(dest/'latest_verdicts.csv',index=False);pd.DataFrame(chains).to_csv(dest/'chains.csv',index=False);pd.DataFrame(efficiency).to_csv(dest/'efficiency.csv',index=False)
    targets=[];targetvariables=[]
    for p in sorted((OUT/'target-diagnostics').glob('*/summary.json')):
        r=json.loads(p.read_text());row={k:r[k] for k in ['group','fixture','prior','sampler','draws','numerical_passed','mean_precision_passed','credible_limit_precision_passed','price_resolved_above_numerical_error_each_chain','certified_positive_prices_per_chain','passed']}
        row.update(rank_passed=bool(r['rank_gate'] and r['rank_gate']['passed']),raw_rank_passed=bool(r['raw_rank_gate'] and r['raw_rank_gate']['passed']))
        parts=list((OUT/'targets').glob('targets-'+r['group']+'-c*-B'+str(r['draws'])+'/summary.json'));refinements=[];failures=0
        for q in parts:
            failures+=json.loads(q.read_text())['numerical_failures'];refinements+=json.loads((q.parent/'refinement.json').read_text())
        row.update(numerical_error_entries=failures,refinements_completed=len(refinements),refinements_failed=sum(not q['passed'] for q in refinements));targets.append(row)
        ba=boundary.get((r['group'],r['draws']),{});row.update(post_gate_boundary_locked=ba.get('numerically_boundary_locked'),interpreted_full_functional_pass=ba.get('interpreted_full_functional_pass'))
        if r['rank_gate']:targetvariables.extend(dict(group=r['group'],draws=r['draws'],**v) for v in r['rank_gate']['variables'])
    pd.DataFrame(targets).to_csv(dest/'functional_gates.csv',index=False);pd.DataFrame(targetvariables).to_csv(dest/'functional_diagnostics.csv',index=False)
    closed=[];attempts=[]
    for p in sorted((OUT/'closed-decisions').glob('*/summary.json')):
        r=json.loads(p.read_text());j=r['job'];base=dict(group=j['key'],fixture=j['fixture'],prior=j['prior'],sampler=j['sampler'],K=j['K'],probability_qualified=r.get('probability_qualified',False),posterior_approved=r['posterior_approved'],fallback=r['fallback'],reason=r.get('reason'),summary_sha256=sha(p))
        closed.append(base);attempts.extend(dict(base,**{k:v for k,v in a.items() if k!='rank'},**{'rank_'+k:v for k,v in a['rank'].items()}) for a in r['attempts'])
    pd.DataFrame(closed).to_csv(dest/'closed_gates.csv',index=False);pd.DataFrame(attempts).to_csv(dest/'closed_probabilities.csv',index=False)
    from .comparison_report import export as scientific_export
    scientific_export(OUT/'scientific',dest)
    if (dest/'scientific_cells.csv').exists():scientific_plot(fig,pd.read_csv(dest/'scientific_cells.csv'))
    numerical=OUT/'fixed-population-numerical-audit.json'
    if numerical.exists():
        rows=[]
        for r in json.loads(numerical.read_text())['rows']:
            for v in r['results']:rows.append(dict(group=r['group'],draw=r['draw'],sample_SD=r['sample_SD'],**v))
        pd.DataFrame(rows).to_csv(dest/'fixed_population_numerical_sensitivity.csv',index=False)
    priors=json.loads((OUT/'prior/summary.json').read_text());priorrows=[]
    for p in priors:
        raw=json.loads((OUT/f'prior/{p["prior"]}-{p["domain"]}.json').read_text());draws=raw['rows']
        priorrows.append(dict(prior=p['prior'],domain=p['domain'],predictive_moment1=p['moments']['1'],predictive_moment2=p['moments']['2'],predictive_moment4=p['moments']['4'],population_mean_median=float(np.median([v['mu'] for v in draws])),population_SD_median=float(np.median([v['sd'] for v in draws])),population_Q999_median=float(np.median([v['Q999'] for v in draws])),elicited=False))
    pd.DataFrame(priorrows).to_csv(dest/'priors.csv',index=False)
    use=pd.read_json(OUT/'usage.jsonl',lines=True);use.to_csv(dest/'resources.csv',index=False)
    casecost=[];scientific_gates=[];scientific_variables=[];scientific_probabilities=[];scientific_consistency=[];scientific_errors=[]
    registration=OUT/'scientific/completed-registration.json';caseinfo={r['case']:{k:r[k] for k in ['law','n','index']} for r in json.loads(registration.read_text())} if registration.exists() else {}
    for key,receipts in use[use.key.str.startswith('scientific-')].groupby('key'):
        case=key.removeprefix('scientific-');p=OUT/'scientific/cases'/case/'prediction/prediction.json'
        if not p.exists():continue
        models={r['model']:r for r in json.loads(p.read_text())['models']};cpu=float(receipts.CPU_seconds.sum());iid=sum(float(models[m]['CPU_seconds']) for m in ['BB','DP'])
        common=dict(case=case,**caseinfo.get(case,{}),DPM_status=models['DPM']['status'])
        if models['DPM'].get('error'):scientific_errors.append(dict(common,stage='DPM fit',error=models['DPM']['error'],count=1))
        functional=models['DPM'].get('functional',{})
        if functional.get('error'):scientific_errors.append(dict(common,stage='DPM functional',error=functional['error'],count=1))
        error_path=p.parent/'DPM/functional/errors.json'
        if error_path.exists():
            counts={}
            for e in json.loads(error_path.read_text()):counts[e['error']]=counts.get(e['error'],0)+1
            scientific_errors.extend(dict(common,stage='DPM functional saved errors',error=e,count=count) for e,count in sorted(counts.items()))
        for failure in sorted((p.parent/'DPM').glob('*/chain*/chunk-*.working/failure.json')):
            e=json.loads(failure.read_text());scientific_errors.append(dict(common,stage='DPM saved allocation failure',error=e['error'],count=1,iteration=e['iteration'],raw_path=str(failure.relative_to(OUT))))
        for bank in ['search','check']:
            gate_path=p.parent/'DPM'/bank/'gate.json'
            if not gate_path.exists():continue
            g=json.loads(gate_path.read_text());base=dict(common,bank=bank,population_state_passed=g['passed'],rank_passed=g['rank']['passed'],precision_passed=g['precision_passed'],terminal_max=g['terminal_max'])
            scientific_gates.append(base);scientific_variables.extend(dict(base,**v) for v in g['rank']['variables'])
        for a in models['DPM'].get('attempts',[]):
            scientific_probabilities.append(dict(common,**{k:v for k,v in a.items() if k!='rank'},**{'rank_'+k:v for k,v in a['rank'].items()},approximate_MCMC_lower=a['q_lower']-2.576*a['mcse'],scope='checked candidates only; no IID binomial guarantee; all cases remain in status/outcome tables'))
        scientific_consistency.extend(dict(common,**v) for v in models['DPM'].get('bank_consistency',[]))
        reference=float(use[use.key==('frozen-reference-child-'+case)].CPU_seconds.sum())
        casecost.append(dict(common,whole_case_charged_CPU_seconds=cpu,population_models_worker_CPU_charge_seconds=cpu,frozen_reference_child_CPU_seconds=reference,worker_and_reference_child_CPU_charge_seconds=cpu+reference,BB_process_CPU_seconds=models['BB']['CPU_seconds'],DP_process_CPU_seconds=models['DP']['CPU_seconds'],DPM_plus_common_overhead_CPU_upper=max(0.,cpu-iid),DPM_status=models['DPM']['status'],includes_conservative_interruption_bound=bool(receipts.apply(lambda r:bool(r.get('reservation_reconciliation')) if isinstance(r.get('reservation_reconciliation'),bool) else False,axis=1).any()),scope='worker wait4 including R children; interrupted prefixes retain a conservative one-core wall bound after reservation reconciliation; frozen children separate; parent overhead charged globally; DPM residual includes common startup/serialization and is not pure-sampler latency'))
    pd.DataFrame(casecost).to_csv(dest/'scientific_case_full_costs.csv',index=False)
    pd.DataFrame(scientific_gates).to_csv(dest/'scientific_population_gates.csv',index=False);pd.DataFrame(scientific_variables).to_csv(dest/'scientific_population_diagnostics.csv',index=False);pd.DataFrame(scientific_probabilities).to_csv(dest/'scientific_probability_diagnostics.csv',index=False);pd.DataFrame(scientific_consistency).to_csv(dest/'scientific_bank_consistency.csv',index=False)
    pd.DataFrame(scientific_errors).to_csv(dest/'scientific_errors.csv',index=False)
    scal=json.loads((OUT/'scaling-final.json').read_text());base=scal['rows'][0]['wall_seconds'];scaling=[dict(workers=r['workers'],wall_seconds=r['wall_seconds'],speedup=base/r['wall_seconds'],serial_parallel_bitwise_equal=scal['bitwise_identical']) for r in scal['rows']];pd.DataFrame(scaling).to_csv(dest/'scaling.csv',index=False)
    source={str(p.relative_to(ROOT)):sha(p) for p in sorted((ROOT/'research/bayesian_population/extended_dpm').iterdir()) if p.is_file()}
    latest_targets={}
    for r in targets:
        if r['group'] not in latest_targets or r['draws']>latest_targets[r['group']]['draws']:latest_targets[r['group']]=r
    unitlatest={}
    for r in unitrows:
        if r['group'] not in unitlatest or r['draws']>unitlatest[r['group']]['draws']:unitlatest[r['group']]=r
    unit_efficiency=[]
    for e in efficiency:
        u=unitlatest.get(e['group'])
        if not u:continue
        vv=[v for v in unitvariables if v['group']==e['group'] and v['draws']==u['draws']]
        alless=min(min(v['ess_bulk'] or 0,v['ess_tail'] or 0) for v in vv);ess=min(min(v['ess_bulk'] or 0,v['ess_tail'] or 0) for v in vv if v['variable'] in POP_NAMES);cpu=e['fit_reconstruction_summary_CPU_seconds']
        unit_efficiency.append(dict(e,passed=u['passed'],minimum_registered_ESS=alless,minimum_ESS_per_CPU=alless/cpu,minimum_population_ESS=ess,minimum_population_ESS_per_CPU=ess/cpu,scope='unit-corrected metrics; same chains and measured fit costs'))
    pd.DataFrame(unit_efficiency).to_csv(dest/'unit_corrected_efficiency.csv',index=False)
    decision=dict(state_population_cohorts=len(latest),state_population_raw_pass=sum(r['passed'] for r,_ in latest.values()),unit_corrected_pass=sum(r['passed'] for r in unitlatest.values()),independent_qualification_pass=sum(r['passed'] for r in unitlatest.values() if r['phase']=='qualification'),functional_cohorts=len(latest_targets),functional_pass=audit['interpreted_engineering_full_passes'],charged_CPU_seconds=float(use.CPU_seconds.sum()),budget_seconds=config()['cpu_cap_seconds'],source_map=source,export_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),scientific_default_promoted=False)
    decision.update(closed_cohorts=len(closed),closed_probability_qualified=sum(r['probability_qualified'] for r in closed),closed_posterior_approved=sum(r['posterior_approved'] for r in closed))
    decision.update(registered_functional_passes=audit['registered_engineering_passes'],interpreted_full_functional_passes=audit['interpreted_engineering_full_passes'],functional_pass_scope='interpreted full-functional cohort count after boundary audit; original registered flags retained separately; solver residuals do not qualify stochastic tilt information',boundary_audit_sha256=sha(audit_path))
    scientific_summary=OUT/'scientific/summary.json'
    decision.update(scientific_datasets=json.loads(scientific_summary.read_text())['datasets'] if scientific_summary.exists() else 0,resource_snapshot='before this export and final packaging; final-resource.json records the completion total')
    write_json(dest/'decision.json',decision)
    plots(fig,[r for r in states if r['group'].startswith('diagnosis-')],[v for v in variables if v['group'].startswith('diagnosis-')],priorrows,latest)
    unitfig=fig/'unit-corrected';unitfig.mkdir()
    plots(unitfig,[r for r in unitrows if r['phase']=='diagnosis'],[v for v in unitvariables if v['phase']=='diagnosis'],priorrows,latest)
    seal(dest,dict(scope='read-only evidence export',decision=decision));
    from .controller import charge
    charge(dict(key='read-only-report-export',exit_code=0,CPU_seconds=time.process_time()-start+1))
    print(json.dumps({k:v for k,v in decision.items() if k!='source_map'},indent=2));return dest


def plots(dest,states,variables,priors,latest):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    data=pd.DataFrame(variables);colors={'blocked':'#555555','collapsed':'#1b7792','splitmerge':'#b05328'}
    fig,axes=plt.subplots(2,4,figsize=(15,7),sharex=True)
    for col,fixture in enumerate(config()['fixtures']):
        for row,prior in enumerate(config()['priors']):
            ax=axes[row,col]
            for sampler in config()['samplers']:
                sub=data[(data.fixture==fixture)&(data.prior==prior)&(data.sampler==sampler)&(data.K==20)]
                grouped=sub.groupby('draws').rhat.max();ax.plot(grouped.index,grouped.values,'o-',label=sampler,color=colors[sampler])
            ax.axhline(1.01,color='black',ls='--',lw=1);ax.set_title(f'{fixture} / {prior}');ax.set_xscale('log',base=2);ax.set_ylabel('Maximum estimable rank Rhat');ax.set_xlabel('Retained per chain')
    axes[0,0].legend();fig.tight_layout();fig.savefig(dest/'rhat_checkpoints.pdf');fig.savefig(dest/'rhat_checkpoints.png',dpi=160);plt.close(fig)
    fig,axes=plt.subplots(2,4,figsize=(15,7),sharex=True)
    for col,fixture in enumerate(config()['fixtures']):
        for row,prior in enumerate(config()['priors']):
            ax=axes[row,col]
            for sampler in config()['samplers']:
                sub=data[(data.fixture==fixture)&(data.prior==prior)&(data.sampler==sampler)&(data.K==20)].copy();sub['minimum_ESS']=sub[['ess_bulk','ess_tail']].min(axis=1);g=sub.groupby('draws').minimum_ESS.min();ax.plot(g.index,g.values,'o-',label=sampler,color=colors[sampler])
            ax.axhline(400,color='black',ls='--',lw=1);ax.set_title(f'{fixture} / {prior}');ax.set_xscale('log',base=2);ax.set_ylabel('Minimum estimable bulk/tail ESS');ax.set_xlabel('Retained per chain')
    axes[0,0].legend();fig.tight_layout();fig.savefig(dest/'ess_checkpoints.pdf');fig.savefig(dest/'ess_checkpoints.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4));labels=[f'{r["prior"]}\n{r["domain"]}' for r in priors];ax.bar(labels,[r['predictive_moment4'] for r in priors],color=['#555555','#555555','#1b7792','#1b7792']);ax.set_yscale('log');ax.set_ylabel('Analytic prior predictive fourth moment');ax.set_title('Finite moments do not imply a plausible prior');fig.tight_layout();fig.savefig(dest/'prior_moments.pdf');fig.savefig(dest/'prior_moments.png',dpi=160);plt.close(fig)
    # Full unthinned chains plotted; display only uses stride to bound PDF size.
    for fixture in config()['fixtures']:
        fig,axes=plt.subplots(3,3,figsize=(14,9))
        for row,sampler in enumerate(config()['samplers']):
            group=f'diagnosis-{fixture}-fixed-{sampler}-K20'
            if group not in latest:continue
            B=latest[group][0]['draws'];idx=np.arange(0,B,max(1,B//1600))
            for chain in range(4):
                z,_,_=load_chain(group+f'-c{chain}',B)
                for col,(name,k) in enumerate([('mu',0),('sigma',1),('occupancy',13)]):
                    axes[row,col].plot(idx,z['values'][idx,k],lw=.5,alpha=.7,label=f'chain{chain+1}')
                    axes[row,col].set_title(f'{sampler}: {name}');axes[row,col].set_xlabel('retained iteration')
        axes[0,0].legend();fig.suptitle(f'{fixture}, fixed-global base; display subsampled, diagnostics unthinned');fig.tight_layout();fig.savefig(dest/f'traces_{fixture}.pdf');fig.savefig(dest/f'traces_{fixture}.png',dpi=130);plt.close(fig)


def scientific_plot(dest,table):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    colors={'DPM':'#b05328','BB':'#1b7792','DP':'#37724c','Strict':'#6c5899','Dense':'#bd659a','Trim1':'#8b782d','Range':'#444444'}
    markers={'DPM':'o','BB':'s','DP':'^','Strict':'D','Dense':'v','Trim1':'P','Range':'X'}
    fig,axes=plt.subplots(3,4,figsize=(17,10))
    for i,(law,n) in enumerate((law,n) for law in config()['comparison_laws'] for n in config()['comparison_n']):
        ax=axes.flat[i];sub=table[(table.law==law)&(table.n==n)];count=0
        for r in sub.to_dict('records'):
            y=r.get('joint_success');x=r.get('normalized_width_mean');lo=r.get('joint_success_lower');hi=r.get('joint_success_upper')
            if any(v is None or not np.isfinite(v) for v in [x,y,lo,hi]):continue
            model=r['model'];error=np.maximum(0,np.array([[y-lo],[hi-y]]));ax.errorbar(x,y,yerr=error,fmt=markers[model],color=colors[model],capsize=3,markersize=6);count+=1
        if not count:ax.text(.5,.5,'No completed cell',ha='center',va='center',transform=ax.transAxes)
        ax.axhline(.95,ls=':',lw=.8,color='black');ax.set_title(f'{law}, n={n}');ax.set_ylim(-.02,1.04);ax.set_xlim(left=0);ax.set_xlabel('Mean width / true population SD');ax.set_ylabel('Joint success')
    handles=[Line2D([],[],color=colors[m],marker=markers[m],ls='',label=m) for m in colors]
    fig.legend(handles=handles,loc='upper center',ncol=7);fig.text(.02,.015,'Exploratory R16 per cell. Vertical bars: pointwise exact binary / bounded Dense uncertainty. Dotted .95 is nominal, not an established floor. Unavailable methods are omitted.',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,.95));fig.savefig(dest/'scientific_width_reliability.pdf');fig.savefig(dest/'scientific_width_reliability.png',dpi=150);plt.close(fig)


if __name__=='__main__':
    import sys
    export(sys.argv[1] if len(sys.argv)>1 else 'report')
