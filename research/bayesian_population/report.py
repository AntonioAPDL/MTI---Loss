"""Build the separate, deterministic engineering report; never fit or score."""
from pathlib import Path
import shutil, subprocess, json
import numpy as np
import pandas as pd
from .native import workdir
from .storage import sha


def generate(config):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    source=Path(__file__).parent;out=workdir()/'report';out.mkdir(parents=True,exist_ok=True)
    evidence=source/'evidence'
    required=['benchmark.csv','chain_diagnostics.csv','prior_summary.csv','provenance.json']
    if any(not (evidence/p).exists() for p in required):
        raise RuntimeError('reviewed compact engineering evidence missing; report never generates missing fits')
    shutil.copytree(evidence,out/'evidence',dirs_exist_ok=True)
    shutil.copy2(source/'report.tex',out/'report.tex')
    shutil.copy2(source/'REPORT.md',out/'REPORT.md')
    b=pd.read_csv(evidence/'benchmark.csv');d=pd.read_csv(evidence/'chain_diagnostics.csv')
    fig,ax=plt.subplots(1,2,figsize=(9,3.2),layout='constrained')
    ax[0].bar([f'{r.law}\nn={r.n}' for r in b.itertuples()],b.estimated_full_path_seconds/3600,color='0.4')
    ax[0].set_ylabel('Projected serial hours per full path')
    ax[0].set_title('Forecast from 16 timed solves per fixture',fontsize=10)
    for law,mark in [('normal','o'),('heavy','s')]:
        z=d[(d.law==law)&(d.variable=='sigma')]
        ax[1].plot(z.retained,z.rhat,marker=mark,label=law)
    ax[1].axhline(1.01,color='black',linestyle='--',label='Gate 1.01')
    ax[1].set(xlabel='Retained draws per chain',ylabel='Rank split R-hat for population SD')
    ax[1].legend(frameon=False);fig.savefig(out/'diagnostic-cost.pdf');plt.close(fig)
    p=pd.read_csv(evidence/'prior_summary.csv');z=p[p.domain=='positive']
    fig,ax=plt.subplots(1,2,figsize=(9,3),layout='constrained')
    x=np.arange(len(z));ax[0].bar(x,np.log10(z.moment4),color='0.4')
    ax[0].set(xticks=x,xticklabels=z.variant,ylabel='log10 analytic prior predictive E[X^4]')
    ax[1].errorbar(x,z.Q999_median,yerr=[z.Q999_median-z.Q999_p05,z.Q999_p95-z.Q999_median],fmt='o',color='black',capsize=3)
    ax[1].set(xticks=x,xticklabels=z.variant,ylabel='Population Q(0.999), prior draws',yscale='log')
    fig.savefig(out/'prior-tails.pdf');plt.close(fig)
    def esc(s):return str(s).replace('_',r'\_')
    lines=[]
    for r in b.itertuples():
        lines.append(f'{esc(r.law)} & {r.n} & {r.fit_seconds:.2f} & {r.solver_seconds_p90:.3f} & {r.estimated_full_path_seconds/3600:.2f} & {r.state_diagnostic_passed} '+r'\\')
    (out/'benchmark-table.tex').write_text('\n'.join(lines)+'\n')
    lines=[]
    for r in z.itertuples():
        lines.append(f'{esc(r.variant)} & {r.moment1:.3g} & {r.moment2:.3g} & {r.moment4:.3g} & {r.Q999_median:.3g} '+r'\\')
    (out/'prior-table.tex').write_text('\n'.join(lines)+'\n')
    meta=json.loads((evidence/'provenance.json').read_text())
    (out/'revision.tex').write_text(r'\newcommand{\EngineCommit}{\texttt{'+meta['engine_commit'][:12]+r'}}'+'\n')
    for iteration in range(2):
        with (out/f'pdflatex-{iteration+1}.log').open('w') as log:
            subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','report.tex'],cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
    files={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file() and p.suffix in ('.pdf','.tex','.md')}
    (out/'build-manifest.json').write_text(json.dumps(dict(schema='mti-bp-report/1',config_version=config['version'],files=files),indent=2)+'\n')
    return str(out/'report.pdf')
