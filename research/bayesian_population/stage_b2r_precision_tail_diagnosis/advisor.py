"""New advisor PDF/plots from frozen B2R receipts; no fitting or tuning."""
import json,math,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
if (HERE/'common.py').exists() and HERE.name=='stage_b2r_precision_tail_diagnosis':
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
os.environ['MPLCONFIGDIR']=str(OUT/'matplotlib-config')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.common import SOURCE,configuration,read,write,sha,git,accounting
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.pipeline import gate_status,tests_receipt
from research.bayesian_population.stage_b2r_precision_tail_diagnosis.study import load_fit

def escape(s):
 for a,b in [('\\','/'),('_',r'\_'),('%',r'\%'),('&',r'\&'),('#',r'\#')]:s=str(s).replace(a,b)
 return str(s)
def f(x):return 'NA' if x is None else f'{x:.5g}'
def make():
 assert (OUT/'EXECUTION_COMPLETE.json').exists()
 assert not (WT/'research/bayesian_population/evidence/stage_b2r_precision_tail_diagnosis_v1/manifest.json').exists(),'Sealed advisor source is immutable; rebuild committed TeX into a new output directory'
 cfg=configuration();G=gate_status();Q=read(OUT/'qualification.json');comparison=read(OUT/'ESTIMATOR_COMPARISON.json');tests=tests_receipt();docs=SOURCE/'docs';figures=docs/'figures';figures.mkdir(parents=True,exist_ok=True)
 labels=[];maxratios=[]
 for r in Q['results']:
  labels.append(r['id'].replace('B2R-Q-',''));ratios=[x['mcse_mean']/x['limit'] for x in r.get('qualification',{}).get('rows',[]) if x['required'] and x['limit'] is not None and x['mcse_mean'] is not None];maxratios.append(max(ratios) if ratios else np.nan)
 fig,ax=plt.subplots(figsize=(8,3));ax.bar(labels,maxratios,color=['#287a59' if x<=1 else '#b24a42' for x in maxratios]);ax.axhline(1,color='black',ls='--',lw=1);ax.set_ylabel('Largest required MCSE / limit');ax.tick_params(axis='x',rotation=25);ax.set_title('Fresh qualification: precision is estimand-specific');fig.tight_layout();fig.savefig(figures/'qualification.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
 fig,ax=plt.subplots(figsize=(8,3));x=np.arange(len(comparison['rows']));estimator_labels=[r['id'].replace('B2R-Q-','') for r in comparison['rows']];modes=['raw1','nested2','nested4','RB_atoms','RB_theta']
 for j,mode in enumerate(modes):
  values=[]
  for r in comparison['rows']:
   target=next((t for t in r.get('targets',[]) if t['target']=='tail_M2'),None);values.append(target['estimators'][mode]['mcse_mean'] if target else np.nan)
  ax.plot(x,values,marker='o',label=mode)
 ax.set_xticks(x,estimator_labels,rotation=25);ax.set_yscale('log');ax.set_ylabel('Tail M2 posterior-mean MCSE');ax.set_title('Same saved banks: raw, nested and conditional means');ax.legend(ncol=5,fontsize=7);fig.tight_layout();fig.savefig(figures/'estimators.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
 # Full extremes retained in selected private trace/rank panels; no clipping.
 panels=[]
 for spec in cfg['qualification']:
  if not (OUT/'fits'/spec['id']/'result.json').exists():continue
  a=load_fit(spec);raw=a['raw'][:,:,0,0,5];rb=a['RB'][:,:,0,4];fig,axes=plt.subplots(4,2,figsize=(11,7))
  from scipy.stats import rankdata
  ranks=rankdata(raw.ravel()).reshape(raw.shape)
  for c in range(4):
   axes[c,0].plot(raw[c],lw=.35,label='first genuine tail M2');axes[c,0].plot(rb[c],lw=.45,alpha=.8,label='primary RB');axes[c,0].set_yscale('symlog',linthresh=1e-5);axes[c,0].set_ylabel('chain'+str(c));axes[c,1].hist(ranks[c],bins=20,color='#396990',alpha=.8)
  axes[0,0].legend(fontsize=6);fig.suptitle(spec['id']+' (all values retained; symlog trace)');fig.tight_layout();dest=OUT/'diagnostic-plots';dest.mkdir(exist_ok=True);path=dest/(spec['id']+'.png');fig.savefig(path,dpi=120);plt.close(fig);panels.append(dict(path=str(path),sha256=sha(path)))
  result=read(OUT/'fits'/spec['id']/'result.json')
  if 'state_g' in result['qualification']['unresolved_required']:
   fig,axes=plt.subplots(2,1,figsize=(10,5));g=a['state'][:,:,0];ranks=rankdata(g.ravel()).reshape(g.shape)
   for c in range(4):axes[0].plot(g[c],lw=.45,label='chain'+str(c));axes[1].hist(ranks[c],bins=24,alpha=.4,label='chain'+str(c))
   axes[0].legend(ncol=4,fontsize=8);axes[0].set_ylabel('shared g (all values)');axes[1].set_xlabel('pooled g rank');fig.suptitle(spec['id']+' shared-state diagnostic');fig.tight_layout();path=dest/(spec['id']+'-global-state.png');fig.savefig(path,dpi=120);plt.close(fig);panels.append(dict(path=str(path),sha256=sha(path)))
 sbc=read(OUT/'SBC_RESULTS.json') if (OUT/'SBC_RESULTS.json').exists() else None;mech=read(OUT/'MECHANISM_RESULTS.json') if (OUT/'MECHANISM_RESULTS.json').exists() else None
 gate_table='\n'.join(escape(k)+' & '+escape('Final receipt' if k=='R6' else v)+r' \\' for k,v in G.items());fit_table='\n'.join(escape(r['id'].replace('B2R-Q-',''))+' & '+escape(r['status'])+' & '+str(r.get('retained_per_chain','partial'))+' & '+f(r.get('CPU_seconds'))+r' \\' for r in Q['results']);npass=Q['N_qualified']
 tex=r'''\documentclass[10pt]{article}
\pdftrailerid{}
\usepackage[margin=.75in]{geometry}\usepackage{amsmath,booktabs,graphicx,hyperref}
\emergencystretch=2em
\title{Stage B.2R: estimator-specific posterior qualification}
\author{}\date{20 December 2026}\begin{document}\maketitle
\noindent\textbf{Frozen model, new prospective computational protocol.}
The analytical-A prior and B2 partition/shared-location transition are unchanged.
The old B2 stop remains unresolved; no earlier threshold or result is rewritten.
The main manuscript and supplement are unchanged. DPM is an optional research track.
\section*{Actual execution and gate verdict}
\begin{center}\begin{tabular}{ll}\toprule Gate & Outcome\\\midrule
@@GATES@@
\bottomrule\end{tabular}\end{center}
@@PASS@@ of 8 fresh four-chain fixtures pass their required scope. @@TESTS@@
distinct release tests pass; independent physical-density, tiny partition/global
and predictive references check the target and estimators. This is not a proof
of global MCMC exploration, practical prior suitability or MTI reliability.
\section*{The precise old bottleneck and the supported refinement}
The old positive-central n8 full tail-second-moment mean MCSE was .027592,
above .020000; conditional RB MCSE was .007142 with agreeing expectations.
The largest1\% of squared deviations accounted for94.9\% of raw variance.
This motivates expectation-specific estimation, not clipping posterior tails.
Occupied theta is now analytically integrated conditional on variance,
partition and actual shared global location. Linear posterior means use that
verified RB estimator. Four genuine populations per output state improve
grouped nonlinear/event/CDF summaries; they do not create four independent
outer states. Output spacing is two transitions. Mean precision and marginal
distribution/rank precision remain different requirements.
\newpage
\section*{Fresh qualification and measured estimator precision}
\begin{center}\begin{tabular}{llrr}\toprule Fixture & Outcome & States/chain & CPU seconds\\\midrule
@@FITS@@
\bottomrule\end{tabular}\end{center}
Real n50: shared $g$ MCSE .021704. Real n100: $g$ MCSE .047183 and Rhat1.010548.
The locked limits are .020000 and1.01. Direct population-functional checks pass;
the shared-state qualification remains unresolved.
\includegraphics[width=\linewidth]{figures/qualification.pdf}
\includegraphics[width=\linewidth]{figures/estimators.pdf}
\noindent The panels use all completed qualification banks, including unresolved
outcomes. MCSE comparisons share the generated-bank cost; they do not claim
a separately timed RB-only fit speedup. Independent matched microprofiles give
sweep/emission costs. Tail distributions use genuine populations; RB values are
not marginal draws. CDF MCSE at .05/.5/.95 is at most .01 in passing scope,
with quantile-value Monte Carlo bands retained. Constant or insufficiently
precise events cannot support approval, and remain separately unresolved.
\newpage
\section*{Scientific own-model SBC: actual resolution and limitations}
@@SBC@@
\noindent The32-rank-draw design uses eight first-inner genuine populations per
chain, spacing64 stored states. Within-chain dependence makes this approximate
MCMC SBC; lag32/64/128 and16-draw sensitivity are retained. Ranks carry numeric
intervals and independent tie/jitter seeds. The finite33-rank uniform reference
is randomized correctly; Bonferroni KS alpha is .003125 across16 families.
The2048-repetition pre-holdout gross-defect powers were .8452,.9629,1,1.
Finite experiments do not imply a perfect detector. Unknown-rank allowances1/2
failed the registered .8 sensitivity; zero was locked before scientific data.
Missing/ambiguous fits remain in full denominators and cannot be replaced.
An independent data-dependent conjugate-normal toy detects a known prior-only
wrong algorithm; it is software evidence, not the scientific DPM experiment.
Nonsignificance is not proof of calibration, practical adequacy or a frequentist
joint-success guarantee. Numerical correctness is not model adequacy.
\newpage
\section*{Consequential tails, decisions and next scientific step}
@@MECH@@
\noindent The prospectively designed n100 mechanism has body-only and latent
remote counts0/1/3, four independent datasets per domain/cell. It is a conditional
count experiment, not unconditional iid reliability. Two redundant body-only
oracles are omitted, leaving six possible additional known-membership fits.
Truth-only diagnostic actions are real[-2.5,1.7] and positive exp[-2.35,2.10]:
body feasible, rare-tail truth mean-infeasible, with margins .01939/.01466.
No fitted output selected those actions. Main actions remain [-2,2]/exp[-2,2].
Actual mixture threshold tail probabilities .0113364/.1145312 include body
tails and differ from membership epsilon=.01. Real M2=1.3525; positive
M2=9.76208486. Raw-moment and centered-variance shares are distinct.
\section*{Decision and remaining limits}
@@DECISION@@
Practical A is NOT ESTABLISHED without independent population, physical scale,
measurement/recovery, tail and decision-cost information. There is no new prior,
formal L2, W2 consistency claim, full optimizer/contact uncertainty, policy
deployment, matched reliability or universal DPM superiority/inferiority result.
No automatic B3. Main-paper coauthor work can proceed independently.
\section*{Reproduction and resources}
@@RESOURCES@@
The incremental private archive/Git bundle contains code, new states/seeds,
attempts and reconstructable diagnostics; historical raw archives are not
duplicated. The advisor document alone rebuilds from committed TeX and figures,
fixed epoch and suppressed path-dependent trailer ID. Final archive restoration,
bitwise rebuild and remote/zero-worker acceptance are external receipts,
avoiding self-referential hashes. B2R\_REPORT.md and GATES.json retain full scope.
\end{document}
'''
 if sbc:
  body=r'\begin{center}\small\begin{tabular}{lllrr}\toprule Domain & Target & Status &Qualified &Missing/amb.\\\midrule'+'\n'
  for r in sbc['rows']:body+=' & '.join([escape(r['domain']),escape(r['target']),escape(r['status']),str(r['N_qualified'])+'/32',str(r['N_missing'])+'/'+str(r['N_ambiguous'])])+r' \\'+'\n'
  body+=r'\bottomrule\end{tabular}\end{center}'+'\n'
 else:body=r'\textbf{NOT RUN:0/64 scientific own-model datasets.} The locked posterior qualification gate did not pass; no generator or engineering fixture is counted as calibration. The full planned ID list and reasons remain.\par'
 if mech:
  mechtxt=f"Executed {mech['ordinary_independent_datasets']} independent datasets and {mech['additional_oracle_fits']} paired oracle fits. All per-ID errors, failures and uncertainty remain; four replicates/cell cannot certify .95 reliability or superiority. "
  mechtxt+=r'Known labels enter only post-fit allocation/location/variance/weight scoring or explicit oracles. The oracle changes information, not the prior; it is not a competitor or a unique true DPM partition. Paired exact empirical/BB linear means and genuine BB nonlinear draws use the same observations/actions. Qualified false-confidence statements require event MC precision. See all-cell results in B2R\_REPORT.md.\par'
 else:mechtxt=r'\textbf{NOT RUN:0/32 independent mechanism datasets and0/6 nonredundant oracle fits.} No new observed-tail recovery/suppression, causal attribution, BB advantage or confidently wrong approval is established.\par'
 decision='Computational qualification incomplete: cannot judge A from this stage. Stop downstream scientific expansion. ' if G['R2']!='PASS' else 'Calibration failed or remains unresolved at the registered resolution: no external-tail mechanism verdict. ' if G['R3']!='PASS' else 'The restricted panel needs cautious cell-level scientific interpretation; no automatic further study is justified. '
 cpu=sum(r['CPU_seconds'] for r in __import__('research.bayesian_population.stage_b2r_precision_tail_diagnosis.common',fromlist=['ledger']).ledger())/3600;res=f'CPU snapshot {cpu:.5f}/64 aggregate hours, including retained failed software attempts; final delivery adds actual recovery/admin costs. Initial refinement cap6h, delivery reserve6.4h. At most8 single-thread nice5 workers,1GiB AS per worker,12GiB new private disk limit. Final wall/disk/CPU and actual zero active/queued acceptance are recorded after completion. '
 replacements={'GATES':gate_table,'PASS':str(npass),'TESTS':str(tests['distinct_tests']),'FITS':fit_table,'SBC':body,'MECH':mechtxt,'DECISION':decision,'RESOURCES':res}
 for k,v in replacements.items():tex=tex.replace('@@'+k+'@@',v)
 (docs/'B2R_ADVISOR_REPORT.tex').write_text('\n'.join(line.rstrip() for line in tex.splitlines())+'\n');write('ADVISOR_SOURCE.json',dict(status='PASS',source_run=read(OUT/'LOCKED_REGISTRATION.json')['source_commit'],TeX_SHA256=sha(docs/'B2R_ADVISOR_REPORT.tex'),private_trace_panels=panels,figures={p.name:sha(p) for p in figures.glob('*.pdf')},all_completed_qualification_banks_used=True));print('Advisor source and figures generated')
if __name__=='__main__':
 with accounting('B2R-advisor-source-and-figures'):make()
