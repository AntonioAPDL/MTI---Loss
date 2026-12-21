"""B3 result tables/figures and concise reproducible TeX; never fits a model."""
import json,math,os,sys,time,shutil
from pathlib import Path
HERE=Path(__file__).resolve().parent
if HERE.name=='stage_b3_target_oriented_evaluation':
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
os.environ['MPLCONFIGDIR']=str(OUT/'matplotlib-config')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from collections import Counter
from scipy.stats import binom
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import SOURCE,read,write,sha,configuration,accounting,ledger,preservation,git

def f(x,n=4):return 'NA' if x is None else f'{x:.{n}g}'
def tex(s):
 for a,b in [('\\','/'),('_',r'\_'),('%',r'\%'),('&',r'\&'),('#',r'\#')]:s=str(s).replace(a,b)
 return str(s)
def make():
 assert (OUT/'EXECUTION_COMPLETE.json').exists(),'Actual science must finish first'
 assert not (WT/'research/bayesian_population/evidence/stage_b3_target_oriented_evaluation_v2/manifest.json').exists(),'Sealed report immutable'
 assert read(OUT/'DERIVED_ANALYSIS_VALIDATED.json')['status']=='PASS';sbc=read(OUT/'SBC_VALIDATED.json');mech=read(OUT/'MECHANISM_VALIDATED.json');phase=read(OUT/'SCIENTIFIC_FINAL.json');cfg=configuration();run=read(OUT/'LOCKED_REGISTRATION.json')['source_commit'];ordinary=[r for r in mech['rows'] if not r['oracle']];oracles=[r for r in mech['rows'] if r['oracle']];sbc_counts=Counter(r['verdict'] for r in sbc['families']);m2_counts=Counter(r['actions'][0]['errors']['M2']['status'] for r in ordinary);qcounts=Counter(a['event'].get('status','NOT_RUN_RESOURCE') for r in ordinary for a in r['actions']);observed=[r for r in ordinary if r['cell'] in ['tail1','tail3']]
 under=[r['id'] for r in observed if r['actions'][0]['errors']['M2']['contrast_direction']=='CLEAR_UNDERESTIMATION'];over=[r['id'] for r in observed if r['actions'][0]['errors']['M2']['contrast_direction']=='CLEAR_OVERESTIMATION'];wrong=[dict(id=r['id'],action=a['action']) for r in ordinary for a in r['actions'] if a['qualified_confidently_wrong']];charged=sum(r['CPU_seconds'] for r in ledger())/3600
 infeasible=[(r,a) for r in ordinary for a in r['actions'] if not a['truth']['q']];qualified_infeasible=sum(a['event_qualified'] for _,a in infeasible);high_unresolved=[dict(id=r['id'],action=a['action'],frequency=a['event'].get('lower'),status=a['event'].get('status')) for r,a in infeasible if not a['event_qualified'] and a['event'].get('lower',0)>.95]
 overview=dict(core_planned=102,core_completed=phase['N_completed'],SBC_datasets=64,ordinary_completed=mech['ordinary_completed'],oracle_completed=mech['oracle_completed'],SBC_family_verdicts=dict(sbc_counts),ordinary_M2_status=dict(m2_counts),q_action_status=dict(qcounts),observed_tail_cases=16,clear_M2_underestimation_in_observed_tail_cases=under,clear_M2_overestimation_in_observed_tail_cases=over,qualified_false_confidence=wrong,infeasible_action_denominator=len(infeasible),qualified_infeasible_action_denominator=qualified_infeasible,high_unresolved_infeasible_q_frequencies=high_unresolved,charged_CPU_snapshot_hours=charged,actual_run_source=run,interpretation='Working direction criteria describe case-level evidence, no automatic superiority or prior-adequacy verdict. Review full uncertainty and denominator tables.')
 docs=SOURCE/'docs';figs=docs/'figures';figs.mkdir(parents=True,exist_ok=True)
 # 16 original-denominator families, all missing/unqualified counts explicit.
 fig,axes=plt.subplots(8,2,figsize=(9,12));upper=binom.ppf(.975,32,1/33)
 for row,ax in zip(sorted(sbc['families'],key=lambda r:(cfg['SBC']['targets'].index(r['target']),r['domain'])),axes.ravel()):
  ax.bar(np.arange(33),row['rank_histogram'],width=.9,color='#396990');ax.axhline(32/33,color='black',lw=.6);ax.axhspan(0,upper,alpha=.08,color='black');ax.set_title(row['domain']+' '+row['target']+' | eligible '+str(row['N_rank_eligible'])+'/32',fontsize=8);ax.set_xlim(-1,33);ax.tick_params(labelsize=6)
 fig.suptitle('Primary SBC ranks: qualified unambiguous values; full denominators in table',fontsize=10);fig.tight_layout(rect=[0,0,1,.98]);fig.savefig(figs/'sbc-ranks.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
 fig,axes=plt.subplots(2,2,figsize=(11,7))
 for j,domain in enumerate(['real','positive']):
  subset=sorted([r for r in ordinary if r['domain']==domain],key=lambda r:(cfg['mechanisms']['cells'].index(r['cell']),r['replicate']));x=np.arange(16)
  for i,target in enumerate(['M2','tail_mass']):
   ax=axes[i,j];y=[r['actions'][0]['errors'][target]['estimate'] for r in subset];se=[r['actions'][0]['errors'][target]['MCSE'] for r in subset];bb=[r['actions'][0]['errors'][target]['BB'] for r in subset];truth=[r['actions'][0]['errors'][target]['truth'] for r in subset]
   ax.plot(x,truth,'k--',lw=1,label='truth');ax.plot(x,bb,'x',label='BB exact mean');valid=np.array([v is not None and e is not None for v,e in zip(y,se)])
   post=[r['actions'][0]['errors'][target]['posterior_quantiles'] for r in subset];finite_post=[(k,v) for k,v in enumerate(post) if v is not None];ax.vlines([k for k,v in finite_post],[v[0] for k,v in finite_post],[v[2] for k,v in finite_post],alpha=.3,color='#396990',lw=3,label='Posterior central90% (scope in CSV)');ax.errorbar(x[valid],np.array([np.nan if v is None else v for v in y])[valid],yerr=3*np.array([np.nan if v is None else v for v in se])[valid],fmt='o',ms=3,capsize=2,label='DPM mean +/-3 MCSE')
   bad=np.array([not r['actions'][0]['errors'][target]['status'].startswith('QUALIFIED') for r in subset]);warn=np.array([r['actions'][0]['errors'][target]['status']=='QUALIFIED_TARGET_WITH_STATE_WARNING' for r in subset])
   if bad.any():ax.scatter(x[bad],np.array(y)[bad],marker='x',color='#b52828',s=35,zorder=6,label='Unresolved mean (descriptive)')
   if warn.any():ax.scatter(x[warn],np.array(y)[warn],marker='D',facecolors='none',edgecolors='#b87810',s=35,zorder=5,label='Conditional state warning')
   ax.set_yscale('log' if domain=='positive' and target=='M2' else 'linear');ax.set_title(domain+' '+target);ax.set_xticks([1.5,5.5,9.5,13.5],cfg['mechanisms']['cells']);ax.tick_params(labelsize=8);ax.legend(fontsize=7)
 fig.suptitle('All16 ordinary cases/domain; posterior ranges differ from MC error bars',fontsize=10);fig.tight_layout();fig.savefig(figs/'mechanism-moments.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
 family_md=['| Domain | Target | Rank eligible /32 | Ambiguous | Verdict | KS p bounds |','|---|---|---:|---:|---|---|'];family_tex=[]
 for r in sbc['families']:
  short={'EVIDENCE_OF_DEPARTURE':'Departure','NO_DETECTED_DEPARTURE_AT_RESOLUTION':'No detected departure','INCONCLUSIVE':'Inconclusive'}[r['verdict']];family_md.append(f"| {r['domain']} | {r['target']} | {r['N_rank_eligible']}/32 | {r['N_ambiguous_eligible']} | {short} | [{f(r['KS']['p_lower'])}, {f(r['KS']['p_upper'])}] |")
  family_tex.append(' & '.join(map(tex,[r['domain'],r['target'],str(r['N_rank_eligible'])+'/32',short,f(r['KS']['p_lower'])+'--'+f(r['KS']['p_upper'])]))+r' \\')
 case_md=['| Case | M2 mean +/- MCSE | Truth | BB | M2 status | Tail mass error | Informative q frequencies | Working q band | q status |','|---|---:|---:|---:|---|---:|---|---|---|']
 for r in ordinary:
  e=r['actions'][0]['errors']['M2'];tail=r['actions'][0]['errors']['tail_mass'];event=r['actions'][1]['event'];case_md.append(f"| {r['id']} | {f(e['estimate'])} +/- {f(e['MCSE'])} | {f(e['truth'])} | {f(e['BB'])} | {e['status']} | {f(tail['error'])} | {f(event.get('lower'))}--{f(event.get('upper'))} | {event.get('working_3MCSE_enclosure',[0,1])} | {event.get('status','NOT RUN')} |")
 oracle_md=['| Oracle case | Ordinary M2 | Oracle M2 | Difference +/- MCSE | Interpretation |','|---|---:|---:|---|---|'];oracle_tex=[];byid={r['id']:r for r in ordinary}
 for r in oracles:
  primary=byid[r['paired_id']];a=primary['actions'][0]['errors']['M2'];b=r['actions'][0]['errors']['M2'];delta=None if a['estimate'] is None or b['estimate'] is None else b['estimate']-a['estimate'];se=math.hypot(a['MCSE'],b['MCSE']) if a['MCSE'] is not None and b['MCSE'] is not None else None;scope='Positive body variance restriction applies' if r['domain']=='positive' else 'Conditional information changes'
  oracle_md.append(f"| {r['id']} | {f(a['estimate'])} | {f(b['estimate'])} | {f(delta)} +/- {f(se)} | {scope} |")
  oracle_tex.append(' & '.join(map(tex,[r['domain']+' '+r['cell'],f(a['estimate']),f(b['estimate']),f(delta)+' +/- '+f(se)]))+r' \\')
 oracle_events=[(r,a) for r in oracles for a in r['actions'] if not a['truth']['q']];oracle_qden=sum(a['event_qualified'] for _,a in oracle_events);oracle_wrong=sum(a['qualified_confidently_wrong'] for _,a in oracle_events);oracle_q_md=['| Oracle case/action | Infeasible truth | Ordinary q frequency | Ordinary working band/status | Oracle q frequency | Oracle working band/status |','|---|---|---:|---|---:|---|']
 for r in oracles:
  primary=byid[r['paired_id']]
  for a in r['actions']:
   j=a['action'];e=a['event'];p=primary['actions'][j]['event'];oracle_q_md.append(f"| {r['id']} / {j} | {not a['truth']['q']} | {f(p.get('lower'))} | {p.get('working_3MCSE_enclosure',[0,1])} / {p.get('status','NOT RUN')} | {f(e.get('lower'))} | {e.get('working_3MCSE_enclosure',[0,1])} / {e.get('status','NOT RUN')} |")
 headline=f"Executed {phase['N_completed']}/102 core fits. SBC families: {sbc_counts['NO_DETECTED_DEPARTURE_AT_RESOLUTION']}/16 with no detected departure at available resolution, {sbc_counts['EVIDENCE_OF_DEPARTURE']}/16 departures, {sbc_counts['INCONCLUSIVE']}/16 inconclusive. Among16 observed-tail ordinary cases, {len(under)} have directionally resolved M2 underestimation beyond the registered practical margin; {len(over)} overestimation. Qualified false-confidence action cases: {len(wrong)} among {qualified_infeasible} qualified infeasible action cases ({len(infeasible)} infeasible actions requested); {len(high_unresolved)} unresolved infeasible actions nevertheless have empirical lower-event frequency above.95. These are bounded case-level results with explicit unresolved scope, not a superiority verdict."
 limitation='Practical A remains NOT ESTABLISHED. Own-model SBC does not establish real-population adequacy. Four conditional-count replicates per cell do not establish reliability, superiority or monotone tail recovery. Positive known-allocation oracles force a body kernel variance at most.25 versus true body log variance1; interpret their changed conditional structure explicitly. No optimized widths, contact/endpoints, formal L2/W2 qualification, application default or B4.'
 report=f'''# B3 target-oriented scientific evaluation

{headline}

Actual frozen run source {run}; config SHA256 {sha(SOURCE/'config.json')}.
All1057 initial tracked bytes/modes and the historical B2R outcomes (six of eight
fixtures qualified; no scientific fits then), Stage16,
manuscript/supplement and companion work remain protected. No model/prior/kernel
or action tuning. Software correctness and statistical usefulness are separate.

The frozen config.scope object includes inherited B2R all-eight/all-families gate
prose that is never read by B3 scheduling. The B3v2 brief/PROTOCOL and actual
systemic-only pipeline supersede that descriptive field; see
CONFIG_SCOPE_INTERPRETATION.json. Frozen config bytes remain unchanged.

## Actual progression and computational qualification

Core planned64SBC+32ordinary+6oracles=102 DPM fits,96 independent datasets.
Completed {phase['N_completed']}; ordinary {mech['ordinary_completed']}/32;
oracles {mech['oracle_completed']}/6. M2 statuses across all32 ordinary cases:
{dict(m2_counts)}. q statuses across64 ordinary action cases: {dict(qcounts)}.
T original rows reproduce exactly; fixed continuation evidence/plots in
T_AUDIT_REPORT.json. No retrospective B2R promotion. See local estimator-specific
rows; g mean-MCSE.02 is descriptive and state warnings remain attached.

## Primary scientific SBC

{chr(10).join(family_md)}

Primary common3072 stored states/chain, genuine first-inner32 rank draws,
MCMC lag and16-draw sensitivity retained. All missing/unqualified ranks use full
admissible ranges, no replacement or success-only filtering. Conditional KS
reference alpha.003125 across16 families. ECDF lower/upper bands and numerical
ambiguity in machine evidence. Nonsignificance is not calibration proof. Old
2048 gross-defect power and unknown-rank sensitivities reused by hash; new small
stationary Gaussian serial-reference toy is software only, not DPM scientific SBC.
Secondary optional continuations are separate and cannot replace primary ranks.

## Controlled mechanisms and matched references

{chr(10).join(case_md)}

Same-data BB exact linear expectations, genuine nonlinear draws and registered
8192/16384/32768 schedule;99% q binomial bands Bonferroni over3 looks. Empirical
variance denominator n. All cases shown, including imprecise/mixing/unresolved
quantities. M2 practical margin.10max(1,truth), tail mass.005; MC bands are working
computational diagnostics, not repeated-data uncertainty. Tail M2/centered share
remain descriptive without a registered scientific margin. Conditional count0
explores missing information, count1/3 observed evidence; no pooling into iid
operating characteristics. q empirical frequencies ALWAYS retained, constants
keep unresolved[0,1]; qualified false confidence requires infeasible truth and
working lower bound>.95. Full32 and4/cell binary missingness bounds retained.

## Six allocation oracle contrasts

{chr(10).join(oracle_md)}

{chr(10).join(oracle_q_md)}

Qualified oracle false-confidence action cases: {oracle_wrong} among
{oracle_qden} qualified infeasible actions, with {len(oracle_events)} infeasible
oracle actions requested. These are separate from the ordinary denominator.

Oracle changes information/posterior; actual Gaussian-component labels are not
uniquely a DPM partition. The positive body support mismatch was recorded BEFORE
scientific generation in ORACLE_SCOPE_NOTE.json. Do not give a causal or numerical
exploration-only interpretation to either improvement or deterioration. Allocation,
within-component location/variance, g and expected/realized weight/remainder
summaries use every16-state exact first-population replay. All values/extremes
remain. Direct DP omitted prospectively; its earlier qualified closed-action
option is separate context, no new prior/comparison campaign.

## Limitations and decision boundary

{limitation}

Interpret the actual regime/target patterns with posterior spread, MCSE, state
warnings and qualified denominators. Large well-mixed discrepancies are not
excused as sampling noise; unresolved mixing cannot establish statistical failure.
The core article proceeds independently. No automatic confirmation or B4.

## Costs, verification and recovery

Charged CPU snapshot {charged:.5f}/64planned/80hard hours; final closeout receipt
adds actual delivery/recovery and conservative unwrapped-tool allowance. Sources,
seeds, data hashes, failed attempts, chunks and exact replays have machine receipts.
Final G6/remote/recovery/zero-worker verdict is external and must be checked after
actual completion. This report is not evidence of an unperformed push or restore.

Method references: [Vehtari et al.](https://arxiv.org/abs/1903.08008),
[Talts et al.](https://arxiv.org/abs/1804.06788),
[Modrak et al.](https://arxiv.org/abs/2211.02383).
'''
 executive='# B3 advisor briefing\n\n'+headline+'\n\n'+limitation+'\n\nRead B3_REPORT.md and machine per-target evidence before choosing any later study.\n'
 (SOURCE/'B3_REPORT.md').write_text(report);(SOURCE/'EXECUTIVE.md').write_text(executive)
 template=r'''\documentclass[10pt]{article}
\pdftrailerid{}
\usepackage[margin=.7in]{geometry}\usepackage{amsmath,booktabs,graphicx,hyperref}
\emergencystretch=2em
\title{Stage B.3: target-oriented posterior validation}
\author{}\date{21 December 2026}\begin{document}\maketitle
\noindent\textbf{Actual execution and finding.} @@HEADLINE@@
\section*{Computational contract}
Frozen analytical-A prior, unchanged B2 transition and B2R conditional-theta RB.
Four chains,512warmup,stride2, m4 coherent populations/group. Primary SBC fixed3072
states/chain. Means, genuine marginal ranks/quantiles and joint events have
separate local statuses; unresolved g mean precision never vetoes all science.
Historical B2R had six of eight qualifying fixtures and no scientific fits;
its outcomes remain immutable. Stage16 and manuscripts unchanged.
\section*{Decision scope}
@@LIMITS@@
\section*{Interpretation of uncertainty}
Posterior spread differs from Monte Carlo error and across-dataset uncertainty.
Four replicates per conditional-count cell support bounded mechanisms, not
superiority or .95 reliability. Constant q reports frequencies and[0,1], never
fabricated certainty. Known-allocation oracles change the posterior information.
Positive oracle body log variance1 exceeds the frozen single-kernel cap.25;
this restriction was documented before generation. No prior or action tuning.
\newpage
\section*{Actual primary SBC families}
\begin{center}\small\begin{tabular}{lllll}\toprule Domain&Target&Eligible&Outcome&KS p bounds\\\midrule
@@FAMILIES@@
\bottomrule\end{tabular}\end{center}
Every family retains32 requested independent datasets. Missing/unqualified rank
ranges remain fully admissible, with ECDF and KS bounds; alpha.003125.
First-inner genuine populations only, independent rank jitter, lag32/64/128
and16-draw sensitivity. This is approximate MCMC SBC, not exact exchangeability.
Nonsignificance never establishes calibration or real-population adequacy.
Gross-power receipt2048 experiments per alternative reused; small serial Gaussian
reference sensitivity is software evidence only. Full statuses/uncertainty are
in machine records. Optional longer ranks never replace fixed primary ranks.
\newpage
\includegraphics[width=.94\linewidth,height=.91\textheight,keepaspectratio]{figures/sbc-ranks.pdf}
\newpage
\section*{Matched controlled-case means}
\includegraphics[width=\linewidth]{figures/mechanism-moments.pdf}
All16 cases/domain. Markers distinguish unresolved means and conditional
state warnings; interval qualification is in the full CSV. Thin ranges are posterior
central90percent intervals, dots/bars are mean plus/minus working3MCSE,
not experimental confidence intervals. Body-only truth differs from mixture
truth in count0/1/3 strata. Tail threshold mass includes body tails, not merely
component epsilon. No pooling into unconditional iid reliability. The full
report retains both actions, quantiles, CDF bands, q counts and missingness.
\section*{Qualified false confidence}
@@WRONG@@ of@@QDEN@@ qualified infeasible action cases have working lower q
bound above.95 (@@IDEN@@ infeasible actions requested). Separately,@@HIGH@@ unresolved
infeasible actions have empirical lower-event frequency above.95. Event qualification/missingness and state warnings must be
read alongside this count; unresolved constant chains cannot establish absence
of false confidence. BB is matched on observations and actions; exact linear
means and independent nonlinear draws. No selected favorable subset.
\newpage
\section*{Allocation oracle contrasts}
\begin{center}\small\begin{tabular}{lrrl}\toprule Case&Ordinary M2&Oracle M2&Difference +/- MCSE\\\midrule
@@ORACLES@@
\bottomrule\end{tabular}\end{center}
In the oracle study,@@OWRONG@@/@@OQDEN@@ qualified infeasible actions show
working lower q above.95 (@@OIDEN@@ infeasible oracle actions requested). These
are separate from ordinary outcomes and must not be hidden by an aggregate
ordinary zero count.

Truth labels enter explicit oracles or after-fit scoring only. Same-data
counterfactuals do not isolate a unique cause. Positive one-body-cluster
variance restriction, g, location shrinkage and weights all matter. Every16-state
replay separates occupied and residual tail contributions and checks identity.
\section*{Resources, reproducibility and next decision}
Charged snapshot@@CPU@@ CPU-hours of64planned/80hard; final private receipt
adds delivery and actual measured/conservative charges. Seven-hour delivery
reserve, max8 one-thread workers,12GiB private cap. All failed attempts retained.
Actual source: \texttt{@@RUN@@}. Full report/seed/manifest/handoff accompany code.
Final remote refs, actual archive/Git restore and zero-worker acceptance are
separate receipts; this document does not certify an unperformed delivery.
\section*{Method references}
\small Vehtari et al.(2021), DOI10.1214/20-BA1221. Talts et al.,
\href{https://arxiv.org/abs/1804.06788}{arXiv:1804.06788}. Modrak et al.,
DOI10.1214/23-BA1404. These standard diagnostics are complementary and cannot
prove global exploration or practical prior adequacy. No automatic B4 or
manuscript integration; the core article proceeds independently.
\end{document}
'''
 substitutions=dict(HEADLINE=tex(headline),LIMITS=tex(limitation),FAMILIES='\n'.join(family_tex),ORACLES='\n'.join(oracle_tex),WRONG=str(len(wrong)),OWRONG=str(oracle_wrong),OQDEN=str(oracle_qden),OIDEN=str(len(oracle_events)),QDEN=str(qualified_infeasible),IDEN=str(len(infeasible)),HIGH=str(len(high_unresolved)),CPU=f(charged),RUN=run[:16])
 for key,value in substitutions.items():template=template.replace('@@'+key+'@@',value)
 (docs/'B3_ADVISOR_REPORT.tex').write_text(template)
 write('REPORT_PREPARATION-'+str(time.time_ns())+'.json',dict(status='DRAFT_GENERATED',overview=overview,source_commit=git('rev-parse','HEAD'),report_SHA256=sha(SOURCE/'B3_REPORT.md'),executive_SHA256=sha(SOURCE/'EXECUTIVE.md'),tex_SHA256=sha(docs/'B3_ADVISOR_REPORT.tex'),scope='Actual scientific verdict requires human/agent review of the reported values and limitations before final delivery'))
 print(json.dumps(overview),flush=True)
if __name__=='__main__':
 with accounting('B3-actual-scientific-tables-plots-advisor-draft'):make()
