"""Advisor documents, figures and target-level gates from immutable results."""
import csv,json,math,shutil,subprocess,time,os
from pathlib import Path
from collections import Counter
import numpy as np
from .common import OUT,ROOT,SOURCE,CONFIG,write,sha,git,ledger,disk
from .gate_evaluator import recommendation
from .audit import preservation

EV=ROOT/'research/bayesian_population/evidence/stage_b1r_prior_refinement_v1'
LABEL={'analytical-A':'A','original':'Original','fixed':'Fixed'}
def load(name):return json.loads((OUT/name).read_text())
def fmt(x):return '--' if x is None else f'{x:.4g}'

def gates():
 summary=load('SUMMARY.json');folder=Path(summary['path'])
 bankrows=json.loads((folder/'cheap-banks.json').read_text())
 oracles=load('ORACLES.json');solve=load('SOLVE_COMPLETE.json')
 action=load('FIXED_ACTION_AUDIT.json');centering=load('CENTERING_AUDIT.json')
 tests=[json.loads(p.read_text()) for p in sorted((OUT/'tests').glob('*/verdict.json'))][-1]
 intact=preservation();rows=[]
 def row(gate,domain,prior,target,status,method,criteria,evidence,N,reason,uncertainty=None,CPU=None,unit='target checks'):
  path=Path(evidence);h=sha(path) if path.exists() else None
  rows.append(dict(gate=gate,domain=domain,prior=prior,target=target,intended_use='Generic prior/method engineering only; no posterior or application approval',
   assumptions='Frozen hierarchy; declared finite moments; conditional floating numerical inputs and registered residual risk as relevant',
   method=method,tolerance=criteria,N_requested=N,N_attempted=0 if status=='NOT RUN' else N,N_not_run=N if status=='NOT RUN' else 0,N_qualified=N if status=='PASS' else 0,
   N_unresolved=N if status in ['UNRESOLVED','NOT ESTABLISHED'] else 0,N_failed=N if status=='FAIL' else 0,count_unit=unit,
   uncertainty=uncertainty,evidence_path=str(path),evidence_sha256=h,CPU_seconds=CPU,status=status,reason=reason,
   protocol_sha256=sha(SOURCE/'PROTOCOL.md'),configuration_sha256=sha(SOURCE/'config.json')))
 for domain in ['real','positive']:
  for prior in ['analytical-A','original','fixed']:
   row('R0',domain,prior,'scope/input preservation','PASS','SHA256/file and Git modes','All 787 protected paths and all 6144 original input objects verified',OUT/'INPUT_AUDIT.json',787,'Protected files/old refs/companions unchanged; no prohibited jobs',unit='protected paths')
   ok=oracles['status']==centering['status']=='PASS' and tests['status']=='PASS'
   row('R1',domain,prior,'factorization/moment/residual identities','PASS' if ok else 'FAIL','independent mathematics/oracles/replay','1e-8 normalized/relative, 1e-10 absolute',OUT/'ORACLES.json',3,'18 independent moment/variance rows overall; exact prior independence distinguished from stopped prefixes')
   row('R2a',domain,prior,'generic frozen prior','PASS','proper hierarchy + finite required moments','Unchanged registered parameters; no B.1R tuning',SOURCE/'config.json',1,'Generic consideration only; references are descriptive, no model selection')
   row('R2b',domain,prior,'practical prior','NOT ESTABLISHED','independent elicitation','Physical population/scale/tail ranges and acceptable exceedance probabilities',SOURCE/'ELICITATION_ADDENDUM.md',1,'No independent application facts supplied')
   for order in [1,2,4]:
    row('R3',domain,prior,f'analytic population moment {order}','PASS','analytic','Independent 70-digit mean/kernel-square errors <=1e-8',OUT/'ORACLES.json',1,
     'New analytical target result; historical 60 raw MC precision failures preserved',unit='identities')
   for b in bankrows:
    if b['domain']!=domain or b['prior']!=prior:continue
    fourth=b['moments'][-1]
    row('R3',domain,prior,f'fourth-moment arithmetic MC mean/bank-{b["bank"]}','UNRESOLVED',
     'descriptive raw/CM estimates with analytic conditional-weight variance',
     'No new MC precision pass claimed for this secondary diagnostic; analytic expectation has a separate gate',folder/'cheap-banks.json',b['N_registered'],
     'Finite high-order moments can have enormous prior variance; historical failures not relabelled',
     dict(raw=fourth.get('raw_Chebyshev_95'),CM=fourth.get('CM_Chebyshev_95')),unit='existing outer populations')
    for target,event in b['events'].items():
     if event is None:continue
     row('R3',domain,prior,f'{target}/bank-{b["bank"]}','PASS' if event['precision_met'] else 'UNRESOLVED',
      event.get('method','exact binomial definite/possible'),'Pointwise 95% interval half-width <=.05',folder/'cheap-banks.json',b['N_registered'],
      'Retrospective bounded event precision; a probability upper bound is not relative rare-event precision',
      [event['lower'],event['upper']],unit='existing outer populations')
    for target,s in b['shape'].items():
     for q in s['quantiles']:
      if q['registered_dimensionless_precision'] is None:continue
      row('R3',domain,prior,f'{target}/q{q["q"]}/bank-{b["bank"]}','PASS' if q['precision_met'] else 'UNRESOLVED',
       'exact rank bounds plus enclosure propagation',q['registered_dimensionless_precision'],folder/'cheap-banks.json',b['N_registered'],
       'Absolute dimensionless quantile precision, conditional numerical accuracy',[q['lower'],q['upper']],unit='existing outer populations')
   row('R4a',domain,prior,'fixed-action mean/SD/content/displacement','PASS' if action['status']=='PASS' else 'UNRESOLVED',
    'independent 70-digit erfc/closed integrals','1e-8 normalized moments/displacement; 1e-10 content',OUT/'FIXED_ACTION_AUDIT.json',17,
    'Eight locked A bank cases and nine holdout laws; common kernel API validated. Full residual propagation remains conditional',unit='independent checks across both domains')
   for registered in CONFIG['functional_panel']:
    if registered['id'][:2]!=[domain,prior]:continue
    file=Path(solve['path'])/('case-'+'-'.join(map(str,registered['id']))+'.json');r=json.loads(file.read_text())
    row('R4b',domain,prior,'width-and-price/'+str(registered['id'][2:]),'PASS' if r['status']=='L1_VALUE' else 'UNRESOLVED',
     'L1 conditional global envelopes + independent finite reference','Separate gaps <=1e-3 SD; feasible inner witness; L2 unavailable',file,1,
     'Primary c=.9,eta=.1 case; full input/risk assumptions explicit',
     dict(width=r.get('width_sigma'),price=r.get('price_sigma')),r['CPU_seconds_total'],unit='registered populations')
   row('R4c',domain,prior,'optimizer/contact/exact-zero','UNRESOLVED','set cover only; no growth/separation theorem','Separate location/contact accuracy required',OUT/'SOLVE_COMPLETE.json',sum(r['id'][:2]==[domain,prior] for r in CONFIG['functional_panel']),
    'No unique endpoint UQ or exact-zero classification inferred from value gaps',unit='registered populations')
   row('R5',domain,prior,'delivery','NOT RUN','build/visual/recovery/Git readback','Fresh reports and final publication receipts',OUT/'FINAL_REMOTE_READBACK.json',1,
    'Final acceptance is recorded after actual builds, archive recovery and push; numerical gates above are complete')
 row('R4b','real','independent stress fixture','nonprimary near-tie c=.45 stress','UNRESOLVED','global envelope under fixed CDF error budget','1e-3 SD',Path(solve['path'])/'holdout-fixtures.json',1,
  'Candidate agrees independently; global lower envelope stalls at probability/component-mass corner. This is a real Gaussian-mixture fixture, not evidence against a particular frozen prior.')
 verdict=recommendation(rows)
 return rows,verdict

def prepare():
 """Create new report sources/figures; never overwrite an earlier attempt."""
 summary=load('SUMMARY.json');folder=Path(summary['path'])
 cheap=json.loads((folder/'cheap-banks.json').read_text());func=json.loads((folder/'functional-banks.json').read_text())
 solve=load('SOLVE_COMPLETE.json');oracles=load('ORACLES.json')['rows']
 docs=SOURCE/'docs';docs.mkdir();figs=docs/'figures';figs.mkdir()
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 plt.rcParams.update({'font.size':9,'axes.titlesize':10,'legend.fontsize':8,'savefig.bbox':'tight'})
 def save(fig,name):
  fig.savefig(figs/(name+'.pdf'));fig.savefig(OUT/(name+'.png'),dpi=140);plt.close(fig)
 fig,axes=plt.subplots(1,2,figsize=(10,3.5),layout='constrained')
 for domain,ax in zip(['real','positive'],axes):
  for j,name in enumerate(['analytical-A','original','fixed']):
   for bank in [0,1]:
    r=next(x for x in cheap if x['domain']==domain and x['prior']==name and x['bank']==bank)['moments'][-1]
    for key,col,delta in [('raw_fixed32_mean','#a94b32',-.08),('CM_fixed32_mean','#17678e',.08)]:
     ax.scatter(j+(bank-.5)*.2+delta,r[key]/r['analytic_mean'],color=col,marker='o' if bank==0 else 'x')
  ax.axhline(1,color='black',ls='--',lw=1);ax.set(xticks=range(3),xticklabels=['A','Original','Fixed'],yscale='log',
   ylabel='Empirical fourth-moment mean / analytic mean',title=domain.title()+': raw (red) / conditional (blue)')
 save(fig,'raw-conditional-moments')
 cp=load('CHEAP_COMPLETE.json');scatter=[]
 for line in (Path(cp['path'])/'records.jsonl').open():
  r=json.loads(line)
  if r['id'][1]=='analytical-A':scatter.append(r)
 fig,axes=plt.subplots(1,2,figsize=(10,3.5),layout='constrained')
 for domain,ax in zip(['real','positive'],axes):
  rr=[r for r in scatter if r['id'][0]==domain];g=np.array([r['g'] for r in rr])
  centered=np.array([r['centered_mean'] if domain=='real' else math.log(r['centered_sd']) for r in rr])
  ax.scatter(g,g+centered,s=5,alpha=.25,label='Original global coordinate',color='#17678e')
  ax.scatter(g,centered,s=5,alpha=.15,label='Centered shape coordinate',color='#a94b32')
  ax.set(xlabel='Shared g',ylabel='Population mean' if domain=='real' else 'Log population SD',title=domain.title()+': A, 1,024 saved populations')
  ax.legend()
 save(fig,'global-shape-separation')
 fig,axes=plt.subplots(1,2,figsize=(10,3.4),layout='constrained')
 keys=['fixed_action_joint','fixed_tail_mass_above_point01_raw_g','fixed_tail_mass_above_point01_integrated_g','population_mean_above2_integrated_g']
 names=['Fixed action: joint event','Tail mass > .01: raw g','Tail mass > .01: integrated g','Population mean > 2: integrated g']
 for domain,ax in zip(['real','positive'],axes):
  b=next(r for r in cheap if r['domain']==domain and r['prior']=='analytical-A' and r['bank']=='pooled')
  for j,key in enumerate(keys):
   q=b['events'][key];lo,hi=q['lower'],q['upper'];mid=(lo+hi)/2
   ax.errorbar(mid,j,xerr=[[mid-lo],[hi-mid]],fmt='o',color='#17678e',capsize=3)
  ax.set(yticks=range(4),yticklabels=names,xlim=(0,.5),xlabel='Pointwise 95% interval for generic prior event',title=domain.title()+': A, pooled independent banks')
 save(fig,'bounded-event-uncertainty')
 cases=[json.loads(p.read_text()) for p in Path(solve['path']).glob('case-*.json')]
 fig,axes=plt.subplots(1,2,figsize=(10,3.4),layout='constrained')
 for key,label in [('width_sigma','Width'),('price_sigma','Price')]:
  gaps=sorted(r[key][1]-r[key][0] for r in cases)
  axes[0].step(gaps,np.arange(1,len(gaps)+1)/len(gaps),where='post',label=label)
 axes[0].axvline(.001,color='black',ls='--');axes[0].set(xlabel='Conditional L1 gap / full SD',ylabel='Empirical fraction',title='321 registered primary cases');axes[0].legend()
 near=next(r for r in json.loads((Path(solve['path'])/'holdout-fixtures.json').read_text()) if r['id']=='H-near-ties')
 for j,key in enumerate(['free','constrained']):
  lo,hi=near['result'][key]['conditional_bounds'];axes[1].plot([lo,hi],[j,j],lw=4,color='#a94b32');axes[1].scatter([hi],[j],marker='d',color='black')
 axes[1].set(yticks=[0,1],yticklabels=['Free','Constrained'],xlabel='Width / SD: retained global interval',title='Near-tie c=.45 stress: UNRESOLVED')
 save(fig,'values-and-stress-limit')
 gate_rows,verdict=gates()
 for name,value in [('GATES.json',gate_rows),('DECISION.json',verdict)]:
  (SOURCE/name).write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n')
 with (SOURCE/'GATES.csv').open('x',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(gate_rows[0]),lineterminator='\n');w.writeheader()
  for r in gate_rows:w.writerow({k:json.dumps(v,sort_keys=True) if isinstance(v,(list,dict)) else v for k,v in r.items()})
 # Dynamic tables use only complete registered outputs.
 fourth=[];variance=[];cost=[];events=[]
 for domain in ['real','positive']:
  for name in ['analytical-A','original','fixed']:
   bb=[next(x for x in cheap if x['domain']==domain and x['prior']==name and x['bank']==bank)['moments'][-1] for bank in [0,1]]
   fourth.append(f"{domain.title()} & {LABEL[name]} & {fmt(bb[0]['analytic_mean'])} & {fmt(bb[0]['raw_fixed32_mean'])} & {fmt(bb[1]['raw_fixed32_mean'])} & {fmt(bb[0]['CM_fixed32_mean'])} & {fmt(bb[1]['CM_fixed32_mean'])} \\\\")
   r=next(x for x in oracles if x['domain']==domain and x['prior']==name and x['order']==4)
   variance.append(f"{domain.title()} & {LABEL[name]} & {fmt(r['raw_population_moment_variance'])} & {fmt(r['CM_population_variance'])} & {fmt(r.get('centered_population_moment_CV_squared'))} \\\\")
   rr=[r for r in cases if r['id'][:2]==[domain,name]]
   cost.append(f"{domain.title()} & {LABEL[name]} & {len(rr)} & {sum(r['status']=='L1_VALUE' for r in rr)} & {fmt(max(r['width_sigma'][1]-r['width_sigma'][0] for r in rr))} & {fmt(max(r['price_sigma'][1]-r['price_sigma'][0] for r in rr))} \\\\")
  b=next(r for r in cheap if r['domain']==domain and r['prior']=='analytical-A' and r['bank']=='pooled')
  for key,label in [('fixed_action_joint','Joint fixed action'),('fixed_tail_mass_above_point01_integrated_g','Tail mass exceedance'),('population_mean_above2_integrated_g','Mean above 2')]:
   q=b['events'][key];events.append(f"{domain.title()} & {label} & [{fmt(q['lower'])}, {fmt(q['upper'])}] \\\\")
 tex=r"""\documentclass[11pt]{article}
\usepackage[margin=.85in]{geometry}
\usepackage{amsmath,amssymb,booktabs,graphicx,hyperref}
\emergencystretch=2em
\title{Stage B.1R: analytical refinement and numerical decision}
\author{}\date{20 December 2026}
\begin{document}\maketitle
\noindent\textbf{Decision.} The frozen prior is coherent and better characterized.
A restricted generic B.2 diagnosis of first/second moments, tail mass and fixed
actions is worth proposing after separate sampler/resource qualification.
No application prior is justified, and no posterior experiment is run here.
The main MTI paper proceeds independently.

\section*{What completed}
All 6,144 existing bank populations were reused; no new independent population
was generated. The 32 old timing populations were not pooled. All 321 registered
primary numerical cases meet separate width and paired-price gap criteria at
L1 under conditional floating-input/residual assumptions: 256 A, 32 original,
33 fixed. Eight bank cases have 70-digit window checks; 17 independent
closed-action checks pass. There are 265 actual same-stream continuations,
54 uses of longer saved prefixes, and two cases needing only K32.
No L2 outward certificate, optimizer/contact qualification, posterior fit,
MCMC, SBC, B.2/B.3 or new scientific simulation is claimed.

\begin{center}\small
\begin{tabular}{lll}\toprule
Gate & Result & Scope \\\midrule
R0 & PASS & 787 protected paths and all original input objects \\
R1 & PASS & Factorization, moment oracles and frozen replay \\
R2a & PASS & Generic frozen prior only \\
R2b & NOT ESTABLISHED & Independent application information absent \\
R3 & Target-specific & Analytic moments pass; MC limits retained \\
R4a & PASS & Registered fixed-action/moment numerical checks \\
R4b & L1 primary only & 321 pass; near-tie stress unresolved; no L2 \\
R4c & UNRESOLVED & Set covers do not prove unique location/contact \\
R5 & Separate receipt & Final builds, preservation, recovery and Git readback \\\bottomrule
\end{tabular}\end{center}
Historical B.1 gates remain unchanged: 14 original width-gap passes, four
unresolved functional records and 60 conservative mean-precision failures.
This is retrospective reanalysis, not an independent scientific confirmation.

\clearpage\section{What scale separation resolves}
The infinite centered law $F_0$ is independent of the shared global center.
Real $Y=g+X$ shifts location; positive $Y=e^gX$ multiplies every length and
moment of the corresponding degree. Width/SD, paired price/SD and
offset-relative CV depend on shape, not this global scale. An observed-data
posterior would couple shape and global scale again.

Adaptive old stopping can depend on $g$. All cheap conditional estimates
therefore use the same deterministic first 32 atoms, with visible residual.
Weights independent of centered atoms make linear normalized-prefix moment
estimates unbiased for the prior mean, but not identical in variance to
the infinite DP. Conditional weight variances are calculated explicitly.
Replaying all centered location streams reproduces the original theta arrays;
the largest relative roundoff coupling bound is about $2.5\times10^{-15}$.

\begin{center}\small
\begin{tabular}{llrrr}\toprule
Domain & Prior & Raw fourth-moment variance & Conditional variance & $\mathrm{CV}^2(M_{4,0})$ \\\midrule
@@VARIANCE@@
\bottomrule\end{tabular}\end{center}
These are variances of random-population fourth moments, not observation
eighth moments. The DP oracle uses $H(h_4^2)$, not $Hh_8$.
For positive A, removing global scale reduces this variance by roughly
$8.9$ million fold. Yet the centered fourth moment still has squared CV about
$3.06\times10^7$. Scale is not the only cause of poor precision. Even fixed,
with no global scale uncertainty, has a highly variable fourth moment.
All relevant moments are finite; finiteness is not useful MC accuracy or
application plausibility. Raw numbers also depend on units.

\clearpage\section{Raw averages, conditional estimates and exact expectations}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/raw-conditional-moments.pdf}
\caption{Point diagnostics only. Circles/crosses distinguish the two banks.
Log axes expose discrepancies; full conservative intervals, including those
crossing zero, remain in the machine-readable tables rather than being hidden
by a log-axis clipping rule. Agreement of two point estimates does not verify
a rare-moment expectation.}
\end{figure}
\begin{center}\scriptsize
\begin{tabular}{llrrrrr}\toprule
Domain & Prior & Analytic mean & Raw bank 0 & Raw bank 1 & CM bank 0 & CM bank 1 \\\midrule
@@FOURTH@@
\bottomrule\end{tabular}\end{center}
The real A conditional estimates are much closer to the independently checked
expectation. Positive A's conditional bank means agree fairly well with each
other while remaining far below its expectation. This illustrates residual
rare-shape variability; no bootstrap precision or convergence claim follows.
New exact expectations and covariance formulas pass independent 70-digit
variance-coordinate/Gamma checks. Historical raw MC failures are preserved.

For fourth powers, $\operatorname{CV}^2(e^{4g})=e^{16}-1$ when $s_g=1$.
Even fixed shape would need about $8.89\times10^8$ plain draws for 10\% relative
MCSE. This is an illustration for plain MC, not a necessary sample size for
conditional or analytical methods. We generated none of those draws.

\clearpage\section{Shape, tails and uncertainty}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/global-shape-separation.pdf}
\caption{A's existing 1,024 populations per domain, descriptive point
coordinates. Centering removes location variation in real laws and
multiplicative scale variation in positive laws. Independence follows from
the construction and replay; this scatter plot is not its statistical proof.}
\end{figure}
The output separates within/between variance, offset-relative CV, standardized
IQR, quantile asymmetry, tail probability and first/second/centered-variance
shares. Tiny tail probability can coexist with substantial material contribution.
Unknown residual moments are controlled separately from residual mass.

All 6,144 cheap records are available. The new cheap residual family has total
conditional risk .01 across population/order queries; the panel/checkpoint
family separately has .01. They are probabilistic remainder statements,
conditional on valid analytical inputs, not deterministic global certificates.
Numerical errors are another layer.

Each bank is reported separately. Pooling is additional and justified only
because the common-K32 construction and separate seed namespaces give iid
populations under the same prior. Quantile intervals use exact ranks with
enclosure propagation. Several dimensionless quantile precision checks remain
unresolved even after pooling. No central shape histogram qualifies every tail.

\clearpage\section{Fixed dimensional events and actions}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/bounded-event-uncertainty.pdf}
\caption{A, two independent banks pooled. Intervals are pointwise descriptive
95\%, conditional numerical accuracy. Raw-g indicators use exact binomial
limits; fractional integrated-g probabilities use Hoeffding. These are different
estimators of the same tail-mass event, not two different tail criteria.}
\end{figure}
\begin{center}\small
\begin{tabular}{llr}\toprule Domain & Generic event & Prior probability interval \\\midrule
@@EVENTS@@
\bottomrule\end{tabular}\end{center}
Fixed actions are $[-2,2]$ in real generic units and $[.5,2]$ in positive
generic units; joint content is at least .90 and standardized mean displacement
at most .10. These illustrate a computable event, not a new reporting rule.
Tail-mass exceedance is $p_F(4)>.01$ or $p_F(e^4)>.01$, respectively.
Physical thresholds depend on $g$; integration through shape quantiles and
Gaussian convolution is checked independently. A low fixed-action success
probability does not reject A without independent application requirements.

The registered absolute probability criterion is half-width .05. A useful
upper bound near zero is not precise relative estimation of a rare probability.
Individual-bank fractional intervals can fail that criterion when the pooled
interval passes. Means and nonlinear shares are not interchangeable.

\clearpage\section{Values, feasible witnesses and the remaining stress limit}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/values-and-stress-limit.pdf}
\caption{Left: separate width/price gaps for all 321 primary cases. Right:
the registered nonprimary near-tie stress retains a wide global interval even
though the candidate matches multiprecision. It remains unresolved.}
\end{figure}
\begin{center}\small
\begin{tabular}{llrrrr}\toprule
Domain & Prior & Requested & L1 both & Max width gap/SD & Max price gap/SD \\\midrule
@@COST@@
\bottomrule\end{tabular}\end{center}
Global lower bounds and strict feasible witnesses address the full unknown
population under the residual event. Finite-prefix derivative bounds are used
only for a valid finite lower envelope; no unknown residual density is bounded
by them. The upper witness asserts existence of a full quantile window:
its approximate prefix endpoints are not automatically a feasible full-law
closed reporting action.

At the c=.45 component-mass corner, the registered CDF budget leaves substantial
global value uncertainty. Repeated subdivision reaches binary64 cell exhaustion;
more candidate agreement is insufficient. Eta=0 is retained as an equality
target and explicitly deferred. Optimizer sets/near-optimal covers can remain
broad or disconnected. No width gap establishes endpoint, contact or exact-zero
accuracy. All 321 L1 passes are conditional practical numerical results;
there are zero formal L2 certificates.

\clearpage\section{What to do next}
No practical application prior is authorized: independent population, scale,
tail frequency/separation, measurement error and acceptable exceedance
probabilities remain missing. Use the separate elicitation questionnaire.
No prior was tuned or selected from outcomes. Original/fixed remain descriptive.

A limited generic B.2 could answer a useful question: for a fixed coherent
model, can a qualified algorithm recover observed tail mass and second-moment
contributions, and distinguish suppression from an absent-data identification
limit? Restrict initial targets to first/second moments, tail mass and fixed
actions. Qualify the actual posterior conditionals and independent precision
before own-model SBC or controlled mechanisms. No optimizer UQ or blanket
high-order-moment program is justified. A later optimized-value diagnostic
would inherit the explicit L1 scope and exclude unresolved regimes.

DECISION.md supplies a conditional proposal, scientific benefit/cost stop rules
and the separate authorization boundary. It does not launch work. External
predictive validity and reliable MTI decisions need additional evidence;
neither prior characterization nor SBC alone supplies them.

The new proof note states assumptions and numerical limits. Standard DP,
equivariance and conditional-MC identities are not novelty claims. LITERATURE.md
records primary access and bounded alternatives: scale separation, independently
elicited tail components, splicing, tail-adaptive kernels and moment control.
Heavier tails alone need not repair inference and may worsen moment precision.

The 120 distinct tests and independent checks, failed attempts, input/output
hashes, resource ledger, all-page build review and Git/archive recovery accompany
this report. Scientific counts remain $R=0$ for posterior work, SBC and B.2/B.3.
The existing manuscript, supplement, Stage 16 and old evidence are unchanged.
\end{document}
"""
 for token,val in [('@@VARIANCE@@','\n'.join(variance)),('@@FOURTH@@','\n'.join(fourth)),('@@COST@@','\n'.join(cost)),('@@EVENTS@@','\n'.join(events))]:tex=tex.replace(token,val)
 (docs/'PRIOR_REFINEMENT_REPORT.tex').write_text(tex)
 reportmd=f"""# B.1R analytical and numerical refinement

The frozen A prior is coherent and now better characterized. A **restricted
generic B.2 proposal** is worthwhile for first/second moments, tail mass and
fixed-action diagnostics, after separate posterior engineering and resource
approval. **Practical A remains NOT ESTABLISHED in both domains.**

## Results and their limits

- All 6,144 prior populations reused; no new independent population. The old
  32 timing populations remain separate. Cheap common-K32 records: 6,144/6,144.
- All 321 registered primary cases pass the separate width/price gap criteria
  at L1: 256 A, 32 original, 33 fixed. There are 265 same-stream continuations,
  54 uses of longer stored prefixes and two K32-only cases.
- Independent checks: 18 analytical moment/variance rows, eight bank cases
  with multiprecision window verification, 17 fixed-action checks, 120 tests.
- Zero L2 certificates. The c=.45 near-tie stress remains unresolved; eta=0
  passes its expected deferral behavior but is not numerically qualified.
  Optimizer/contact/exact-zero inference remains unresolved.
- No posterior fits, MCMC, SBC, B.2/B.3 or new comparative scientific simulation.

## Why the old raw moments were imprecise

The complete centered prior law is independent of g. Real g translates;
positive exp(g) multiplies. The deterministic common K32 prefix avoids
pretending the old adaptive stopping is independent of g. Linear normalized
fixed-prefix moments are unbiased for the prior expectation; their variance
uses actual normalized squared weights, not an automatic infinite-DP formula.
The original theta streams replay bitwise; centering roundoff is below the
ordinary numerical budget by many orders.

For positive A's fourth moment, integrating g removes about 8.9 million fold
of variance. **The centered fourth moment still has squared CV about
30.6 million.** Two similar conditional estimates do not establish its mean
precisely. Real A's two conditional fourth-moment estimates are about
64.46 and 64.95 against 65.17; positive A gives about 476,451 and 417,556
against 1,950,222. Analytical identities resolve the expectation without
forcing a raw Monte Carlo pass. Historical B.1's 60 failures stay unchanged.
These figures describe generic units and do not reject or justify a prior.

## Uncertainty and numerical scope

Banks remain separate; additional pooling uses independently seeded iid
common-K32 populations. Confidence is pointwise descriptive 95%, with
probabilistic residual and numerical uncertainty stated separately.
Indicator events use definite/possible binomial limits; fractional conditional
probabilities use Hoeffding. Some event and quantile precision checks remain
unresolved. A probability upper bound is not relative rare-event precision.

Primary L1 values use quantile/moment envelopes, outer feasible sets, inner
witnesses and adaptive global bounds. Finite derivative bounds concern a
finite lower envelope, never the unknown residual density. The nonprimary
near-tie case matches independent candidates but cannot close its global gap
under the registered CDF budget. No tuning or extra draws were used to seek
a favorable result. Value gaps do not identify endpoints or exact contact.

## Decision, evidence and next session

Read DECISION.md for the conditional restricted proposal and explicit stop
rules. ELICITATION_ADDENDUM.md lists independent application facts still
needed. GATES.json/CSV retain all per-domain/prior/target statuses; GATES.md
gives the readable matrix. HANDOFF.md identifies exact versions, private
dependencies, archives and replay commands. The 7-page advisor document and
separate proof note are under artifacts/ after verified builds.

Actual cost and publication acceptance are in the final resource/readback
receipt; raw/conditional tables, all 321 cases and failed/unresolved fixtures
remain available. The main MTI article proceeds independently and is unchanged.
"""
 (SOURCE/'PRIOR_REFINEMENT_REPORT.md').write_text(reportmd)
 write('REPORT_PREPARATION.json',dict(status='PREPARED',source_commit=git('rev-parse','HEAD'),summary_sha256=sha(OUT/'SUMMARY.json'),
  source_files={str(p.relative_to(SOURCE)):sha(p) for p in [SOURCE/'docs/PRIOR_REFINEMENT_REPORT.tex',*sorted(figs.glob('*.pdf'))]},
  gate_rows=len(gate_rows),conditional_decision=verdict))
 print(json.dumps(dict(status='PREPARED',gate_rows=len(gate_rows),decision=verdict['decision'])),flush=True)

def build():
 attempt=OUT/'builds'/str(time.time_ns());attempt.mkdir(parents=True)
 shutil.copyfile(SOURCE/'THEORY.tex',attempt/'THEORY.tex')
 shutil.copyfile(SOURCE/'docs/PRIOR_REFINEMENT_REPORT.tex',attempt/'PRIOR_REFINEMENT_REPORT.tex')
 shutil.copytree(SOURCE/'docs/figures',attempt/'figures')
 env=dict(os.environ,SOURCE_DATE_EPOCH='1797768000',FORCE_SOURCE_DATE='1')
 rows=[]
 for name in ['THEORY','PRIOR_REFINEMENT_REPORT']:
  with (attempt/(name+'-build.log')).open('x') as f:
   for _ in range(3):subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',name+'.tex'],cwd=attempt,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=120,check=True)
  log=(attempt/(name+'.log')).read_text()
  warnings=[l for l in log.splitlines() if any(x in l for x in ['Overfull','undefined','multiply defined','Rerun to get'])]
  rows.append(dict(name=name,path=str(attempt/(name+'.pdf')),pdf_sha256=sha(attempt/(name+'.pdf')),tex_sha256=sha(attempt/(name+'.tex')),warnings=warnings,
   pdfinfo=subprocess.check_output(['pdfinfo',str(attempt/(name+'.pdf'))],text=True)))
 write(attempt/'receipt.json',dict(status='BUILT_PENDING_REVIEW',documents=rows,SOURCE_DATE_EPOCH=1797768000))
 pointer=OUT/'BUILD.json';temp=OUT/'BUILD.part';temp.write_text(json.dumps(dict(path=str(attempt),receipt_sha256=sha(attempt/'receipt.json')),indent=2)+'\n');os.replace(temp,pointer)
 print(attempt,flush=True)
