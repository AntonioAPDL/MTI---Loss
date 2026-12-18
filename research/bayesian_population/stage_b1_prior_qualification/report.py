"""Prepare new advisor report/figures only from the complete locked prior banks."""
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
from scipy.stats import invgamma
from .common import OUT,SOURCE,CONFIG,sha,write
from .prior import specification
from .study import record_path

LABEL={'analytical-A':'A','original':'Original','fixed':'Fixed'}
COLORS={'analytical-A':'#17668d','original':'#b84c35','fixed':'#4b8343'}
def fmt(x):return '--' if x is None else f'{x:.4g}'

def main():
 receipt=json.loads((OUT/'ANALYSIS.json').read_text());analysis=Path(receipt['path'])
 if sha(analysis/'banks.json')!=receipt['banks_sha256']:raise RuntimeError('analysis checksum mismatch')
 report=json.loads((analysis/'banks.json').read_text());banks=report['banks']
 docs=SOURCE/'docs';docs.mkdir();figs=docs/'figures';figs.mkdir()
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 plt.rcParams.update({'font.size':9,'axes.titlesize':10,'legend.fontsize':7,'savefig.bbox':'tight'})
 def save(fig,name):
  fig.savefig(figs/(name+'.pdf'));fig.savefig(OUT/(name+'.png'),dpi=150);plt.close(fig)
 # Fixed IDs 0,1,2,3: no attractive-draw selection.
 fig,axes=plt.subplots(1,2,figsize=(10,3.3),layout='constrained')
 for domain,ax in zip(CONFIG['domains'],axes):
  x=np.linspace(-8,8,500) if domain=='real' else np.linspace(-6,8,500)
  for name in CONFIG['priors']:
   p=specification(name,domain)
   for i in [0,1,2,3]:
    r=json.loads(record_path(domain,name,0,i).read_text())
    if not r.get('prefix_checkpoint'):continue
    cp=json.loads(Path(r['prefix_checkpoint']).read_text())
    with np.load(cp['arrays'],allow_pickle=False) as z:
     w=z['w']/z['w'].sum();m=z['theta'];v=z['v']
     y=(np.exp(-.5*((x[:,None]-m)/np.sqrt(v))**2)/np.sqrt(2*math.pi*v))@w
    ax.plot(x,y,color=COLORS[name],alpha=.25,lw=.8)
   normz=invgamma.cdf(p.variance_max,3,scale=.25)-invgamma.cdf(p.variance_min,3,scale=.25)
   def integrand(v):
    variance=p.global_sd**2+(1+1/p.mean_precision)*v
    return np.exp(-.5*(x-p.center)**2/variance)/math.sqrt(2*math.pi*variance)*invgamma.pdf(v,3,scale=.25)/normz
   marginal,error=quad_vec(integrand,p.variance_min,p.variance_max,epsabs=1e-9,epsrel=1e-8)
   ax.plot(x,marginal,color=COLORS[name],ls='--',lw=1.4,label=LABEL[name]+' marginal')
  ax.set(xlabel='Z' if domain=='real' else 'log X',ylabel='Density in displayed coordinate',title=domain.title()+': four fixed population IDs / prior')
  ax.legend()
 save(fig,'prior-densities')
 flat=list(csv.DictReader((analysis/'replicate-summary.csv').open()))
 fig,axes=plt.subplots(2,3,figsize=(10,6),layout='constrained')
 for row,domain in enumerate(CONFIG['domains']):
  for col,key in enumerate(['mean','sd','CV' if domain=='positive' else 'raw_fourth']):
   ax=axes[row,col]
   for name in CONFIG['priors']:
    selected=[r for r in flat if r['domain']==domain and r['prior']==name]
    x=sorted(float(r[key]) for r in selected if r[key] and r['status']!='FAILED')
    if x:ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',label=f'{LABEL[name]} ({len(x)}/1024)',color=COLORS[name])
   ax.set(xlabel=key.replace('_',' '),ylabel='Empirical CDF',title=domain.title()+' random-population prior')
   if key!='mean' or domain=='positive':ax.set_xscale('log')
   ax.legend()
 save(fig,'population-moments')
 fig,axes=plt.subplots(1,2,figsize=(10,3.5),layout='constrained')
 tailrows=[]
 for domain,ax in zip(CONFIG['domains'],axes):
  for name in CONFIG['priors']:
   probabilities=[];shares=[]
   for bank in [0,1]:
    for i in range(512):
     r=json.loads(record_path(domain,name,bank,i).read_text())
     if r['status']=='FAILED':continue
     tails=[t for t in r['tail_queries'] if t['name'] in (['left_4','right_4'] if domain=='real' else ['right_exp4'])]
     probabilities.append(sum(t['probability'] for t in tails));shares.append(sum(t['centered_variance_share'] for t in tails))
   ax.scatter(probabilities,shares,s=5,alpha=.25,color=COLORS[name],label=LABEL[name])
  ax.set_xscale('symlog',linthresh=1e-6)
  ax.set(xlim=(0,1),ylim=(0,1),xlabel='Tail probability (symlog; linear below 1e-6)',ylabel='Centered variance fraction',title='Real |Z|>4' if domain=='real' else 'Positive X>exp(4)')
  ax.legend()
 save(fig,'tail-contributions')
 fig,axes=plt.subplots(2,2,figsize=(10,6),layout='constrained')
 for row,domain in enumerate(CONFIG['domains']):
  for col,key in enumerate(['width_over_sigma','price_over_sigma']):
   ax=axes[row,col]
   for name in CONFIG['priors']:
    selected=[r for r in flat if r['domain']==domain and r['prior']==name and r['functional_selected']=='True']
    x=sorted(float(r[key]) for r in selected if r[key] and r['functional_status']=='REFINED_APPROXIMATION')
    if x:ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',color=COLORS[name],label=f'{LABEL[name]} ({len(x)}/128)')
   ax.set(xlabel='Width / prefix SD' if col==0 else 'Paired candidate price / prefix SD',ylabel='Empirical CDF',title=domain.title()+': refined approximations')
   ax.legend()
 save(fig,'prior-functionals')
 conditional=json.loads((OUT/'conditional-mechanisms.json').read_text())
 fig,axes=plt.subplots(1,2,figsize=(10,3.4),layout='constrained')
 for domain,ax in zip(CONFIG['domains'],axes):
  for name in CONFIG['priors']:
   selected=[r for r in conditional['rows'] if r['domain']==domain and r['prior']==name and r['g']==0 and r['n']==1 and r['scatter_variance']==0 and r['status']=='PASS']
   x=[r['separation'] for r in selected]
   y=[r['predictive_mean'] if domain=='real' else r['predictive_raw_moments']['1']/math.exp(r['separation']) for r in selected]
   ax.plot(x,y,'o-',color=COLORS[name],label=LABEL[name])
  if domain=='real':ax.plot([-8,8],[-8,8],'k:',lw=1,label='Observed coordinate')
  else:ax.axhline(1,color='k',ls=':',lw=1,label='No mean change');ax.set_yscale('log')
  ax.set(xlabel='Fixed transformed observation z; g=0',ylabel='Conditional predictive mean' if domain=='real' else 'E[X new | fixed cluster,g] / exp(z)',title=domain.title()+': singleton algebra, no fits')
  ax.legend()
 save(fig,'singleton-contrasts')
 analytic=json.loads((OUT/'analytic-priors.json').read_text())['rows']
 table='\n'.join(f"{r['domain'].title()} & {LABEL[r['name']]} & {fmt(r['E_predictive_2'])} & {fmt(r['E_predictive_4'])} & {fmt(r['E_population_variance'])} \\\\" for r in analytic)
 functional=[];means=[];tailmeans=[]
 for domain in CONFIG['domains']:
  for name in CONFIG['priors']:
   bb=[b for b in banks if b['domain']==domain and b['prior']==name]
   functional.append(f"{domain.title()} & {LABEL[name]} & 128 & {sum(b['N_functional_approximate'] for b in bb)} & {sum(b['N_functional_value_precision_met'] for b in bb)} & 0 \\\\")
   values=[next(r for r in b['summaries'] if r['target']=='raw4') for b in bb]
   means.append(f"{domain.title()} & {LABEL[name]} & {fmt(values[0]['point_mean'])} & {fmt(values[1]['point_mean'])} & {fmt(values[0]['top_one_percent_share'])} & {fmt(values[1]['top_one_percent_share'])} \\\\")
   target='right_4' if domain=='real' else 'right_exp4'
   r=next(t for t in bb[0]['tail_means'] if t['tail']==target and t['quantity']=='no_rare_100')
   z=next(t for t in bb[0]['tail_means'] if t['tail']==target and t['quantity']=='no_rare_500')
   tailmeans.append(f"{domain.title()} & {LABEL[name]} & {fmt(r['prefix_mean'])} & [{fmt(r['lower'])}, {fmt(r['upper'])}] & {fmt(z['prefix_mean'])} & [{fmt(z['lower'])}, {fmt(z['upper'])}] \\\\")
 failed=sum(b['N_failed'] for b in banks);precision=sum(b['N_functional_value_precision_met'] for b in banks)
 tex=r'''\documentclass[11pt]{article}
\usepackage[margin=0.85in]{geometry}
\usepackage{amsmath,amssymb,booktabs,graphicx,hyperref}
\emergencystretch=2em
\title{Stage B.1: full-hierarchy prior characterization}
\author{}\date{18 December 2026}
\begin{document}\maketitle
\noindent\textbf{Advisor decision.} The bounded generic prior investigation is complete.
Design A remains a coherent mathematical reference, but no application prior is
qualified in either domain. Independent physical scale, rare-frequency/separation,
tail-contribution bounds and acceptable prior exceedance probabilities are absent.
Numerical and Monte Carlo precision remain target-specific. Do not start B.2
posterior qualification automatically. The main MTI article proceeds independently.

\section*{What was actually run}
There are 6,144 independent full-hierarchy prior populations: two independent
banks of 512 for each of three frozen specifications in each of two domains.
Each population has one shared Gaussian global center, conditional independent
atoms, infinite DP sticks and an explicitly controlled remainder. A separate
32-population cost pilot is not pooled. The 768 functional IDs were fixed
before outputs. There were @@FAILED@@ failed population records; all IDs,
refinements and failed/unresolved targets remain in denominators.
No data-conditioned population, posterior chain, allocation simulation, MCMC,
SBC, mechanism experiment, comparative pilot or confirmation was run. Scientific
$R=0$ for this stage; prior populations are counted separately as $N_{\rm prior}$.

\begin{center}\small
\begin{tabular}{lll}\toprule
Gate & Result & Meaning \\\midrule
G0 & PASS & Registered isolated scope and preserved baseline \\
G1 & PASS & Independent mathematical/generator fixtures \\
G2 & NOT ESTABLISHED & No application elicitation bounds \\
G3 & Target-specific / unresolved & Full banks complete; MC precision varies \\
G4 & UNRESOLVED & Approximate values; no formal location/contact certificate \\
G5 & PASS, limited scope & Conditional algebra; prospective B.2/B.3 unrun \\
G6 & Separate receipt & Tests, builds, visual review and Git readback \\\bottomrule
\end{tabular}\end{center}
The immutable registration, source SHA locks, independent checks, exact output
manifest, preservation checks and final delivery receipt accompany this
report. Scientific adverse outcomes in old studies and all Stage A artifacts
remain unchanged. No prior is selected as a winner from these references.

\clearpage\section{Prior meaning and predictive versus population uncertainty}
All results use declared coordinates $o=0,s=1$, not an elicited measurement
scale. Real $Y=Z$ and positive $Y=\exp Z$ have Normal$(\theta,v)$ kernels;
the joint restricted-NIG/global hierarchy is unchanged. The global center is
shared within a population, not averaged independently across components.
\begin{center}\small
\begin{tabular}{llrrr}\toprule
Domain & Prior & $\mathrm E Y^2$ & $\mathrm E Y^4$ & $\mathrm E\sigma_F^2$ \\\midrule
@@ANALYTIC@@
\bottomrule\end{tabular}\end{center}
All polynomial predictive moments exist, hence those random-population moments
are almost surely finite. Finiteness is neither practical plausibility nor
posterior consistency. In real A, predictive variance is about 4.624 but expected
within-population variance is about .374: most remaining variance concerns the
unknown population center. Positive A's fourth moment is about 1.95 million.
Fixed changes several restrictions jointly; its smaller moment is not evidence
of calibration or superiority.
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/prior-densities.pdf}
\caption{Thin curves: normalized prefixes for fixed IDs 0--3, bank 0, with
retained residual diagnostics. Dashed curves: numerical marginal predictive
density integrating the global hierarchy. Positive display is density of
$\log X$, not raw $X$. Finite plot windows are not support bounds.}
\end{figure}

\clearpage\section{Independent random-population summaries and rare moments}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/population-moments.pdf}
\caption{Descriptive pooled empirical CDFs from two independent prior banks.
Legends retain available/registered population counts. Log axes expose scale
variation. Exact order-statistic uncertainty and residual-risk level shifts are
provided separately for each bank in the machine-readable tables.}
\end{figure}
\begin{center}\small
\begin{tabular}{llrrrr}\toprule
 & & \multicolumn{2}{c}{Empirical mean of population fourth moment}
 & \multicolumn{2}{c}{Top 1\% share} \\
Domain & Prior & Bank 0 & Bank 1 & Bank 0 & Bank 1 \\\midrule
@@FOURTH@@
\bottomrule\end{tabular}\end{center}
Fourth-moment arithmetic averages can be dominated by a few populations.
Two banks agreeing does not verify a rare-tail analytic expectation. Conservative
Chebyshev bounds use analytic moments up to order eight and a stopping-time-safe
expected prefix bias bound; they can be very wide. Quantile bands use exact
binomial ranks with familywise allocations, not component counts. Failed or
unbounded targets are unresolved. No sample-size expansion was selected after
looking at these outcomes. All 60 registered conservative mean precision
checks remain unresolved at the meaningful-scale criterion.

\clearpage\section{Tail probability, material contribution and sample absence}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/tail-contributions.pdf}
\caption{Prefix point diagnostics: small tail mass can carry a large fraction
of centered population variance. Real panels combine both tails beyond 4;
positive panels use $X>\exp(4)$. Residual mass alone is insufficient; first,
second and fourth omitted moments have separate conditional risk bounds.}
\end{figure}
For a specific population, no observation in its tail has probability
$(1-p_F)^n$. Integrating this quantity over prior populations is different
from $(1-\mathrm E p_F)^n$. The following bank-0 values illustrate uncertainty
for the right-tail threshold 4 (real) or $\exp(4)$ (positive). All thresholds
were fixed generically, not chosen as application plausibility cutoffs.
\begin{center}\scriptsize
\begin{tabular}{llrrrr}\toprule
Domain & Prior & $n=100$ mean & uncertainty & $n=500$ mean & uncertainty \\\midrule
@@ABSENCE@@
\bottomrule\end{tabular}\end{center}
These are bounded-query Hoeffding intervals with declared multiplicity and
residual endpoints, conditional on numerical kernel accuracy. They are prior
implications, not observed sample counts, posterior approval or sampling
reliability. Signed first, absolute first, raw second and centered variance
contributions remain distinct in the complete output tables.

\clearpage\section{Paired functional values and limits of numerical precision}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/prior-functionals.pdf}
\caption{Same-population constrained width and paired candidate price, divided
by prefix SD, at $c=.90,\eta=.10$. All selected IDs are retained in the
available/128 legends. Endpoints are representative only; a point zero is not
an exact zero-price event. These curves do not qualify posterior inference.}
\end{figure}
\begin{center}\small
\begin{tabular}{llrrrr}\toprule
Domain & Prior & Selected & Approximate & Width criterion & Formal certificates \\\midrule
@@FUNCTIONALS@@
\bottomrule\end{tabular}\end{center}
Across the 768 selected populations, @@PRECISION@@ meet the registered
conditional constrained/free width criterion; this count is not a separate
price-precision pass. Global monotone-cell lower bounds,
strict residual-feasible incumbents and paired price intervals are retained.
Ordinary floating CDF/quantile inputs lack outward rounding, so there are
zero formal enclosure certificates. Width/price, endpoints, signed tilt,
contact allowance and exact zero-price events have separate gates. No
global unimodality, arbitrary selector continuity or automatic BvM is assumed.
The original records retain 48 reversed few-ulp quantile brackets and two
unordered bounded tail-ratio intervals. A same-prefix review of all 49,152
quantile queries, using the registered CDF budget, leaves no inverse query
unresolved; its accuracy remains conditional. The two ratio cases use full
structural uncertainty. No new independent populations were generated.

\clearpage\section{Conditional mechanisms and next scientific decision}
\begin{figure}[htbp]\centering
\includegraphics[width=\linewidth]{figures/singleton-contrasts.pdf}
\caption{Deterministic conditional restricted-NIG calculations at fixed
allocation and global center. Positive values integrate variance before
exponentiation. They are not marginal DP posterior fits or causal ablations.}
\end{figure}
The 1,008 registered conditional rows contain 126 inapplicable singleton-scatter
cases, explicitly marked. A singleton's global-center weight is .2 for A and
$2/3$ for fixed. The 36 contrast rows comprise six baseline rows,
three real-domain upper-bound checks with no parameter change, and 27
substantive one-factor changes. Twelve hypothetical
frequency/separation rows separate algebraic mechanisms without simulating a
new candidate. An actually observed tail may be suppressed through location,
variance, allocation, weight or exploration; fixed-cluster algebra alone cannot
identify the cause. Preserving every extreme is not intrinsically optimal.

\textbf{Recommendation.} Obtain the independent expert information listed in
ELICITATION.md; retain these generic characterizations and their precision
limits. Do not tune A to the old 192 outcomes or declare an application winner.
If a domain and prior bounds become defensible, propose B.2 numerical/sampler
qualification, independent precision and own-model SBC, followed by controlled
mechanisms and an external model check. Only then consider a separate paired
pilot and powered independent confirmation. None runs automatically.

The sharp unrestricted reliability result concerns unknown-law finite reports,
not width efficiency or posterior approval. Classical DP moments/sticks and
the Stage A stability theorem do not supply a prior-specific posterior
Wasserstein theorem. Chae et al. require additional KL/moment control;
tail-index results for different families do not prove MTI price recovery.
The source and access matrix is in LITERATURE.md; PRIOR\_THEORY gives the
self-contained mathematical checks. No physical/industrial/clinical guarantee,
posterior convergence, scientific superiority or coauthor endorsement follows.
\end{document}
'''
 tex=tex.replace('@@FAILED@@',str(failed)).replace('@@ANALYTIC@@',table).replace('@@FOURTH@@','\n'.join(means)).replace('@@ABSENCE@@','\n'.join(tailmeans)).replace('@@FUNCTIONALS@@','\n'.join(functional)).replace('@@PRECISION@@',str(precision))
 (docs/'PRIOR_REPORT.tex').write_text(tex)
 write(OUT/'report-preparation.json',dict(analysis_sha256=sha(analysis/'banks.json'),report_source_sha256=sha(docs/'PRIOR_REPORT.tex'),figures={p.name:sha(p) for p in sorted(figs.glob('*.pdf'))},display_counts='Pooled for descriptive plots only; uncertainty/precision per independent bank',new_independent_prior_draws=0,posterior_samples=0))
 print(docs,flush=True)
