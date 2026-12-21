"""One advisor report, per-target gate matrix and retained-attempt inventory."""
import csv,json,math,os,subprocess,time
from pathlib import Path
import numpy as np
from .common import OUT,SOURCE,CONFIG,write,sha,git,ledger,preservation,disk
from .later import qualification

def load(p):return json.loads(Path(p).read_text())
def values(identity):
 chains=[]
 for directory in sorted((OUT/'fits'/identity).glob('chain-*')):
  arrays=[]
  for p in sorted(directory.glob('chunk-*.json'),key=lambda p:int(p.stem.split('-')[-1])):
   receipt=load(p);archive=p.with_suffix('.npz');assert sha(archive)==receipt['npz_sha256']
   with np.load(archive) as z:arrays.append(z['values'])
  chains.append(np.concatenate(arrays) if arrays else np.empty((0,19)))
 return chains

def prepare():
 q=qualification();amend=load(SOURCE/'AMENDMENT_01.json');specs=amend['engineering']+amend['locked']
 assert all((OUT/'fits'/s['id']/'result.json').exists() for s in specs),'finish every required B2a fit before report'
 cases=[load(OUT/'fits'/s['id']/'result.json') for s in specs]
 assert q['status']=='UNRESOLVED','This delivery implements the prescribed stop branch only'
 tests=load(OUT/'FINAL_TESTS.json');verdict=load(Path(tests['path'])/'verdict.json');assert verdict['status']=='PASS'
 oracle=load(OUT/'TINY_PREDICTIVE_ORACLE.json');assert oracle['status']=='PASS'
 preservation();write('G2.json',dict(q,scope='All required engineering+locked fixtures, both registered domains; no success-only narrowing'))
 gates=[]
 def row(gate,domain,target,status,N,path,reason,kind='checks',details=None):
  gates.append(dict(gate=gate,domain=domain,target=target,status=status,N_requested=N,N_attempted=0 if status in ['NOT RUN','NOT ESTABLISHED'] else N,N_qualified=N if status=='PASS' else 0,N_failed=N if status=='FAIL' else 0,N_unresolved=N if status=='UNRESOLVED' else 0,N_not_run=N if status in ['NOT RUN','NOT ESTABLISHED'] else 0,count_unit=kind,
   config_sha256=sha(SOURCE/'config.json'),amendment_sha256=sha(SOURCE/'AMENDMENT_01.json'),evidence_path=str(path),evidence_sha256=sha(path) if Path(path).exists() else None,reason=reason,details=details))
 row('G0','both','integrity/protocol/resources','PASS',877,OUT/'G0.json','Protected bytes/FS/Git modes preserved; fresh author16-hour budget, one-hour engineering gate, four single-thread jobs',kind='protected paths')
 row('G1','both','mathematics/software','PASS',verdict['distinct_tests'],Path(tests['path'])/'verdict.json','Independent algebra/physical quadrature, generation, residual, storage and focused frozen regressions; tests are not scientific evidence')
 row('G1','both','tiny posterior predictive means','PASS',4,OUT/'TINY_PREDICTIVE_ORACLE.json','Real/positive n4 posterior mu/M2 agree with independent integrated predictive reference within declared MC uncertainty')
 for spec,c in zip(specs,cases):
  path=OUT/'fits'/spec['id']/'result.json'
  row('G2',spec['domain'],spec['id']+' operational cohort screens',c['status'],1,path,'Frozen operational screens; broader dictionary ingredients require their own criteria (TARGET_SCOPE_NOTE.md)',kind='four-chain screened fits',details=dict(CPU_seconds=c['CPU_seconds'],retained_per_chain=c['retained_per_chain'],extension=c['extension_used']))
  for t in c['qualification']['targets']:
   row('G2',spec['domain'],spec['id']+':'+t['target'],t['status'],1,path,'Target-specific Rhat/ESS/MCSE, constant-event and ambiguity checks; no averaging away an unresolved target',kind='fit/target pairs',details=t)
 for spec in specs:
  for ingredient in ['tail first moment','retained first moment']:
   row('G2',spec['domain'],spec['id']+':'+ingredient+' descriptive precision','UNRESOLVED',1,OUT/'AUXILIARY_TARGETS.json','Evaluated/diagnosed but no separate prospective MCSE margin; no post-outcome threshold invented',kind='descriptive ingredients')
 for domain in ['real','positive']:
  row('G3',domain,'own-model SBC','NOT RUN',32,OUT/'SBC_NOT_RUN.json','Prerequisite G2 not passed. Synthetic rank-power tests are software evidence, not SBC outer replicates',kind='independent registered datasets')
  row('G4',domain,'controlled mechanisms','NOT RUN',16,OUT/'MECHANISMS_NOT_RUN.json','G2/G3 closed; no scientific ordinary/oracle/comparator fits',kind='independent registered datasets')
  row('G5',domain,'practical prior elicitation','NOT ESTABLISHED',1,SOURCE/'MODEL_AND_THEORY.md','No independent application population/measurement/scale/tail knowledge supplied')
  row('G6',domain,'optimizer/contact UQ','NOT RUN',1,SOURCE/'PROTOCOL.md','Outside B2; protected B1R optimizer/contact/exact-zero unresolved outcomes unchanged')
  row('G7',domain,'delivery acceptance','NOT RUN',1,OUT/'FINAL_REMOTE_READBACK.json','Final archive/rebuild/remote acceptance recorded externally after publication, avoiding self-referential hashes')
 docs=SOURCE/'docs';docs.mkdir();fig=docs/'figures';fig.mkdir()
 # Production phase stop manifests contain all planned IDs, including not-run.
 from .later import run
 run('SBC');run('mechanisms')
 # These files were written after gate construction; seal their exact hashes.
 for r in gates:
  p=Path(r['evidence_path'])
  if p.exists():r['evidence_sha256']=sha(p)
 for name,obj in [('GATES.json',gates),('DECISION.json',dict(category='A: computational qualification incomplete',G2='UNRESOLVED',scientific_tail_learning_verdict='INCONCLUSIVE / NOT TESTED',practical_prior=False,B3=False,no_more_jobs=True))]:
  with (SOURCE/name).open('x') as f:json.dump(obj,f,indent=2,sort_keys=True);f.write('\n')
 with (SOURCE/'GATES.csv').open('x',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=list(gates[0]),lineterminator='\n');writer.writeheader()
  for r in gates:writer.writerow({k:json.dumps(v,sort_keys=True) if isinstance(v,dict) else v for k,v in r.items()})
 summary=[];alltargets=[]
 for spec,c in zip(specs,cases):
  bad=[t['target'] for t in c['qualification']['targets'] if t['status']!='PASS']
  summary.append(dict(id=c['id'],domain=c['domain'],n=spec['n'],status=c['status'],chains=4,retained_per_chain=c['retained_per_chain'],CPU_seconds=c['CPU_seconds'],unresolved_targets=bad))
  for t in c['qualification']['targets']:alltargets.append(dict(id=c['id'],**t))
 write('QUALIFICATION_SUMMARY.json',dict(cases=summary,targets=alltargets,N_fits=8,N_chains=32,N_qualified=sum(c['status']=='PASS' for c in cases),N_unresolved=sum(c['status']!='PASS' for c in cases),G2='UNRESOLVED'))
 critical=next(c for c in cases if c['id']=='R1-E-positive-0');t={r['target']:r for r in critical['qualification']['targets']}
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 plt.rcParams.update({'font.size':9,'axes.titlesize':10,'savefig.bbox':'tight'})
 figure,ax=plt.subplots(figsize=(7,2.5),layout='constrained');ax.barh(['Full-population tail M2','Conditional tail M2'],[t['tail_M2']['mcse_mean'],t['RB_tail_M2']['mcse_mean']],color=['#a84c32','#17678e']);ax.axvline(.02,color='black',ls='--',label='Registered MCSE limit');ax.set(xlabel='MCSE in fixed generic squared-response units',title='Positive central n8 fixture: expectation agreement, different precision');ax.legend();figure.savefig(fig/'tail-moment-precision.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(figure)
 a=np.array(values('R1-E-positive-0'));figure,axes=plt.subplots(2,2,figsize=(9,5),layout='constrained')
 for chain in range(4):
  axes[0,0].plot(a[chain,:,5],lw=.4,alpha=.65,label='Chain '+str(chain+1));axes[0,1].plot(a[chain,:,15],lw=.4,alpha=.65)
  k=np.arange(1,a.shape[1]+1);axes[1,0].plot(k,np.cumsum(a[chain,:,5])/k,lw=.7);axes[1,1].plot(k,np.cumsum(a[chain,:,15])/k,lw=.7)
 for axis in axes[0]:axis.set_yscale('symlog',linthresh=.1);axis.set(xlabel='Retained state',ylabel='Tail M2 (all draws, symlog)')
 axes[0,0].set_title('Full population');axes[0,1].set_title('Conditional expectation');axes[0,0].legend(fontsize=7)
 for axis in axes[1]:axis.set(xlabel='Retained state',ylabel='Running mean')
 figure.savefig(fig/'tail-moment-traces.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(figure)
 private=OUT/'diagnostic-plots';private.mkdir()
 from scipy.stats import rankdata
 for spec in specs:
  a=np.array(values(spec['id']));figure,axes=plt.subplots(4,2,figsize=(9,8),layout='constrained')
  for i,(index,label) in enumerate([(10,'g'),(0,'population mean'),(5,'tail M2'),(8,'q indicator')]):
   ranks=rankdata(a[:,:,index].reshape(-1)).reshape(a.shape[:2]);bins=np.linspace(.5,a.shape[0]*a.shape[1]+.5,17)
   for chain in range(4):
    axes[i,0].plot(a[chain,:,index],lw=.35,alpha=.6);axes[i,1].hist(ranks[chain],bins=bins,histtype='step',label='Chain '+str(chain+1))
   if index==5:axes[i,0].set_yscale('symlog',linthresh=.1)
   axes[i,0].set(ylabel=label,xlabel='All retained states');axes[i,1].set(xlabel='Pooled midrank (ties explicit)',ylabel='Count')
  axes[0,1].legend(fontsize=6);figure.suptitle(spec['id']);figure.savefig(private/(spec['id']+'.png'),dpi=110);plt.close(figure)
 total=sum(r['CPU_seconds'] for r in ledger());npass=sum(c['status']=='PASS' for c in cases)
 table='\n'.join('| {id} | {n} | {retained_per_chain} | {status} | {CPU_seconds:.1f} | {bad} |'.format(**c,bad=', '.join(c['unresolved_targets']) or 'none') for c in summary)
 text=f'''# B.2 posterior qualification: authorized stopping branch

The normalized frozen-A posterior implementation passed independent mathematical
checks, and {npass}/8 corrected four-chain fixtures passed the operational screens.
G2 remains **UNRESOLVED** because at least one required full-population target
misses precision after its single permitted extension. B.2b/B.2c were therefore
**NOT RUN**. This is category A: computational qualification incomplete. It is
not evidence that A cannot learn observed tails, nor evidence of DPM benefit.

| Fixture | n | Retained/chain | Status | CPU seconds | Unresolved primary targets |
|---|---:|---:|---|---:|---|
{table}

All corrected fits have four independently seeded overdispersed chains. Original
four engineering attempts remain unqualified/interrupted in a separate cohort;
their posterior states and CPU were retained. Two n50/32-sweep microprofiles
are separate timing runs, not qualified fits or scientific datasets.

## What was verified

The cluster normalizer uses b_m**a_m, correcting the author brief's exponent
typo. Allocation/g augmentation and fresh occupied/residual population draws
target the actual shared-g A hierarchy. Independent high-precision/physical
integrals, tiny unlabelled partitions and integrated posterior predictive mu/M2
checks support the implementation. Mean/variance/partial-moment numerics and
same-g conditional Dirichlet/RB identities have independent checks. References
and exact assumptions are in MODEL_AND_THEORY.md.

Initial quantile-tail ESS was inapplicable to binary q. Amendment01 preserves
the old unresolved attempts and registers fresh IDs/seeds with direct indicator
ESS/MCSE. Continuous ESS400, Rhat1.01 and all scientific precision margins remain
fixed. A constant event remains unresolved. There were no further statistical
threshold corrections or prior changes.

## The concrete remaining limit

For positive central n8, full-population tail-M2 mean is
{critical['summary']['tail_M2']['mean']:.6f}, MCSE {t['tail_M2']['mcse_mean']:.6f}
versus limit .020000. Conditional integration gives mean
{critical['summary']['RB_tail_M2']['mean']:.6f}, MCSE {t['RB_tail_M2']['mcse_mean']:.6f}.
The expectation estimates agree; the full-draw mean has higher variation. Its
Rhat is {t['tail_M2']['rhat']:.6f}, bulk ESS {t['tail_M2']['ess_bulk']:.1f},
tail ESS {t['tail_M2']['ess_tail']:.1f}. Good rank diagnostics do not imply the
required raw-mean precision. The q lower estimate is
{critical['summary']['q_lower']['mean']:.6f}, MCSE {t['q_lower']['mcse_mean']:.6f}.
These describe a deterministic engineering fixture, not true-law decision
performance. More iterations, relaxed margins or success-only domain selection
were not used to obtain a pass.

Tail first and interval retained first moments are also evaluated/diagnosed,
but no separate inferential MCSE margins were registered for these ingredients.
Their precision remains descriptive/unresolved; cohort screens do not qualify
them by implication. See TARGET_SCOPE_NOTE.md and AUXILIARY_TARGETS.json.

## Questions the stage does not answer

Own-model SBC has zero of64 registered outer datasets, and controlled mechanisms
zero of32 independent datasets (plus zero of8 planned paired oracle fits).
Thus calibration, observed-versus-absent-tail learning, allocation/shrinkage/weight
mechanisms and BB comparisons remain untested here. Two disjoint fixed-seed n5
CRP/data software fixtures and two n100 conditional-count generator checks are
not scientific SBC/mechanism replicates. Synthetic rank power/fault injection
only checks a testing pipeline. Its initial JSON scalar serialization failure
and exact fixed-stream replay are preserved separately.

No practical A prior, optimizer/contact/exact-zero UQ, B.3, posterior MTI
reliability or DPM superiority is established. R4c and the previous adverse
studies are unchanged. The main manuscript/supplement and all877 protected
paths remain unchanged; the main paper proceeds independently.

## Evidence and useful next decision

GATES.json/CSV give every target/domain denominator, diagnostic, tolerance,
cost reference and evidence SHA. Reports show all targets, not only the passing
ones. TEST_REPORT.md specifies {verdict['distinct_tests']} passing release tests,
their scope and retained attempts. All case state/chunk/diagnostic data are
private, recoverable and hashed; compact records and this report are in Git.
Final delivery, resources and actual remote readback are in HANDOFF.md pointers.
The current CPU snapshot is {total/3600:.4f} hours, before final build/recovery.

Stop scientific expansion under this protocol. If further work is worthwhile,
first review the distinction between RB precision for linear expectations and
full-population distribution/rank precision. Do not replace posterior functional
draws by RB means for SBC. A prospective follow-up could test a fixed amount of
conditional population replication or distribution-specific diagnostics while
preserving outer-chain ESS accounting, with fresh IDs and cost/power gates.
No such change is launched here; main-paper coauthor review need not wait.
'''
 with (SOURCE/'B2_REPORT.md').open('x') as f:f.write(text)
 with (SOURCE/'GATES.md').open('x') as f:f.write('# B.2 gates\n\n| Gate | Outcome | Scope |\n|---|---|---|\n| G0 | PASS | Integrity/registration/resources |\n| G1 | PASS | Exact target, software and independent oracles |\n| G2 | UNRESOLVED | '+str(npass)+'/8 corrected fits qualify; full registered scope required |\n| G3 | NOT RUN | 0/64 SBC outer datasets |\n| G4 | NOT RUN | 0/32 independent mechanism datasets |\n| G5 | NOT ESTABLISHED | Independent practical elicitation absent |\n| G6 | NOT RUN | Optimizer/contact/B.3 outside scope |\n| G7 | External final receipt | Actual recovery/publication acceptance after build |\n')
 def esc(x):return str(x).replace('_',r'\_').replace('%',r'\%')
 texrows='\n'.join(f"{esc(c['id'].replace('R1-',''))} & {c['n']} & {c['retained_per_chain']} & {esc(c['status'])} & {c['CPU_seconds']:.1f} \\\\" for c in summary)
 tex=r'''\documentclass[10pt]{article}
% PDF trailer IDs otherwise depend on the absolute output path.
\pdftrailerid{}
\usepackage[margin=.8in]{geometry}\usepackage{amsmath,booktabs,graphicx,hyperref}
\emergencystretch=2em
\title{Stage B.2: posterior qualification and authorized stop}
\author{}\date{20 December 2026}\begin{document}\maketitle
\noindent\textbf{Decision: computational qualification incomplete (category A).}
The normalized frozen-A implementation passed independent mathematical checks.
@@PASS@@ of eight corrected four-chain fixtures pass the operational screens.
One unresolved prerequisite closes own-model calibration and scientific mechanisms.
This is not a scientific verdict against A, a proof of convergence or evidence
of DPM superiority. The main manuscript and supplement are unchanged.
\section*{Actual scope and gates}
\begin{center}\begin{tabular}{lll}\toprule
Gate & Outcome & Interpretation \\\midrule
G0 & PASS &877 protected paths; fresh bounded resources \\
G1 & PASS &@@TESTS@@ release tests and independent posterior oracles \\
G2 & UNRESOLVED &All primary targets required; no domain selection \\
G3 & NOT RUN &0/64 scientific own-model datasets \\
G4 & NOT RUN &0/32 independent mechanism datasets \\
G5 & NOT ESTABLISHED &No practical application elicitation \\
G6 & NOT RUN &No optimizer/contact or B.3 inference \\
G7 & Final receipt &Actual recovery, rebuild and remote readback \\\bottomrule
\end{tabular}\end{center}
There are eight corrected fits, four chains per fit, plus four retained
interrupted original engineering attempts. Two n50 microprofiles and disjoint
software generator fixtures are separate. No scientific SBC or mechanism fit,
oracle comparison, new prior or application analysis was run.
\section*{What the implementation checks establish}
The actual A prior has an open zero lower variance limit, the original upper
caps and a Gaussian shared global location. Its normalized cluster marginal
requires $b_m^{a_m}$, correcting the brief's typographical exponent.
Collapsed allocations, occupied-variance augmentation and the theta-integrated
global update preserve the partition/global posterior. Output atoms and the
conditional residual DP use that same current global location. They never
feed stale marginalized atoms into allocation probabilities.
Independent physical-variance and multiprecision integrals check normalizers,
partial moments and residual/Dirichlet identities. Unlabelled partition references
and separately integrated posterior predictive first/second moments check tiny
real and positive posteriors. Ordinary numerical checks are conditional L1,
not outward L2 certificates or application guarantees.
\newpage
\section*{Four-chain qualification, all corrected fixtures}
\begin{center}\begin{tabular}{lrrlr}\toprule
Fixture & n &Retained/chain &Status &CPU seconds \\\midrule
@@ROWS@@
\bottomrule\end{tabular}\end{center}
All starts/seeds, warmup of 512 iterations, initial 2048 states and the single 4096-state
extension were registered before output. Rhat 1.01, ESS 400 and target-specific
MCSE are separate gates. Constant event series remain unresolved. Generic
quantile-tail ESS does not apply to Bernoulli means; Amendment01 uses direct
indicator ESS/MCSE without relaxing their precision. Original unsuccessful
attempts, numerical states, diagnostic error and CPU are preserved.
\begin{center}\includegraphics[width=.94\linewidth]{figures/tail-moment-precision.pdf}\end{center}
For positive central n8, full-population tail second moment has mean @@RAW@@
and MCSE @@RAWSE@@, above the fixed .020000 limit. Its conditional estimate has
mean @@RB@@ and MCSE @@RBSE@@. The estimates agree, but full-draw mean precision
does not pass. Its rank Rhat is @@RHAT@@ and bulk/tail ESS @@ESS@@. Good rank
diagnostics do not certify an unstable raw mean. The registered full target
set is not retrospectively replaced with the better-behaved subset.
Tail first and interval retained first moments have descriptive diagnostics;
separate inferential precision margins were not registered, so these
ingredients do not inherit a cohort-screen pass.
\newpage
\section*{What uncertainty remains}
\begin{center}\includegraphics[width=.97\linewidth]{figures/tail-moment-traces.pdf}\end{center}
All retained draws appear in the trace, using a symmetric log axis rather
than hiding large tail moments. Additional per-fixture trace/rank panels,
complete target CSVs and all checkpoint states are in the private archive.
Independent reference agreement supports the intended posterior, not a proof
that every finite chain explored sufficiently. Conditional integration improves
linear expectation precision; it cannot replace full population draws for
posterior distributions, ratios, joint events or SBC ranks.
Residual mass and first/second moments are carried explicitly at registered
K64/K128 checkpoints. The family risk allocation is separate from floating
kernel error and MCMC uncertainty. Definite/possible joint events include
ambiguous populations; no iid-binomial claim is made for correlated draws.
\newpage
\section*{Scientific interpretation and next decision}
This stage cannot tell whether A recovers observed consequential tails or
whether suppression is caused by allocation, component shrinkage, weights,
model support or sampling. Those controlled experiments were behind failed
prerequisites. An absent tail remains a distinct information limitation;
the prior minimax result and historical adverse outcomes are preserved.
No BB comparison, MTI policy, calibrated reliability, optimizer uncertainty
or practical prior claim follows from these engineering examples.

Stop scientific expansion under this protocol. Review whether a prospective
follow-up should use qualified conditional estimators for linear means while
separately testing distribution/rank precision with full conditional draws.
Additional inner draws do not increase outer-chain ESS. Any such design needs
fresh locked IDs and a defensible complete cost/power projection; this report
does not launch it or request more computation. The main paper proceeds
independently on its existing theory and empirical/BB evidence.

\section*{Reproducibility and references}
The research branch, exact run-code commits, target matrix, tests, failed
attempts, archive manifests and actual remote readback are in the accompanying
README/HANDOFF and compact evidence. Restored-source document builds and
offline Git/archive recovery are verified at delivery. Protected sources and
historical evidence are not rewritten.

Neal (2000), JCGS 9, 249--265, DOI 10.1080/10618600.2000.10474879, supplies
the standard collapsed-mixture background. Vehtari et al. (2021), Bayesian
Analysis 16, 667--718, DOI 10.1214/20-BA1221, motivates rank diagnostics and their
limits. Modrak et al. (2023), DOI 10.1214/23-BA1404, explains the importance of
SBC test quantities that use the data. MODEL\_AND\_THEORY.md records actual
primary-source access and inherited DP/SBC assumptions. No novelty or
candidate-specific consistency claim is made.
\end{document}
'''
 replacements={'PASS':str(npass),'TESTS':str(verdict['distinct_tests']),'ROWS':texrows,'RAW':f"{critical['summary']['tail_M2']['mean']:.6f}",'RAWSE':f"{t['tail_M2']['mcse_mean']:.6f}",'RB':f"{critical['summary']['RB_tail_M2']['mean']:.6f}",'RBSE':f"{t['RB_tail_M2']['mcse_mean']:.6f}",'RHAT':f"{t['tail_M2']['rhat']:.6f}",'ESS':f"{t['tail_M2']['ess_bulk']:.0f}/{t['tail_M2']['ess_tail']:.0f}"}
 for key,value in replacements.items():tex=tex.replace('@@'+key+'@@',value)
 (docs/'B2_ADVISOR_REPORT.tex').write_text(tex)
 write('REPORT_PREPARATION.json',dict(status='PASS',source_commit=git('rev-parse','HEAD'),G2='UNRESOLVED',qualified=npass,requested=8,gate_rows=len(gates),CPU_snapshot_seconds=total))

def build():
 dest=OUT/'builds'/str(time.time_ns());dest.mkdir(parents=True);env=dict(os.environ,SOURCE_DATE_EPOCH='1797811200',FORCE_SOURCE_DATE='1')
 source=SOURCE/'docs/B2_ADVISOR_REPORT.tex'
 for i in range(3):
  with (dest/('pass-'+str(i)+'.log')).open('x') as f:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory',str(dest),source.name],cwd=source.parent,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 log=(dest/'B2_ADVISOR_REPORT.log').read_text();warnings=[line for line in log.splitlines() if any(x in line for x in ['Overfull','undefined','LaTeX Warning','Package hyperref Warning'])]
 receipt=dict(source_commit=git('rev-parse','HEAD'),PDF=str(dest/'B2_ADVISOR_REPORT.pdf'),PDF_sha256=sha(dest/'B2_ADVISOR_REPORT.pdf'),warnings=warnings,source_sha256=sha(source))
 write(dest/'receipt.json',receipt);write('BUILD-'+dest.name+'.json',dict(path=str(dest),receipt_sha256=sha(dest/'receipt.json')));print(json.dumps(dict(path=str(dest),**receipt)),flush=True)
