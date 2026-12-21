"""Deterministic editorial displays from unchanged results; no fitted data."""
import csv, datetime, hashlib, json, os
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri

PAPER = Path(__file__).resolve().parents[1]
ROOT = PAPER.parent
OUT = Path(os.environ.get('MTI_EDITORIAL_FIGURES', str(Path(__file__).parent)))
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9,
 'mathtext.fontset':'cm','pdf.fonttype':42,'axes.spines.top':False,
 'axes.spines.right':False,'axes.linewidth':.6,'lines.linewidth':1.3})
BLUE, RED, GREEN = '#17617d', '#ab4a32', '#29714b'
EPOCH = datetime.datetime.fromtimestamp(1797595200,datetime.timezone.utc)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(fig,name):
    fig.savefig(OUT/(name+'.pdf'),bbox_inches='tight',
                metadata={'CreationDate':EPOCH,'ModDate':EPOCH})
    fig.savefig(OUT/(name+'.png'),bbox_inches='tight',dpi=160)
    plt.close(fig)

def lognormal_window(eta,h=.5):
    sd=np.sqrt(np.expm1(h*h))
    q=lambda u:np.exp(h*ndtri(u)-h*h/2)
    H=lambda u:ndtr(ndtri(u)-h)
    z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-.9,0,15)
    u0=ndtr(-h-z)
    d=lambda u:((H(u+.9)-H(u))/.9-1)/sd
    u=u0 if abs(d(u0))<=eta else brentq(lambda u:d(u)+eta,u0,.1,xtol=3e-16)
    return dict(L=float(q(u)),U=float(q(u+.9)),W=float(q(u+.9)-q(u)),
                d=float(d(u)),u=float(u),eta0=float(abs(d(u0))),sd=float(sd))

for eta in [0,.1,1]:
    v=lognormal_window(eta)
    from scipy.stats import lognorm
    law=lognorm(s=.5,scale=np.exp(-.5*.5**2))
    mass=law.cdf(v['U'])-law.cdf(v['L'])
    moment=law.expect(lambda x:x,lb=v['L'],ub=v['U'])
    assert abs(mass-.9)<1e-12
    assert abs((moment/mass-1)/v['sd']-v['d'])<1e-11
    assert abs(v['d'])<=eta+1e-11
    if eta==1:assert abs(law.pdf(v['L'])-law.pdf(v['U']))<1e-12
fig=plt.figure(figsize=(6.6,3.15),layout='constrained')
gs=fig.add_gridspec(2,2,width_ratios=[1.38,1],height_ratios=[1,1.05])
density=fig.add_subplot(gs[0,0]);bars=fig.add_subplot(gs[1,0],sharex=density)
profile=fig.add_subplot(gs[:,1])
xx=np.linspace(.025,4.1,1200);h=.5
yy=np.exp(-.5*((np.log(xx)+h*h/2)/h)**2)/(xx*h*np.sqrt(2*np.pi))
density.plot(xx,yy,color='0.25');density.axvline(1,color='0.45',ls=':',lw=1)
density.set(xlim=(0,4.1),ylabel='Density');density.tick_params(labelbottom=False)
density.legend(handles=[
    Line2D([],[],color='.45',ls=':',lw=1,label=r'Population mean $\mu$'),
    Line2D([],[],color='.25',marker='D',ls='',ms=4,label=r'Retained mean $m_F(I)$'),
    Line2D([],[],color='.25',marker='|',ls='-',ms=7,lw=1,label=r'Endpoints $L,U$')],
    frameon=False,loc='upper right',fontsize=7.5,handlelength=1.8,labelspacing=.45)
records=[]
for i,(eta,label,col) in enumerate([(1,'Shortest',BLUE),(.1,r'$\eta=.10$',RED),(0,'MPI',GREEN)]):
    v=lognormal_window(eta)
    retained=1+v['d']*v['sd']
    # Independent integration checks the exact plotted horizontal coordinate,
    # not just its standardized displacement or the geometric midpoint.
    integrated=law.expect(lambda x:x,lb=v['L'],ub=v['U'])/(law.cdf(v['U'])-law.cdf(v['L']))
    assert abs(retained-integrated)<1e-11 and v['L']<retained<v['U']
    records.append(dict(label=label,**v,retained_mean=retained,
        independent_retained_mean=float(integrated),population_mean=1.,
        geometric_midpoint=(v['L']+v['U'])/2,standardized_width=v['W']/v['sd']))
    bars.plot([v['L'],v['U']],[i,i],color=col,marker='|',ms=9,lw=2)
    bars.plot(retained,i,'D',color=col,ms=4)
    displacement='0.00' if abs(v['d'])<1e-12 else f"{v['d']:+.2f}"
    bars.text(v['U']+.08,i,r'$W/\sigma=%.2f,\ d=%s$'%(v['W']/v['sd'],displacement),va='center',fontsize=8)
bars.axvline(1,color='.45',ls=':',lw=1)
bars.set(yticks=[0,1,2],yticklabels=['Shortest',r'$\eta=.10$','MPI'],ylim=(2.65,-.65),xlabel='Measurement (original units)')
for spine in ['left','top','right']:bars.spines[spine].set_visible(False)
bars.tick_params(axis='y',length=0)
etas=np.linspace(0,.35,240);v=[lognormal_window(e) for e in etas];eta0=v[0]['eta0']
profile.plot(etas,[r['W']/r['sd'] for r in v],color=BLUE)
profile.axvline(eta0,ls=':',color='.4',lw=1)
profile.text(eta0+.008,max(r['W']/r['sd'] for r in v)-.08,r'$\eta_0$',fontsize=10)
profile.set(xlabel=r'Allowance $\eta$',ylabel='Minimum width / population SD')
profile.text(.02,.16,'Active',transform=profile.transAxes,fontsize=8)
profile.text(.70,.16,'Inactive',transform=profile.transAxes,fontsize=8)
save(fig,'population')

fig,ax=plt.subplots(figsize=(4.5,2.3),layout='constrained')
q=(.68-.49/.94)/np.sqrt(1/12+9*.94*.06)
Q=lambda u:np.where(u<=.94,u/.94,3+(u-.94)/.06)
H=lambda u:np.minimum(u,.94)**2/1.88+3*np.maximum(u-.94,0)+np.maximum(u-.94,0)**2/.12
mu=.68;sd=np.sqrt(1/12+9*.94*.06)
def gap_width(e):
    d=lambda u:((H(u+.9)-H(u))/.9-mu)/sd
    u=0 if d(0)>=-e else brentq(lambda u:d(u)+e,0,.1,xtol=3e-16)
    return float(Q(u+.9)-Q(u))
for es in [np.linspace(0,q-1e-7,100),np.linspace(q+1e-7,.35,100)]:
    ax.plot(es,[gap_width(e) for e in es],color=BLUE)
ax.plot(q,.9/.94,'o',color=BLUE,ms=4);ax.plot(q,2+.9/.94,'o',mfc='white',mec=BLUE,ms=4)
ax.axvline(q,ls=':',color='.5',lw=.8)
ax.set(xlabel=r'Allowance $\eta$',ylabel='Minimum width',ylim=(.6,4.2))
save(fig,'gap')

C=pd.read_csv(ROOT/'run16/out/coverage.csv')
order=['normal','mild','contact','active','left','heavy','split','box']
labels=['Normal','Lognormal .15','Critical','Lognormal .50','Reflected .50','Lognormal 1.25','Gap mixture','Uniform']
fig,axs=plt.subplots(1,2,figsize=(6.6,3.25),layout='constrained',sharey=True)
for ax,key in zip(axs,['W','Price']):
    for n,offset,col,mark in [(100,.20,BLUE,'o'),(500,0,RED,'s'),(1500,-.20,GREEN,'^')]:
        z=C[(C.key==key)&np.isclose(C.eta,.1)&(C.n==n)].set_index('law').loc[order]
        ax.errorbar(z.coverage,np.arange(8)+offset,xerr=1.96*z.seCoverage,color=col,marker=mark,ms=3.5,lw=.8,ls='',label=str(n))
    ax.axvline(.95,color='.4',ls='--',lw=.8)
    ax.set(yticks=np.arange(8),yticklabels=labels,ylim=(7.6,-.6),
           xlim=(.66,1.01) if key=='W' else (.925,1.003),
           xlabel='Coverage of width' if key=='W' else 'Coverage of additional width')
axs[0].legend(ncol=3,loc='upper center',bbox_to_anchor=(1,-.17),frameon=False,title='Sample size')
save(fig,'coverage')

P=pd.read_csv(ROOT/'run16/out/protection.csv');D=pd.read_csv(ROOT/'run16/out/contrasts.csv')
names={'LN125':'Lognormal 1.25','LN090':'Lognormal .90','LN160':'Lognormal 1.60',
       'Exp':'Exponential','Gamma2':'Gamma (shape 2)','Mixture':'Two lognormals',
       'Shift100':'Shift (.015, 100)','Shift20':'Shift (.015, 20)',
       'Shift12':'Shift (.012, 100)','Shift50p013':'Shift (.013, 50)'}
fig,axs=plt.subplots(1,2,figsize=(6.6,4.55),layout='constrained',sharey=True)
y=np.arange(len(D))
for method,col,offset,marker in [('Strict',BLUE,-.14,'o'),('Dense',RED,.14,'s')]:
    z=P[P.method==method].set_index('law').loc[D.law]
    assert (z.lower<=z.J).all()
    axs[0].hlines(y+offset,z.lower,z.J,color=col,lw=1.2)
    axs[0].plot(z.lower,y+offset,'|',color=col,ms=6)
    axs[0].plot(z.J,y+offset,marker,color=col,ms=3.5,label=('BB' if method=='Strict' else 'Randomized')+' estimate')
axs[0].axvline(.95,color='.4',ls='--',lw=.8)
axs[0].set(yticks=y,yticklabels=[names.get(l,l) for l in D.law],ylim=(14.65,-.65),xlabel='Joint reliability')
handles,legend_labels=axs[0].get_legend_handles_labels()
handles.append(Line2D([],[],color='.25',marker='|',ls='',ms=6))
legend_labels.append('Lower confidence bound')
axs[0].legend(handles,legend_labels,loc='upper center',bbox_to_anchor=(.5,-.19),frameon=False,fontsize=8)
axs[1].axvline(0,color='.4',ls='--',lw=.8)
for i,r in D.iterrows():
    col=GREEN if r.passBoth else '.3'
    assert r.upper>=r.dW
    axs[1].plot([r.dW,r.upper],[i,i],color=col,lw=1.1)
    axs[1].plot(r.upper,i,'|',color=col,ms=6)
    axs[1].plot(r.dW,i,'o',mfc=col if r.passBoth else 'white',mec=col,ms=4)
axs[1].set_xlabel('Mean width difference / population SD\nBB minus randomized')
axs[1].legend(handles=[
    Line2D([],[],color=GREEN,marker='o',ls='',ms=4,label='Estimate: criterion met'),
    Line2D([],[],color='.3',marker='o',mfc='white',ls='',ms=4,label='Estimate: criterion not met'),
    Line2D([],[],color='.25',marker='|',ls='',ms=6,label='Upper confidence bound')],
    loc='upper center',bbox_to_anchor=(.5,-.19),frameon=False,fontsize=8)
for ax in axs:ax.grid(axis='y',color='.9',lw=.4);ax.set_axisbelow(True)
save(fig,'reporting')

T=pd.read_csv(PAPER/'inventory/results.csv')
fig,axs=plt.subplots(1,2,figsize=(6.6,2.25),layout='constrained',sharey=True)
for ax,(lot,z) in zip(axs,T.groupby('lot')):
    for measure,col,mark in [('volume',BLUE,'o'),('number',RED,'s')]:
        u=z[z.measure==measure].sort_values('allowance')
        baseline=float(u.iloc[-1].width)
        ax.plot([1,5,10,25,50,62],u.width-baseline,marker=mark,ls='',color=col,ms=4,label=measure.capitalize())
    ax.axhline(0,lw=.6,color='.65');ax.axvline(56,lw=.6,ls='--',color='.6')
    ax.set(xticks=[1,5,10,25,50,62],xticklabels=['1','5','10','25','50','Unconstr.'],xlabel='Mean allowance (µm)')
    ax.text(.5,.95,lot.split('-')[0].capitalize(),transform=ax.transAxes,ha='center',va='top')
axs[0].set_ylabel('Additional width (µm)')
axs[1].legend(frameon=False,loc='upper center',bbox_to_anchor=(.48,.72))
save(fig,'allowance')

# Smaller main tables; the original complete derived tables remain unchanged.
F=pd.read_csv(ROOT/'run16/out/function.csv')
def table(name,caption,label,columns,rows,align):
    lines=[r'\begin{table}[ht]',r'\centering\small',r'\caption{'+caption+'}'+r'\label{'+label+'}',
           r'\begin{tabular}{'+align+r'}\toprule',columns+r'\\\midrule']
    lines += [' & '.join(row)+r'\\' for row in rows]
    lines += [r'\bottomrule\end{tabular}',r'\end{table}']
    (OUT/(name+'.tex')).write_text('\n'.join(lines)+'\n')
rows=[]
for law,label in zip(order,labels):
    emp=F[(F.law==law)&(F.method=='emp')&(F.n==500)&np.isclose(F.eta,.1)]
    posterior=C[(C.law==law)&(C.key=='W')&(C.n==500)&np.isclose(C.eta,.1)]
    assert len(emp)==len(posterior)==1
    # function.csv "median" is a different endpoint-summary action. The
    # posterior median of width is recorded by coverage.csv key=W, column=mae.
    vals=[f'{emp.iloc[0].maeW:.4f}',f'{posterior.iloc[0].mae:.4f}']
    rows.append([label, *(r'\textbf{' + v + '}' if float(v) == min(map(float, vals)) else v for v in vals)])
    baseline_line=next(line for line in (PAPER/'revision/functional_table.tex').read_text().splitlines()
                       if line.startswith(dict(zip(order,['Normal','Mild','Contact','Active','Reflected','Heavy','Gap','Uniform']))[law]+' &'))
    assert baseline_line.split(' & ')[1:3]==vals
assert len(rows)==len(order)==8
table('estimation_table','Mean absolute width errors in population SD units at $n=500$, $c=.90$, $\\eta=.10$. Each entry uses 2,000 samples. Bold marks the smaller observed error for each law. Both estimators target the same constrained width.','tab:estimation','Law & Empirical & Posterior median',rows,'lrr')
full=(PAPER/'revision/coverage_detail.tex').read_text()
full=full.replace('Price cov.',r'$P_F$ cov.').replace('Price length',r'$P_F$ length')
full=full.replace('All lengths are in population SD units;',
                  r'$P_F$ denotes additional width. All lengths are in population SD units;')
full=full.replace('Primary-allowance coverage',r'Coverage of nominal 95\% equal-tail intervals').replace('2,000 outer samples.}',r'2,000 samples and 1,000 posterior draws per sample.}\label{tab:fullcoverage}')
(OUT/'coverage_detail.tex').write_text(full.replace('Contact','Critical'))
sources=['run16/geometry.py','run16/out/coverage.csv','run16/out/function.csv','run16/out/protection.csv','run16/out/contrasts.csv','paper/inventory/results.csv','paper/revision/inventory_audit.csv']
(OUT/'figure-inputs.json').write_text(json.dumps(dict(status='PASS',sources={s:sha(ROOT/s) for s in sources},population=records,
  gap_threshold=q,figures=['population','gap','coverage','reporting','allowance'],
  scope='Saved results and deterministic population calculations only; all original figure assets and generation source preserved.'),indent=2)+'\n')


# Descriptive reduction in mean width on the same samples, relative to H1.
paired = P.set_index(['law', 'method'])
rank_rows = []
savings = 100 * (1 - paired.xs('Strict', level='method').W / paired.xs('Trim1', level='method').W)
for law in D.law:
    s, h = (paired.loc[(law, method)] for method in ('Strict', 'Trim1'))
    assert s.N == h.N == 12000 and s.available == h.available == 1
    reduction = 100 * (h.W - s.W) / h.W
    display = f'{reduction:.2f}'
    if law in (savings.idxmin(), savings.idxmax()):
        display = r'\textbf{' + display + '}'
    rank_rows.append(f'{law} & {s.J:.4f} & {h.J:.4f} & {s.W:.3f} & {h.W:.3f} & {display}' + r' \\')
assert len(rank_rows) == 15
(OUT/'rank_rows.tex').write_text('\n'.join(rank_rows)+'\n')

detail=(PAPER/'revision/protection_detail.tex').read_text()
(OUT/'paired.tex').write_text(detail.replace('All 15 paired protection comparisons.', 'Paired comparisons of reporting rules.').replace(r'.95.}',r'.95.}\label{tab:paired}').replace('Strict','BB').replace('Dense','Randomized'))
extra=pd.read_csv(PAPER/'editorial/comparison.csv').set_index(['law','method'])
for name,methods,metrics in [('adaptive',['Shortest','Empirical','Strict'],['content','balance','J','W']),
                             ('fixed',['Ref463','YM','Central','Range'],['content','J','W'])]:
    rows=[]
    for law in D.law:
        row=[law]
        for method in methods:
            a=(paired if method=='Strict' else extra).loc[(law,method)]
            row.extend(format(a[key],'.3f' if key=='W' else '.4f') for key in metrics)
        rows.append(' & '.join(row)+r'\\')
    (OUT/(name+'.tex')).write_text('\n'.join(rows)+'\n')
