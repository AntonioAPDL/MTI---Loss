"""Reconcile frozen summaries and build revision displays; never fits datasets.
Run from any directory. --raw-dir verifies the two original Sand Atlas CSVs
and independently derives four display rows. Otherwise use the saved derived
inventory_audit.csv. --output permits a disposable build of every display.
"""
from pathlib import Path
import argparse,csv,hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
paper=here.parent; repo=paper.parent
ap=argparse.ArgumentParser();ap.add_argument('--raw-dir',type=Path);ap.add_argument('--output',type=Path,default=here)
a=ap.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=True)
claims=[]
def claim(name,value,source,selection,units,denominator,fmt='.4f',uncertainty=''):
 claims.append(dict(claim=name,value=float(value),display=format(value,fmt),source=source,selection=selection,units=units,denominator=denominator,uncertainty=uncertainty))

C=pd.read_csv(repo/'run16/out/coverage.csv');F=pd.read_csv(repo/'run16/out/function.csv')
P=pd.read_csv(repo/'run16/out/protection.csv');D=pd.read_csv(repo/'run16/out/contrasts.csv')
assert set(D.loc[D.passBoth,'law'])=={'Stretch','LN090','Gamma2','Mixture'}
assert (P[P.method.isin(['Strict','Dense'])].lower>=.95).all()
assert P.available.eq(1).all()
labels={'normal':'Normal','mild':'Mild','contact':'Contact','active':'Active','left':'Reflected','heavy':'Heavy','split':'Gap','box':'Uniform'}
def crow(l,n,key,e=.1):
 t=C[(C.law==l)&(C.n==n)&np.isclose(C.eta,e)&(C.key==key)];assert len(t)==1;return t.iloc[0]
def frow(l,n,method,e=.1):
 t=F[(F.law==l)&(F.n==n)&np.isclose(F.eta,e)&(F.method==method)];assert len(t)==1;return t.iloc[0]
for k,v in [('normal',.8700),('box',.7380),('active',.9535)]:assert np.isclose(crow(k,500,'W').coverage,v)
assert np.isclose(crow('contact',500,'L').coverage,.7595)
for l in labels:
 for n in [100,500,1500]:
  for key in ['L','U','W','Price']:
   t=C[(C.law==l)&(C.n==n)&np.isclose(C.eta,.1)&(C.key==key)]
   if t.empty:continue
   z=t.iloc[0]
   for metric in ['coverage','seCoverage','length','mae','binding']:
    claim(f'{l}_{n}_{key}_{metric}',z[metric],'run16/out/coverage.csv',f'law={l};n={n};eta=.10;key={key};column={metric}','probability' if metric in ['coverage','seCoverage','binding'] else 'population SD','2000 outer samples',uncertainty=f'seCoverage={z.seCoverage:.12g}' if metric=='coverage' else '')
lines=[r'\begin{table}[ht]',r'\centering\small',r'\caption{Results for $n=500$, $c=.90$, $\eta=.10$. Width errors are mean absolute errors in population SD units. $L,U,W$ are empirical coverages of nominal 95\% marginal posterior intervals, each from 2,000 samples and 1,000 posterior draws. The last column averages the posterior probability of positive price; the uniform endpoints are nonunique.}\label{tab:func}',r'\begin{tabular}{lrrrrrr}\toprule',r'&\multicolumn{2}{c}{Width error}&\multicolumn{3}{c}{Coverage}&\\',r'Law & Empirical & Posterior median & $L$ & $U$ & $W$ & $\Pr(P_F>0\mid x)$\\\midrule']
for l,label in labels.items():
 w=crow(l,500,'W');emp=frow(l,500,'emp').maeW
 claim(f'{l}_500_empirical_maeW',emp,'run16/out/function.csv',f'law={l};n=500;eta=.10;method=emp;column=maeW','population SD','2000 outer samples')
 ends=['--','--'] if l=='box' else [f'{crow(l,500,k).coverage:.4f}' for k in ['L','U']]
 lines.append(f'{label} & {emp:.4f} & {w.mae:.4f} & {ends[0]} & {ends[1]} & {w.coverage:.4f} & {w.binding:.4f}'+r'\\')
lines += [r'\bottomrule\end{tabular}',r'\end{table}']
(out/'functional_table.tex').write_text('\n'.join(lines)+'\n')
lines=[r'\begin{table}[ht]',r'\centering\small',r'\caption{Finite-sample contact results at allowance .10. Each row uses 2,000 samples, 1,000 posterior draws per sample, and the frozen numerical contact parameter. Entries are coverage; the final column averages posterior positive-price probability. These sizes do not exhibit the predicted eventual zero endpoint coverage.}\label{tab:contact}',r'\begin{tabular}{rrrrrr}\toprule',r'$n$&$L$&$U$&$W$&Price&$\Pr(P_F>0\mid x)$\\\midrule']
for n in [100,500,1500]:
 vals=[crow('contact',n,k).coverage for k in ['L','U','W','Price']]
 lines.append(str(n)+' & '+' & '.join(f'{v:.4f}' for v in vals)+f' & {crow("contact",n,"W").binding:.4f}'+r'\\')
lines += [r'\bottomrule\end{tabular}',r'\end{table}'];(out/'contact_table.tex').write_text('\n'.join(lines)+'\n')
lines=[r'\begin{longtable}{lrrrrrrrr}\caption{Primary-allowance coverage, Monte Carlo SE and mean interval length. All lengths are in population SD units; $c=.90$, $\eta=.10$. L/U coverages are omitted for the nonunique uniform endpoints. Each row uses 2,000 outer samples.}\\',r'\toprule Law&$n$&$W$ cov.&SE&$W$ length&$L$ cov.&$U$ cov.&Price cov.&Price length\\\midrule\endfirsthead',r'\toprule Law&$n$&$W$ cov.&SE&$W$ length&$L$ cov.&$U$ cov.&Price cov.&Price length\\\midrule\endhead']
for l,label in labels.items():
 for n in [100,500,1500]:
  w,p=crow(l,n,'W'),crow(l,n,'Price');es=['--','--'] if l=='box' else [f'{crow(l,n,k).coverage:.4f}' for k in ['L','U']]
  lines.append(f'{label}&{n}&{w.coverage:.4f}&{w.seCoverage:.4f}&{w.length:.4f}&{es[0]}&{es[1]}&{p.coverage:.4f}&{p.length:.4f}'+r'\\')
lines +=[r'\bottomrule\end{longtable}'];(out/'coverage_detail.tex').write_text('\n'.join(lines)+'\n')
lines=[r'\begin{longtable}{lrrrrrr}\caption{All 15 paired protection comparisons. Widths and contrasts are in population SD units. $J$ is joint success; $\Delta W$ and $\Delta J$ are Strict minus Dense. $U_W$ is the adjusted one-sided paired Student upper limit. A star requires $U_W<0$ and both adjusted joint lower bounds at least .95.}\\',r'\toprule Law&Strict $J$&Dense $J$&$\Delta W$&SE$(\Delta W)$&$U_W$&$\Delta J$\\\midrule\endfirsthead',r'\toprule Law&Strict $J$&Dense $J$&$\Delta W$&SE$(\Delta W)$&$U_W$&$\Delta J$\\\midrule\endhead']
for z in D.itertuples():
 q={k:P[(P.law==z.law)&(P.method==k)].iloc[0] for k in ['Strict','Dense']}
 for k,v in q.items():
  for col in ['J','lower','W','p50','content','balance','mass','shift','absShift']:
   claim(f'{z.law}_{k}_{col}',v[col],'run16/out/protection.csv',f'law={z.law};method={k};column={col}','population SD' if col in ['W','p50','shift','absShift'] else 'fraction','12000 paired outer samples')
 for col in ['dW','seW','upper','dJ','seJ','topAbsShare','topSignedContribution','maxAbs']:
  claim(f'{z.law}_{col}',getattr(z,col),'run16/out/contrasts.csv',f'law={z.law};column={col}','fraction' if col in ['dJ','seJ','topAbsShare'] else 'population SD','12000 paired datasets; top 120 for largest 1%',uncertainty=f'seW={z.seW:.12g};seJ={z.seJ:.12g}')
 lines.append(f'{z.law}{"*" if z.passBoth else ""}&{q["Strict"].J:.4f}&{q["Dense"].J:.4f}&{z.dW:.4f}&{z.seW:.4f}&{z.upper:.4f}&{z.dJ:.4f}'+r'\\')
lines +=[r'\bottomrule\end{longtable}'];(out/'protection_detail.tex').write_text('\n'.join(lines)+'\n')
# Include point-comparator errors, availability and population units for prose checks.
for z in F[(F.n==500)&np.isclose(F.eta,.1)].itertuples():
 for col in ['available','maeW','mass','shift','absShift']:
  if pd.notna(getattr(z,col)):
   claim(f'{z.law}_{z.method}_{col}',getattr(z,col),'run16/out/function.csv',f'law={z.law};n=500;eta=.10;method={z.method};column={col}','population SD' if col in ['maeW','shift','absShift'] else 'fraction','2000 samples; errors conditional on reporting')
G=pd.read_csv(repo/'run16/out/groups.csv')
E=pd.read_csv(repo/'run16/out/exploratory_Below.csv')
assert E[(E.method=='Strict')&(E['tail']=='1')].N.iloc[0]==399
for tab,source,filters,metrics in [
 (E,'run16/out/exploratory_Below.csv',['method','tail'],['N','reaches','content','meanOK','J']),
 (G,'run16/out/groups.csv',['law','method','countSource','group'],['N','J','W'])]:
 for _,z in tab.iterrows():
  if source.endswith('groups.csv') and not (z['law']=='Below' and z['method'] in ['Strict','Dense'] and z['countSource']=='latent'):continue
  sel=';'.join(f'{k}={z[k]}' for k in filters)
  for metric in metrics:
   if pd.notna(z[metric]):claim(source+';'+sel+';'+metric,z[metric],source,sel+';column='+metric,'population SD' if metric=='W' else 'count' if metric=='N' else 'fraction','archived subgroup; descriptive only')
for law,method in [('Below','Central'),('Below','Trim1')]:
 z=P[(P.law==law)&(P.method==method)].iloc[0]
 for col in ['J','content','W']:claim(law+'_'+method+'_'+col,z[col],'run16/out/protection.csv',f'law={law};method={method};column={col}','population SD' if col=='W' else 'fraction','12000 outer samples')
# Deterministic inventory recomputation with explicit unrestricted enumeration.
if a.raw_dir:
 rows=[];hashes={}
 for line in (paper/'inventory/log').read_text().splitlines():
  v=line.split()
  if len(v)==2:hashes[v[0]]=v[1]
 for lot,digest in hashes.items():
  f=a.raw_dir/(lot+'.csv');assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
  t=pd.read_csv(f);vol=t.iloc[:,1].values.astype(np.longdouble);x=t.iloc[:,2].values.astype(np.longdouble)
  assert np.allclose((6*vol/np.pi)**(1/3),x)
  z,inv=np.unique(x,return_inverse=True)
  for measure in ['number','volume']:
   wt=np.ones_like(x) if measure=='number' else vol;wt/=wt.sum()
   masses=np.zeros_like(z);np.add.at(masses,inv,wt)
   cdf=np.r_[0,masses.cumsum()];h=np.r_[0,(masses*z).cumsum()];mu=h[-1]
   best={key:(np.inf,) for key in ['free','constrained']}
   for j in range(len(z)):
    ids=np.flatnonzero(cdf[j+1:]-cdf[j]>=.8-1e-13)+j
    if not len(ids):break
    k=ids[0];best['free']=min(best['free'],(z[k]-z[j],z[j],z[k]))
    ds=np.abs((h[ids+1]-h[j])/(cdf[ids+1]-cdf[j])-mu)
    ok=ids[ds<=10+1e-10]
    if len(ok):
     k=ok[0];best['constrained']=min(best['constrained'],(z[k]-z[j],z[j],z[k]))
   row=dict(lot=lot,measure=measure)
   for key,(width,L,U) in best.items():
    keep=(x>=L)&(x<=U)
    def moments(w):
     m=(x[keep]@w[keep])/w[keep].sum();return m-(x@w)/w.sum(),np.sqrt(((x[keep]-m)**2@w[keep])/w[keep].sum())
    dn,sn=moments(np.ones_like(x));dv,sv=moments(vol)
    row.update({f'{key}_{col}':float(v) for col,v in dict(lower=L,upper=U,width=width,count=keep.mean(),volume=vol[keep].sum()/vol.sum(),Dcount=dn,Dvolume=dv,SDcount=sn,SDvolume=sv).items()})
   ref=pd.read_csv(paper/'inventory/grain_sensitivity.csv').query('lot==@lot and by==@measure and c==.8 and eps==10').iloc[0]
   np.testing.assert_allclose([row['constrained_'+k] for k in ['lower','upper','width','count','volume','Dvolume','SDvolume']],ref[['L','U','width','count_share','vol_share','Dvol','SDvol']].values.astype(float),atol=1e-8,rtol=1e-10)
   assert abs(row['free_D'+('count' if measure=='number' else 'volume')])<2000  # verifies the archived proxy is nonbinding
   row['extra']=row['constrained_width']-row['free_width'];rows.append(row)
 invtable=pd.DataFrame(rows);invtable.to_csv(out/'inventory_audit.csv',index=False)
else:invtable=pd.read_csv(here/'inventory_audit.csv')
lines=[r'\begin{table}[ht]',r'\centering\small\setlength{\tabcolsep}{3pt}',r'\caption{Whole-grain bands for 80\% retention and a 10 micrometer allowance under the stated target weights. Limits, signed target-mean shift $D$, extra width and SD are in micrometers. Extra width is relative to the same-weight unconstrained band. SD$_V$ uses volume weights for every selected band. Both retained fractions refer to the complete measured inventory.}\label{tab:sand}',r'\begin{tabular}{llrrrrrrr}\toprule',r'Inventory&Weight&Lower&Upper&Count (\%)&Volume (\%)&$D$&Extra&SD$_V$\\\midrule']
for z in invtable.itertuples():
 lot=z.lot.split('-')[0].capitalize();measure=z.measure
 vals={k:getattr(z,k) for k in invtable.columns if k not in ['lot','measure']}
 shift=vals['constrained_D'+('count' if measure=='number' else 'volume')]
 lines.append(f'{lot}&{measure.capitalize()}&{z.constrained_lower:.2f}&{z.constrained_upper:.2f}&{100*z.constrained_count:.3f}&{100*z.constrained_volume:.3f}&{shift:+.2f}&{z.extra:.2f}&{z.constrained_SDvolume:.2f}'+r'\\')
 for k,v in vals.items():claim(f'{z.lot}_{measure}_{k}',v,'paper/revision/inventory_audit.csv',f'lot={z.lot};measure={measure};column={k}','fraction' if k.endswith(('count','volume')) and not k.endswith(('Dcount','Dvolume','SDcount','SDvolume')) else 'micrometers','all measured grains; population-divisor SD',fmt='.6f')
lines +=[r'\bottomrule\end{tabular}',r'\end{table}'];(out/'inventory_table.tex').write_text('\n'.join(lines)+'\n')
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
t=pd.read_csv(paper/'inventory/grain_sensitivity.csv');fig,axs=plt.subplots(1,2,figsize=(7,2.3),layout='constrained')
for ax,(lot,v) in zip(axs,t[t.c==.8].groupby('lot')):
 for measure,color,marker in [('number','#8b3f25','s'),('volume','#174f78','o')]:
  q=v[v['by']==measure].sort_values('eps');free=invtable[(invtable.lot==lot)&(invtable.measure==measure)].free_width.iloc[0]
  grid=q[q.eps<2000];ax.scatter(grid.eps,grid.width-free,color=color,marker=marker,s=25,label=measure.capitalize())
  ax.scatter([61],[0],color=color,marker=marker,s=25)
 ax.axhline(0,color='.5',lw=.7,ls=':');ax.axvline(55,color='.7',ls='--',lw=.6)
 ax.set(xticks=[1,5,10,25,50,61],xticklabels=['1','5','10','25','50','Free'],xlim=(-1,65),title=lot.split('-')[0].capitalize(),xlabel='Allowed mean change (micrometers)')
axs[0].set_ylabel('Additional width (micrometers)');axs[1].legend(frameon=False)
fig.savefig(out/'inventory_allowance.pdf');plt.close(fig)
pd.DataFrame(claims).to_csv(out/'claims.csv',index=False)
print('Verified primary numerical anchors and generated',len(claims),'claim/source rows, manuscript/supplement tables and inventory display.')
