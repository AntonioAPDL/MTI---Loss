from pathlib import Path
import os,sys
here=Path(__file__).resolve().parent
os.chdir(here.parent/'run16')
sys.path.insert(0,os.getcwd())
from geometry import pop,shapes
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
mpl.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'lines.linewidth':1.45})
a,b,d='#135978','#ad4129','#156952'
def save(f,k):
 f.savefig(here/(k+'.pdf'),bbox_inches='tight')
 f.savefig(here/(k+'.png'),bbox_inches='tight',dpi=230)
 plt.close(f)
f,ax=plt.subplots(1,3,figsize=(7.2,2.1),layout='constrained')
for i,(e,t,col) in enumerate(zip([1,.10,0],['Free','0.10','0'],[a,b,d])):
 L,U,W=pop('heavy',e)[:3]
 xx=np.linspace(.001,11.6,1000)
 yy=np.exp(-.5*((np.log(xx)+1.25**2/2)/1.25)**2)/xx
 ax[0].fill_between(xx,i,i+.62*yy/yy.max(),color='0.87')
 ax[0].fill_between(xx,i,i+.62*yy/yy.max(),where=(xx>=L)&(xx<=U),color=col,alpha=.44)
 ax[0].plot([L,U],[i,i],'o-',color=col,ms=3)
 ax[0].text(2.05,i+.19,'%.2f  (%+.2f)'%(W,pop('heavy',e)[5] if e else 0),fontsize=6.9)
ax[0].set(yticks=[0,1,2],yticklabels=['Free','0.10','0'],ylim=(-.35,2.72),xlabel='Measurement',title='Lognormal windows')
z=np.linspace(0,.35,210)
for l,t,col,ls in zip(['heavy','active','normal'],['1.25','0.50','Normal'],[a,b,d],['-','--','-.']):
 ax[1].plot(z,[pop(l,e)[2]/pop(l,e)[4] for e in z],ls,color=col,label=t)
ax[1].set(xlabel='Allowance',title='Width in SD units')
ax[1].legend(fontsize=7,frameon=False)
q=(.68-.49/.94)/np.sqrt(1/12+9*.94*.06)
for u in (np.linspace(0,q-1e-7,100),np.linspace(q+1e-7,.35,100)):
 ax[2].plot(u,[pop('split',e)[2] for e in u],color=a)
ax[2].plot(q,.9/.94,'o',color=a,ms=4)
ax[2].plot(q,2+.9/.94,'o',mfc='white',mec=a,ms=4)
ax[2].set(xlabel='Allowance',title='Width with a gap',ylim=(.6,4.2))
save(f,'curve')
if 'production' not in sys.argv:sys.exit()
P=pd.read_csv('out/protection.csv');D=pd.read_csv('out/contrasts.csv')
C=pd.read_csv('out/coverage.csv')
lab=['Normal','Mild','Contact','Active','Reflected','Heavy','Gap','Uniform']
f,axs=plt.subplots(1,2,figsize=(7,3.3),layout='constrained',sharey=True)
for ax,key,title in zip(axs,['W','Price'],['Optimal width','Increase in width']):
 for n,j,col,m in [(100,.2,a,'o'),(500,0,b,'s'),(1500,-.2,d,'^')]:
  z=C.query('eta==0.10 and key==@key and n==@n').set_index('law').loc[list(shapes)]
  ax.errorbar(z.coverage,np.arange(8)+j,xerr=1.96*z.seCoverage,color=col,marker=m,ms=3.4,lw=.9,ls='',label=str(n))
 ax.axvline(.95,ls='--',lw=.8,color='0.3')
 ax.set(yticks=np.arange(8),yticklabels=lab,xlim=((.66,1.01) if key=="W" else (.925,1.003)),title=title,ylim=(7.6,-.6),xlabel='Fraction covering the target')
axs[0].legend(ncol=3,loc='upper center',bbox_to_anchor=(1,-.17),frameon=False)
save(f,'coverage')
f,axs=plt.subplots(1,2,figsize=(7.2,4.5),layout='constrained',sharey=True)
y=np.arange(15)
for method,col,j,m in [('Strict',a,-.13,'o'),('Dense',b,.13,'s')]:
 z=P[P.method==method].set_index('law').loc[D.law]
 axs[0].hlines(y+j,z.lower,z.J,color=col,lw=1.3)
 axs[0].plot(z.J,y+j,m,color=col,ms=3.6,label=method)
axs[0].axvline(.95,color='.35',ls='--',lw=.8)
axs[0].set(yticks=y,yticklabels=D.law,ylim=(14.7,-.7),title='Joint success and lower limit',xlabel='Probability')
axs[0].legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False)
axs[1].axvline(0,color='.35',ls='--',lw=.8)
for i,v in D.iterrows():
 col=d if v.passBoth else '.3'
 axs[1].plot([v.dW,v.upper],[i,i],color=col,lw=1.1)
 axs[1].plot(v.upper,i,'|',ms=6,color=col)
 axs[1].plot(v.dW,i,'o' if v.passBoth else 's',mfc=col if v.passBoth else 'white',mec=col,ms=4)
axs[1].set(title='Width difference and upper limit',xlabel='Strict minus Dense in SD units')
for ax in axs:
 ax.axhline(9.5,color='0.6',lw=.6)
 ax.grid(axis='y',color='0.9',lw=.4);ax.set_axisbelow(True)
save(f,'comparison')
t=pd.read_csv(here/'inventory/results.csv')
f,axs=plt.subplots(1,2,figsize=(7,2.1),layout='constrained')
for ax,(lot,z) in zip(axs,t.groupby('lot')):
 for key,col,k in [('volume',a,'o-'),('number',b,'s--')]:
  u=z[z.measure==key];ax.plot(range(6),u.width-u.width.iloc[-1],k,color=col,ms=3,label=key.capitalize())
 ax.set(xticks=range(6),xticklabels=['1','5','10','25','50','Free'],title=lot.split('-')[0].capitalize(),xlabel='Allowed change (μm)')
axs[0].set_ylabel('Extra width (μm)')
axs[1].legend(frameon=False)
save(f,'inventory')
