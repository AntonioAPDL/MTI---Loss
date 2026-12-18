"""Static scientific diagnostics from saved populations and proved formula."""
import time,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from .common import OUT,accounting
from .retrospective import FIELDS
if __name__=='__main__':
 with accounting('scientific-figures-'+str(time.time_ns())):
  z=np.load(OUT/'retrospective/27601905f976855dae2f/check.npz')['values'];r=json.loads((OUT/'retrospective/27601905f976855dae2f/summary.json').read_text())
  plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
  fig,ax=plt.subplots(1,3,figsize=(12,3.6),layout='constrained')
  n=np.arange(1,601);ax[0].plot(n,-np.expm1(n*np.log(100/101)),color='#155e75');ax[0].axhline(.95,color='gray',ls=':');ax[0].axvline(302,color='gray',ls=':');ax[0].set(xlabel='Sample size',ylabel='Optimal worst-case joint reliability',title='Unrestricted existence benchmark',ylim=(0,1));ax[0].text(320,.25,'c = 0.90; eta = 0.10\nNo width guarantee',fontsize=9)
  ax[1].hist(z[:,FIELDS.index('mass')],bins=60,density=True,color='#155e75',alpha=.8);ax[1].axvline(.868100048194924,color='#b91c1c',label='Truth');ax[1].axvline(.9,color='gray',ls=':',label='Content target');ax[1].set(xlabel='Selected interval content',ylabel='Saved posterior density',title='Below 10: content mismatch');ax[1].legend(fontsize=8)
  ratio=z[:,FIELDS.index('sigma')]/r['true_sigma'];ax[2].hist(ratio,bins=np.linspace(0,min(1.5,np.quantile(ratio,.999)),80),density=True,color='#155e75',alpha=.8);ax[2].axvline(1,color='#b91c1c',label='True SD');ax[2].axvline(r['sample_SD']/r['true_sigma'],color='gray',ls=':',label='Sample SD');ax[2].set(xlabel='SD / true population SD',ylabel='Saved posterior density',title='Observed tail, posterior SD suppressed');ax[2].legend(fontsize=8)
  fig.savefig(OUT/'scientific-summary.pdf');fig.savefig(OUT/'scientific-summary.png',dpi=160)
