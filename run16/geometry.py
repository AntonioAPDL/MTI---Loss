from analysis import *
from decision import fixed_tilt
from scipy.special import ndtri,ndtr
from functools import lru_cache
# Quantiles and integrated quantiles. The two-component example has an exact support gap.
def tilt(h):
 z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-.9,0,15)
 return ((ndtr(z-2*h)-ndtr(-z-2*h))/.9-1)/np.sqrt(np.expm1(h*h))
hc=brentq(lambda h:tilt(h)+.1,.15,.25)
shapes={'normal':0,'mild':.15,'contact':hc,'active':.5,'left':-.5,'heavy':1.25,'split':None,'box':'box'}
def spec(l):
 h=shapes[l]
 if h is None:
  # .94 Uniform[0,1] and .06 Uniform[3,4]
  return lambda p:np.where(p<=.94,p/.94,3+(p-.94)/.06),lambda p:np.minimum(p,.94)**2/1.88+3*np.maximum(p-.94,0)+np.maximum(p-.94,0)**2/.12,.68,np.sqrt(1/12+9*.94*.06)
 if h=='box':return lambda p:p,lambda p:p*p/2,.5,1/np.sqrt(12)
 if h==0:return ndtri,lambda p:-np.exp(-ndtri(p)**2/2)/np.sqrt(2*np.pi),0,1
 s=np.sign(h)
 return lambda p:s*np.exp(h*ndtri(p)-h*h/2),lambda p:s*ndtr(ndtri(p)-h),s,np.sqrt(np.expm1(h*h))
@lru_cache(None)
def pop(l,e=.1):
 q,m,mu,sd=spec(l)
 def d(t):return ((m(t+.9)-m(t))/.9-mu)/sd
 def root(z): return 0 if d(0)>=z else .1 if d(.1)<=z else brentq(lambda t:d(t)-z,0,.1,xtol=3e-16)
 h=shapes[l]
 if l=='split':
  # both width segments increase weakly, with an upward jump at .04
  a=0
 elif l in ['box','normal']:a=.05
 else:
  z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-.9,0,15)
  a=ndtr(-h-z)
 t=np.clip(a,root(-e),root(e))
 return np.array([q(t),q(t+.9),q(t+.9)-q(t),mu,sd,d(t),t])
def task(args):
 l,n,b=args
 g=np.random.default_rng([151701,list(shapes).index(l),n,b]);q,m,mu,sd=spec(l);T=pop(l);rows=[]
 for r in range(20):
  x=np.sort(q(g.random(n)));seed=int(g.integers(2**62));B=160
  z=np.empty((2*B,13));D=np.zeros((2,n,n+1),np.int32)
  lib.draw(n,x,B,seed,0.,0.,.9,.1,z,D)
  # Joint quantiles for the functional and within-draw price
  base=profile(x,np.ones(n));W0=pop(l,1)[2]
  vals=np.c_[z[:,[0,1,2,9,10]],z[:,2]-z[:,7]]
  target=np.r_[T[:5],T[2]-W0]
  lo,med,hi=np.quantile(vals,[.025,.5,.975],axis=0)
  cover=(lo<=target+1e-12)&(hi>=target-1e-12)
  def bound(t):
   try:return np.diff(fixed_tilt(x,np.ones(n),.9,t*x.std())[:2])[0]
   except ValueError:return np.nan
  wm,wp=bound(-.1),bound(.1)
  # best boundary by empirical width
  wt=np.fmin(wm,wp)
  assert not np.isfinite(wt) or wt>=base[2]-1e-8
  # fixed-window width influence at selected endpoints
  k=np.searchsorted(x,[base[0],base[1]])
  h=max(2,int(n**.6));a=np.maximum(0,k-h);c=np.minimum(n-1,k+h)
  inv=n*(x[c]-x[a])/(c-a)
  se=np.sqrt(.09/n)*inv.mean()
  rows.append([l,n,b*20+r,*cover,*((med-target)/sd),*(hi-lo)/sd,base[8],z[:,8].mean(),(wt-base[2])/sd,(wm-base[2])/sd,(base[2]-T[2])/sd,abs(base[2]-T[2])<=1.96*se])
 return rows
if __name__=='__main__':
 grid=[]
 for l in shapes:
  q,m,mu,s=spec(l)
  for e in [0,.03,.05,.08,.1,.12,.15,.2,.25,.3,.4,1]:
   T=pop(l,e);t=np.linspace(0,.1,10001);d=((m(t+.9)-m(t))/.9-mu)/s;w=q(t+.9)-q(t)
   assert abs(T[5])<=e+1e-9 and np.min(w[abs(d)<=e+1e-10],initial=np.inf)>=T[2]-1e-8,(l,e)
   grid.append([l,e,*T])
 pd.DataFrame(grid,columns='law eta L U W mu sd tilt start'.split()).to_csv('out/curve.csv',index=False)
 names='L U W mu sd price'.split()
 jobs=[(l,n,b) for l in shapes for n in [100,500,1500] for b in range(20)]
 with ProcessPoolExecutor(7) as pool:
  R=[r for v in pool.map(task,jobs) for r in v]
 d=pd.DataFrame(R,columns=['law','n','id']+[p+k for p in ['cov','err','len'] for k in names]+'active pact boundary minus bias wald'.split())
 d.to_csv('out/geometry.csv.gz',index=False)
 t=d.groupby(['law','n']).mean(numeric_only=True);t['availability']=d.groupby(['law','n']).boundary.count()/400
 t.to_csv('out/geo_summary.csv');print(hc,t[['covW','covL','covU','boundary','availability','wald']])
