from design import *
from scipy.integrate import quad
from scipy.stats import norm
from pilot import dense15
from time import perf_counter
from certificate import bounds
from fractions import Fraction
def density(l):
 if l=='normal':return norm.pdf,[-np.inf,-1,0,1,np.inf]
 if l=='box':return lambda x:1.,[0,.25,.9,1]
 if l=='split':return lambda x:.94 if x<1 else (.06 if x>3 else 0),[0,.5,1,3,3.5,4]
 if l=='Gamma2':return lambda x:x*np.exp(-x),[0,1,4,np.inf]
 if l=='Shift50p013':return lambda x:.987*np.exp(-x)+(.013*np.exp(50-x) if x>50 else 0),[0,1,4,50,51,np.inf]
 if l=='Mixture':pars=[(.85,-.125,.5),(.15,np.log(4)-.245,.7)];scale=1.45
 else:
  h={'active':.5,'mild':.15,'heavy':1.25,'contact':.18424074548559494,'left':.5,'LN090':.9,'LN160':1.6}[l]
  pars=[(1,-h*h/2,h)];scale=-1 if l=='left' else 1
 def f(x):
  z=x*scale
  return sum(p*norm.pdf((np.log(z)-mu)/h)/(abs(x)*h) for p,mu,h in pars)
 return f,sorted(np.array([0,.1,.5,1,4,10,100,np.inf])/scale)
def testtruth():
 from moments import checkmoments
 checkmoments()
 for l in set(schedule.population)-set(names):
  f,edges=density(l);v=np.zeros(3)
  for a,b in zip(edges,edges[1:]):
   for k in range(3):v[k]+=quad(lambda x:x**k*f(x),a,b,epsabs=1e-10)[0]
   F,m,mu,s=truth(l,min(b,1e100))
   np.testing.assert_allclose(v[:2],[F,m],atol=1e-8,rtol=1e-8)
  assert abs(v[2]-mu**2-s**2)<1e-7
 for l in set(schedule.query('n==100').population):
  for e in eta:
   a,b,w,mu,s,d,start=pop(l,e);p,m,_,_=truth(l,np.array([a,b]))
   assert abs(p[1]-p[0]-.9)<1e-10 and abs(((m[1]-m[0])/.9-mu)/s-d)<1e-10
 print('Additional distributions and 96 population targets verified')
def check(cell):
 x,a,k,seed=generate(cell,0,fixtures);l=schedule.loc[cell,'population']
 st=perf_counter()
 if cell<100:
  v=pd.DataFrame(protect(x,seed),columns=pcols);elapsed=perf_counter()-st
  t=strict(x,seed);y=v[v.method=='Strict'].iloc[0]
  assert t['L']==y.L and t['U']==y.U
  assert tuple(certified(x))==tuple(x[[1,-2]])
  v2=pd.DataFrame(protect(x/a,seed),columns=pcols)
  np.testing.assert_allclose(v[['L','U']]/a,v2[['L','U']],rtol=1e-10)
  p,m,mu,s=truth(l,v[['L','U']].values/a);mass=np.diff(p).ravel();dev=(np.diff(m).ravel()/mass-mu)/s
  assert (mass>0).all() and np.isfinite(dev).all()
  if l in names:
   t=dense15(x[None,:]/a,names.index(l))[0]
   y=np.c_[(v.U-v.L)/a/s,(mass>=.9)&(abs(dev)<=.1),mass>=.9,abs(dev)<=.1]
   np.testing.assert_allclose(t,v.weight.where(v.method=='Dense',0).values@y,atol=1e-10)
 else:
  v=pd.DataFrame(functional(x,seed),columns=fcols);elapsed=perf_counter()-st
  assert v.shape[0]==12 and np.isfinite(v.medPrice).all()
  assert np.all(v.empU>=v.empL)
  np.testing.assert_allclose(v.iloc[-1].medPrice,0,atol=1e-9)
 return (cell,l,len(x),elapsed,len(v))
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 limits();testtruth()
 assert bounds(301)[1]<Fraction(19,20)<=bounds(302)[0]
 with ProcessPoolExecutor(5) as pool:v=list(pool.map(check,schedule.index))
 p=pd.DataFrame(v,columns=['cell','law','n','seconds','rows'])
 print(p.groupby([p.cell<100,'n']).seconds.mean())
 print('All 39 cells passed on separate engineering seeds')
 p.to_csv('fixture_timing.csv',index=False)
