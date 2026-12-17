"""Verification and descriptive tables. Run from this directory after aggregate.py."""
from aggregate import *
import release
from pilot import dense15
from scan import confidence
import itertools
def extra():
 # Reflection formula cross-check by direct sign walks at small n
 for n in range(2,13):
  for k in range(2,n+1):
   h=n-k+1;safe=0
   for z in itertools.product([-1,1],repeat=n):
    safe+=int((z.count(-1)+np.r_[0,np.cumsum(z)]).min()>=h)
   assert confidence(n,k,.5)==safe/2**n
 print('66 small symmetric scan probabilities by exhaustive walks')
 # synthetic missing decision and mixed-action tests on actual reportP, separate from saved files
 import aggregate as a
 g=a.get
 try:
  v=np.array([[i,j,.01,9,1,-1,0] for i in range(3) for j in range(9) if (i,j) not in [(0,8),(0,0)]]+[[0,0,.01,9,.7,-1,0],[0,0,.01,.1,.3,-1,0]])
  a.get=lambda *x:(v,np.tile([0,1,-1,0,1,1],(3,1)))
  h,t,_,_=a.reportP(2,False)
  assert h[8]['available']==2/3 and h[8]['J']==2/3 and abs(h[0]['J']-.9)<1e-14
  assert np.isclose(h[8]['W'],8.99) and not t[0][4]
 finally:a.get=g
 print('synthetic nonreporting and mixture passed')
 # independent derivative by directional perturbation of quantile endpoints in a normal model
 from scipy.optimize import root
 for e in [0,.05,-.05]:
  from scipy.special import ndtr
  phi=lambda x:np.exp(-x*x/2)/np.sqrt(2*np.pi)
  for x in [-3,-.3,2.9]:
   def fun(v,h):
    L,U=v;i=float(L<=x<=U);p=(1-h)*(ndtr(U)-ndtr(L))+h*i
    return p-.9,((1-h)*(phi(L)-phi(U))+h*i*x)/p-h*x-e*np.sqrt((1-h)+h*(1-h)*x*x)
   sol=lambda h:root(fun,[-1.6,1.6],args=(h,),tol=1e-12).x
   L,U=sol(0);i=float(L<=x<=U)
   J=[[-phi(L),phi(U)],[(e-L)*phi(L)/.9,(U-e)*phi(U)/.9]]
   d=-np.linalg.solve(J,[i-.9,i*(x-e)/.9-x-e*(x*x-1)/2])
   np.testing.assert_allclose((sol(1e-6)-sol(-1e-6))/2e-6,d,rtol=2e-7,atol=1e-7)
 print('9 numerical derivatives verified')
def replay():
 ledger=pd.read_csv('fits/ledger.csv')
 assert len(ledger)==2280 and not ledger.errors.sum() and (ledger.groupby('cell').N.sum()==schedule.R).all()
 F=[];A=[];B=[]
 design.path=release.path
 for c,l in schedule.population.items():
  v,m=get(c,True)
  j=0;x,scale,k,seed=generate(c,j,16840721)
  y=v[v[:,0]==j,1:]
  if c>=100:
   np.testing.assert_array_equal(y,np.array(functional(x,seed)))
   continue
  z=release.strict(x,seed);np.testing.assert_array_equal(y[y[:,0]==8,1:3][0],[z['L'],z['U']])
  d=np.load('out/pairs_'+l+'.npz');q=d['Dense'][0]
  if c<10:np.testing.assert_allclose(dense15(x[None]/scale,names.index(l))[0],q[[0,5,3,4]],atol=1e-11)
  for name in primary:
   a=d[name];row=pd.read_csv('out/protection.csv').query('law==@l and method==@name').iloc[0]
   np.testing.assert_allclose(a.mean(0),row[['W','mass','shift','content','balance','J','absShift']].to_numpy(float),atol=1e-10)
   assert np.all(a[:,5]<=1+1e-12)
  for t,source in enumerate(['latent','proxy10']):
   if m[0,2]>=0:
    for count,num in zip(*np.unique(m[:,2+t].astype(int),return_counts=True)):F.append([l,source,count,num])
  for i in range(5,9):
   u=v[v[:,1]==i]
   for step in np.unique(u[:,6]):
    b=u[u[:,6]==step,5];A.append([l,methods[i],step,len(b),b.min(),b.mean(),b.max(),(b<744).sum()])
   if i==8:assert ((u[:,5]>=744)==(u[:,6]<2)).all()
  y=d['Strict'][:,0]-d['Dense'][:,0];ids=np.argsort(-np.abs(y))[:120]
  for j in ids:B.append([l,j,y[j],*m[j,2:4]])
  assert abs(y.mean()-pd.read_csv('out/contrasts.csv').query('law==@l').dW.iloc[0])<1e-11
 print('all cell index 0 replays passed, original Dense for 10, Strict for 15, release.path for 24. All primary pair means confirmed.')
 for name,v,h in [('counts',F,'law source count N'),('checks',A,'law method step N min mean max below744'),('outliers',B,'law id dW latent proxy10')]:pd.DataFrame(v,columns=h.split()).to_csv('out/'+name+'.csv',index=False)
if __name__=='__main__':
 extra()
 if 'production' in sys.argv:replay()
