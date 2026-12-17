from analysis import *
from legacy.dense import shape
import json
from functools import lru_cache
policy=np.array(json.load(open('legacy/C.json')))
sim=ct.CDLL('./sim.so').simulate
sim.argtypes=[vec,i,vec,i,i,i,ct.c_uint64,i,ct.c_double,vec,ints];sim.restype=None
names=['LN125','Stretch','Shift100','Shift20','Shift12','Exp','Correct','Overlap','Below','Above','Diffuse','Near','AtEdge']
ids=[0,2,3,4,10,6]
def data15(l,b,N=20,n=500,stream=0):
 r=np.random.default_rng([151702,stream,l,b,n]);u=r.random((N,n))
 if l in [2,3,4]:return np.sort(-np.log1p(-u)+(20 if l==3 else 100)*(r.random(u.shape)<(.012 if l==4 else .015)))
 if l<6:return np.sort(Q(ids[l],u))
 p,t,g=[(.012,100,1),(.02,6,1),(.01,100,1),(.014,100,1),(.015,40,10),(.0119,100,1),(.0116,100,1)][l-6]
 body=-np.log1p(-u*(-np.expm1(-10)))
 return np.sort(np.where(r.random((N,n))<p,t+g*r.exponential(size=(N,n)),body))
def pop15(l,x):
 if l<6:return truth(ids[l],x)
 p,t,g=[(.012,100,1),(.02,6,1),(.01,100,1),(.014,100,1),(.015,40,10),(.0119,100,1),(.0116,100,1)][l-6]
 def trunc(v):
  a=np.exp(-np.minimum(10,v));return (1-a)/(1-np.exp(-10)),(1-(1+np.minimum(10,v))*a)/(1-np.exp(-10))
 u,m=trunc(x);z=np.maximum(0,(x-t)/g);v=-np.expm1(-z)
 mu=(1-p)*trunc(10)[1]+p*(t+g)
 s=np.sqrt((1-p)*(2-122*np.exp(-10))/(1-np.exp(-10))+p*(t*t+2*t*g+2*g*g)-mu**2)
 return (1-p)*u+p*v,(1-p)*m+p*(t*v+g*(v-z*np.exp(-z))),mu,s
def score(l,pairs):
 p,m,mu,s=pop15(l,pairs);P=p[...,1]-p[...,0];d=((m[...,1]-m[...,0])/P-mu)/s
 return np.stack([(pairs[...,1]-pairs[...,0])/s,(P>=.9)&(abs(d)<=.1),P>=.9,abs(d)<=.1],axis=-1).astype(float)
def dense15(x,l):
 L,U,s,z,_,_,_,_,A=shape(x,467,.1)
 C=2*np.searchsorted([.95,1.55],np.log(x).std(1))+((z*z).max(1)>100)
 i=np.arange(len(x))[:,None]
 pairs=np.stack([np.c_[x[i,L[A]],x[:,0]],np.c_[x[i,U[A]],x[:,-1]]],2)
 return np.einsum('ij,ijk->ik',policy[C],score(l,pairs))
@lru_cache(None)
def critical(B,a):
 return next((k for k in range(B+1) if stats.binom.sf(k-1,B,.95)<=a),B+1)
def posterior(x,B,seed,family,a=.5,extended=True):
 if not (len(x) in (100,500) and B>=1 and np.isfinite(x).all() and 0<a<50 and family in (0,1,2)):raise ValueError
 n=len(x);h=n-gate(n,.9)+1
 assert n<=500 and h>0 and x[0]>0 and np.all(np.diff(x)>0)
 assert family!=2 or x[h-1]<10
 grid=np.array([10,15,20,21,25,35,50,51,75,100,101,105,125,150,175,200,210,225])
 u=np.unique(np.r_[x[-h:],grid[grid>x[-1]]]) if extended else x[-h:].copy()
 assert len(u)<100
 O=np.zeros((2,h,len(u)),np.int32);T=np.empty((2*B,3))
 sim(x,n,u,len(u),h,B,seed,family,a,T,O)
 return u,O,T
def decide(x,u,O,B):
 h=O.shape[1];w=u-x[:h,None];ok=np.arange(h)[:,None]<=np.arange(len(u))
 def best(q):
  yes=ok&(O[0]>=q*B)
  if not yes.any():return None
  i,j=np.unravel_index(np.argmin(np.where(yes,w,np.inf)),w.shape)
  return [x[i],u[j],O[1,i,j]]
 R=[x[0],x[-1],-1]
 primary=best(.975);second=best(.99);third=best(.997)
 def pick(choices,levels):
  for j,(v,a) in enumerate(zip(choices,levels)):
   if v is not None and v[2]>=critical(B,a):return v+[j]
  return R+[len(choices)]
 return [(primary or R)+[int(primary is None)],pick([primary],[.01]),pick([primary,second,third],[.01,.005,.005]),pick([second,third],[.01,.01])]
def task(args):
 l,b,n,stream,B,fams=args
 X=data15(l,b,n=n,stream=stream);rows=[];mu,s=pop15(l,1.)[2:];D=dense15(X,l) if n==500 else None
 for j,x in enumerate(X):
  r=20*b+j;seed=int(np.random.SeedSequence([151703,l,n,r,stream]).generate_state(1,dtype=np.uint64)[0])
  for name,sc in [('Range',score(l,x[[0,-1]])),('Dense',D[j] if D is not None else None)]:
   if sc is not None:rows.append([l,n,r,name,'baseline',*sc,*([np.nan]*8)])
  for fam,a in fams:
   u,O,T=posterior(x,B,seed,fam,a)
   lo,hi=np.quantile(T[:,:2],[.025,.975],axis=0)
   cm,cs=(lo<=[mu,s])&([mu,s]<=hi)
   versions=[('BB' if fam==0 else 'DP' if fam==1 else 'Tail'+str(a),u,O)]
   if fam==2 and a==.5:versions.append(('TailGrid',u[:O.shape[1]],O[:,:,:O.shape[1]]))
   for name,up,C in versions:
    V=np.array(decide(x,up,C,B))
    for key,v,sc in zip(['hybrid','old','ladder','strict'],V,score(l,V[:,:2])):
     rows.append([l,n,r,name,key,*sc,*v[:2],v[2]/B,v[3],cm,cs,int((x>=10).sum()),int(v[1]>x[-1])])
 return rows
def run(label,jobs):
 with ProcessPoolExecutor(7) as pool:
  d=pd.DataFrame([row for g in pool.map(task,jobs) for row in g],columns='law n id family action W J content meanOK L U check step muCov sdCov count extra'.split())
 d.law=d.law.map(dict(enumerate(names)))
 d['fallback']=d.check<0
 d.to_csv('out/'+label+'.csv.gz',index=False)
 t=d.groupby(['law','n','family','action']).mean(numeric_only=True);t.to_csv('out/'+label+'_summary.csv')
if __name__=='__main__':
 run('pilot',[(l,b,n,0,768,[(0,.5),(1,.5),(2,.5),(2,2.)]) for l in range(11) for n in [100,500] for b in range(20)])
