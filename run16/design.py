from pilot import names,pop15,policy,shape,posterior,decide
from geometry import spec,pop
from release import path,certified,strict
from decision import fixed_tilt
import numpy as np,pandas as pd
from scipy.special import ndtr,ndtri,gammainc
from scipy.stats import binom,beta,t
from scipy.optimize import brentq
from scipy.special import rel_entr
from pathlib import Path
schedule=pd.read_csv('stage16.csv').set_index('cell')
eta=np.array([0,.03,.05,.08,.1,.12,.15,.20,.25,.30,.40,1.])
fixtures=88310462
assert len(schedule)==39 and schedule.R.sum()==228000 and (schedule.entropy==16840721).all()
def generate(cell,j,entropy):
 r=schedule.loc[cell];l=r.population;n=int(r.n)
 def rng(k):return np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(entropy),int(cell),int(j),k])))
 g=rng(0);u=g.random(n);k=-1
 if cell>=100:x=spec(l)[0](u)
 elif l.startswith('LN'):h=int(l[2:])/100;x=np.exp(h*ndtri(u)-h*h/2)
 elif l=='Stretch':
  from legacy.laws import quantile
  x=quantile(3,u)
 elif l=='Gamma2':x=g.gamma(2,size=n)
 elif l=='Mixture':
  z=g.random(n)<.15;k=int(z.sum());h=np.where(z,.7,.5)
  x=np.where(z,4.,1.)*np.exp(h*ndtri(u)-h*h/2)/1.45
 elif l in ['Below','Above','Overlap','Diffuse']:
  p,a,b={'Below':(.01,100,1),'Above':(.014,100,1),'Overlap':(.02,6,1),'Diffuse':(.015,40,10)}[l]
  z=g.random(n)<p;k=int(z.sum());x=np.where(z,a+b*g.exponential(size=n),-np.log1p(-u*(-np.expm1(-10))))
 else:
  p,a={'Exp':(0,0),'Shift12':(.012,100),'Shift20':(.015,20),'Shift100':(.015,100),'Shift50p013':(.013,50)}[l]
  z=g.random(n)<p;k=int(z.sum()) if p else -1;x=-np.log1p(-u)+a*z
 scale=np.exp(rng(1).uniform(-2,2))
 return np.sort(x*scale),scale,k,int(rng(2 if cell<100 else 3).bit_generator.random_raw())
def truth(l,x):
 x=np.asarray(x,float)
 if l in names:return pop15(names.index(l),x)
 if l=='Gamma2':return gammainc(2,x),2*gammainc(3,x),2,np.sqrt(2)
 if l=='Shift50p013':
  p=.013;y=np.maximum(x-50,0);v=-np.expm1(-y)
  return (1-p)*(-np.expm1(-x))+p*v,(1-p)*gammainc(2,x)+p*(50*v+gammainc(2,y)),1+50*p,np.sqrt(1+2500*p*(1-p))
 if l=='split':
  y=np.clip(x,0,1);z=np.clip(x-3,0,1)
  return .94*y+.06*z,.47*y**2+.06*(3*z+z*z/2),.68,np.sqrt(1/12+9*.94*.06)
 if l=='box':
  p=np.clip(x,0,1);return p,p*p/2,.5,1/np.sqrt(12)
 if l=='normal':return ndtr(x),-np.exp(-x*x/2)/np.sqrt(2*np.pi),0,1
 if l=='left':
  p,m,mu,s=truth('active',-x);return 1-p,m-mu,-mu,s
 if l in ['active','contact','mild','heavy']:
  from geometry import shapes
  h=shapes[l]
  pars=[(1,1,h)]
 elif l=='Mixture':pars=[(.85,1/1.45,.5),(.15,4/1.45,.7)]
 else:pars=[(1,1,int(l[2:])/100)]
 p=m=mu=v=0
 for prob,a,h in pars:
  z=np.where(x<=0,-np.inf,np.log(np.maximum(x,1e-300)/a)/h+h/2)
  p+=prob*ndtr(z);m+=prob*a*ndtr(z-h);mu+=prob*a;v+=prob*a*a*np.exp(h*h)
 return p,m,mu,np.sqrt(v-mu**2)
def protect(x,seed):
 # Inputs have no population or scale label.
 assert x.shape==(500,) and x[0]>0 and np.all(np.diff(x)>0)
 X=x[None,:];L,U,s,z,_,_,_,_,A=shape(X,467,.1)
 g=2*np.searchsorted([.95,1.55],np.log(x).std())+int((z*z).max()>100)
 c=policy[g];assert abs(c.sum()-1)<1e-10 and min(c)>=0
 pairs=np.vstack([np.c_[x[L[A[0]]],x[U[A[0]]]],x[[0,-1]]])
 rows=[['Dense',a,b,w,-1,-1] for (a,b),w in zip(pairs,c) if w>0]
 for key,i,j in [('Trim1',1,-2),('Range',0,-1),('Central',16,483),('Ref463',18,481)]:
  rows.append([key,x[i],x[j],1.,-1,-1])
 u,O,_=posterior(x,768,seed,0,extended=False)
 for key,(a,b,q,i) in zip(['Hybrid','Old','Ladder','Strict'],decide(x,u,O,768)):
  rows.append([key,a,b,1.,q,i])
 return rows
def functional(x,seed,B=1000):
 p=path(x,seed,B,eta);z=p['draws'];E=p['empirical']
 assert np.all(np.diff(z[:,:,2],axis=1)<=1e-10*(x[-1]-x[0]))
 v=np.concatenate([z[:,:,[0,1,2]],(z[:,:,2]-z[:,:,7])[:,:,None]],axis=2)
 Q=np.quantile(v,[.025,.5,.975],axis=0)
 def boundary(t):
  try:return fixed_tilt(x,np.ones(len(x)),.9,t*x.std())[:2]
  except ValueError as e:
   if str(e)!='unattainable tilt':raise
   return (np.nan,np.nan)
 rows=[]
 for i,e in enumerate(eta):
  acts={'emp':E[i,:2],'median':Q[1,i,:2],'minus':boundary(-e),'plus':boundary(e),'zero':E[i,4:6],'equal':np.quantile(x,[.05,.95],method='inverted_cdf'),'short':E[-1,:2]}
  rows.append([e,*np.ravel(list(acts.values())),*Q[:,i].ravel(),z[:,i,8].mean(),E[i,11],E[i,12],np.quantile(z[:,i,11],.025),np.quantile(z[:,i,12],.975)])
 return rows
acts=['emp','median','minus','plus','zero','equal','short']
fcols=['eta']+[a+v for a in acts for v in ['L','U']]+[k+v for k in ['lo','med','hi'] for v in ['L','U','W','Price']]+['pact','elo','ehi','envlo','envhi']
pcols=['method','L','U','weight','check','step']
def limits():
 log=np.log(75/.025);n=12000
 j=brentq(lambda v:n*(rel_entr(v,.95)+rel_entr(1-v,.05))-log,.95,.99999)
 k=int(np.ceil(n*j));print('threshold',j,k,n-k)
 for p in [.95,.955,.96,.965,.97]:print(p,binom.sf(k-1,n,p))
 for d in [461,462,463,467]:print(d,beta.sf(.9,d,501-d))
if __name__=='__main__':limits()
