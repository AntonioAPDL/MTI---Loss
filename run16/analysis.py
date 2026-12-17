from core import *
import pandas as pd
from scipy.optimize import brentq,minimize_scalar
def Q(l,t):
 if l<3:return quantile(l+1,t)
 if l in [3,4,10]:
  a=20 if l==4 else 100;p=.012 if l==10 else .015
  return -np.log1p(-t/(1-p)) if t<(1-p)*(-np.expm1(-a)) else np.log1p(p*np.expm1(a))-np.log1p(-t)
 if l==5:return np.exp(1.5*ndtri(t)-1.125)
 if l==6:return -np.log1p(-t)
 if l==7:return stats.gamma.ppf(t,.5)
 if l==8:return np.log1p(-t)**2
 return ndtri(t)
def target(l,c=.9,e=.1):
 mu,sig=truth(l,1.)[2:]
 def w(u):return Q(l,u+c)-Q(l,u)
 def d(u):return ((truth(l,Q(l,u+c))[1]-truth(l,Q(l,u))[1])/c-mu)/sig
 def cut(t):return 0 if d(0)>=t else (1-c if d(1-c)<=t else brentq(lambda u:d(u)-t,0,1-c,xtol=2e-16))
 with np.errstate(divide='ignore',invalid='ignore'):
  u0=min([0,(1-c)/2,minimize_scalar(w,bounds=(0,1-c),method='bounded',options={'xatol':1e-15}).x],key=w)
  if l==9:u0=(1-c)/2
  u=np.clip(u0,cut(-e),cut(e));z=cut(0)
  return np.array([Q(l,u),Q(l,u+c),w(u),d(u),Q(l,z),Q(l,z+c),w(z),w(u0),abs(d(u0))>e,mu,sig],float)
def metrics(l,I):
 a,b=I.T;p,m,mu,s=truth(l,a);q,v,_,_=truth(l,b);P=q-p;D=((v-m)/np.maximum(P,1e-300)-mu)/s
 return np.c_[(b-a)/s,(P>=.9)&(abs(D)<=.1),P,D,P>=.9,abs(D)<=.1]
cols=['L','U','width','tilt','MPI_L','MPI_U','MPI_width','short','active','mean','sd']
def groups(raw):
 for n in np.unique(raw[:,1]).astype(int):
  for l in np.unique(raw[:,0]).astype(int):
   for j,name in enumerate(['BB','DP']):
    d=raw[(raw[:,0]==l)&(raw[:,1]==n)&(raw[:,3]==j)]
    if len(d):yield l,n,name,d
def estimates(d):
 return dict(predictive=d[:,4:6],MPI=d[:,8:10],median=d[:,26:28],mean=d[:,48:50],direct=d[:,59:61],tight=d[:,65:67],scan=d[:,71:73],Range=d[:,77:79])
def summary(file):
 D=np.load('out/'+file+'.npy');rows=[];uq=[];paired=[];T=np.array([target(l) for l in range(11)])
 pd.DataFrame(T,columns=cols,index=laws).to_csv('out/targets.csv')
 for l,n,k,d in groups(D):
  t=T[l];s=t[-1];base=dict(n=n,law=laws[l],prior=k,N=len(d));lo,med,hi,mean=d[:,15:26],d[:,26:37],d[:,37:48],d[:,48:59]
  for j,key in enumerate(cols):
   if key=='active':continue
   m=1 if j==3 else s
   hit=(lo[:,j]-1e-11<=t[j])&(hi[:,j]+1e-11>=t[j])
   uq.append(dict(**base,parameter=key,truth=t[j],cover=hit.mean(),length=np.mean(hi[:,j]-lo[:,j])/m,median_MAE=np.mean(abs(med[:,j]-t[j]))/m,mean_MAE=np.mean(abs(mean[:,j]-t[j]))/m,predictive_MAE=np.mean(abs(d[:,4+j]-t[j]))/m,active=mean[:,8].mean()))
  res={}
  for method,I in estimates(d).items():
   A=metrics(l,I);w,j,p,dev,cp,mp=A.T
   res[method]=A;good=np.isfinite(w)
   a={'direct':59,'tight':65,'scan':71}.get(method)
   r=dict(**base,action=method,report=good.mean(),J=j.mean(),seJ=j.std(ddof=1)/np.sqrt(len(j)),W=np.nanmean(w),seW=np.nanstd(w,ddof=1)/np.sqrt(good.sum()),content=cp.mean(),balance=mp.mean(),mass=np.nanmean(p),shift=np.nanmean(dev),endpoint_MAE=np.nanmean(abs(I-t[:2]))/s,endpoint_MSE=np.nanmean(((I-t[:2])/s)**2))
   if a:r.update(qfit=np.nanmean(d[:,a+2]),qcheck=np.nanmean(d[:,a+3]),count=np.nanmean(d[:,a+5]-d[:,a+4]+1))
   rows.append(r)
  if k=='BB':prev=res
  else:
   for h in res:
    v=res[h]-prev[h];paired.append(dict(n=n,law=laws[l],action=h,dW=np.nanmean(v[:,0]),dJ=v[:,1].mean(),seW=np.nanstd(v[:,0],ddof=1)/np.sqrt(np.isfinite(v[:,0]).sum()),seJ=v[:,1].std(ddof=1)/np.sqrt(len(v)),same=np.mean(np.all(estimates(d)[h]==estimates(D[(D[:,0]==l)&(D[:,1]==n)&(D[:,3]==0)])[h],1))))
 for name,z in [('risk',rows),('uq',uq),('paired',paired)]:pd.DataFrame(z).to_csv('out/'+file+'_'+name+'.csv',index=False)
if __name__=='__main__':summary('main')
