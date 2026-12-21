"""Exact frozen-A collapsed target with auxiliary Gaussian shared-g update."""
import math
import numpy as np
from scipy.special import gammaincc,gammainccinv,gammaln,logsumexp
from ..dpm_target_qualification.model import design_a,log_cluster,cluster_posterior
from ..minimax_followup.gamma import log_mass,conditional_quantile
from ..engines import generator,collapsed_global_posterior

def variance_draw(rng,a,b,p):
 a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float))
 if np.any(a<=0) or np.any(b<=0) or not np.isfinite([a,b]).all():raise ValueError('finite positive Gamma parameters')
 lower=b/p.variance_max;q=gammaincc(a,lower);u=rng.random(a.shape)
 if np.any((u<=0)|(u>=1)):raise ArithmeticError('noninterior random uniform')
 target=q*u;t=gammainccinv(a,target)
 for idx in np.ndindex(a.shape):
  if target[idx]<1e-250 or not np.isfinite(t[idx]):t[idx]=conditional_quantile(float(a[idx]),float(lower[idx]),math.inf,float(1-u[idx]))
 if np.any(t<lower) or not np.isfinite(t).all():raise ArithmeticError('unresolved restricted IG sample')
 return b/t

def log_marginal(n,mean,S,g,p):
 n,mean,S=np.broadcast_arrays(np.asarray(n,float),mean,S)
 if np.any(n<0) or np.any(S<0) or not np.isfinite([n,mean,S]).all() or not math.isfinite(g):raise ValueError('valid centered sufficient statistics')
 k=p.mean_precision+n;a=p.variance_shape+n/2;b=p.variance_scale+.5*(S+p.mean_precision*n*(mean-g)**2/k)
 q=gammaincc(a,b/p.variance_max)
 with np.errstate(divide='ignore'):lz=np.log(q)
 for idx in np.ndindex(n.shape):
  if q[idx]<1e-250:lz[idx]=log_mass(float(a[idx]),float(b[idx]/p.variance_max),math.inf)
 normalizer=log_mass(p.variance_shape,p.variance_scale/p.variance_max,math.inf)
 result=-n*.5*math.log(2*math.pi)+.5*np.log(p.mean_precision/k)+p.variance_shape*math.log(p.variance_scale)-gammaln(p.variance_shape)+gammaln(a)-a*np.log(b)+lz-normalizer
 return np.where(n==0,0.,result)

def parameters(z,labels,g,p):
 ids=np.unique(labels);n=np.array([np.sum(labels==j) for j in ids],float)
 means=np.array([np.mean(z[labels==j]) for j in ids]);S=np.array([np.dot(z[labels==j]-m,z[labels==j]-m) for j,m in zip(ids,means)])
 k=p.mean_precision+n;a=p.variance_shape+n/2;b=p.variance_scale+.5*(S+p.mean_precision*n*(means-g)**2/k)
 return ids,n,means,k,a,b

class Sampler:
 def __init__(self,data,domain,seed,chain,p=None,fixed_labels=None):
  self.p=design_a(domain) if p is None else p;self.domain=domain
  y=np.asarray(data,float)
  if y.ndim!=1 or not len(y) or not np.isfinite(y).all():raise ValueError('finite nonempty observations')
  self.z=(y-self.p.offset)/self.p.anchor
  if domain=='positive':
   if np.any(self.z<=0):raise ValueError('positive support required')
   self.z=np.log(self.z)
  elif domain!='real':raise ValueError('domain')
  self.rng=generator(seed,chain);self.g=self.p.center+[-2.,-.5,.5,2.][chain%4]*self.p.global_sd
  order=np.argsort(self.z);self.labels=np.zeros(len(y),int)
  if chain%4==1:self.labels[order]=np.arange(len(y))*min(4,len(y))//len(y)
  elif chain%4==2:self.labels[order[-1]]=1 if len(y)>1 else 0
  elif chain%4==3:self.labels=np.arange(len(y))%min(8,len(y))
  self.fixed=fixed_labels is not None
  if self.fixed:
   _,self.labels=np.unique(np.asarray(fixed_labels,int),return_inverse=True)
   if self.labels.shape!=self.z.shape:raise ValueError('oracle partition shape')
  self.iteration=0
 def state(self):return dict(labels=self.labels.tolist(),g=self.g,rng=self.rng.bit_generator.state,iteration=self.iteration)
 def restore(self,s):
  labels=np.asarray(s['labels'],int)
  if labels.shape!=self.z.shape or np.any(labels<0) or np.any(labels>=len(labels)) or not math.isfinite(s['g']):raise ValueError('invalid checkpoint')
  self.labels=labels;self.g=float(s['g']);self.rng.bit_generator.state=s['rng'];self.iteration=int(s['iteration'])
 def step(self):
  z=self.z;p=self.p;N=len(z)
  if not self.fixed:
   n=np.bincount(self.labels,minlength=N).astype(float);means=np.zeros(N);ss=np.zeros(N)
   for j in np.flatnonzero(n):
    part=z[self.labels==j];means[j]=part.mean();ss[j]=np.dot(part-means[j],part-means[j])
   for i in self.rng.permutation(N):
    old=self.labels[i];x=z[i];count=n[old]
    if count==1:n[old]=means[old]=ss[old]=0.
    else:
     newmean=means[old]-(x-means[old])/(count-1)
     newss=ss[old]-(x-means[old])*(x-newmean)
     tol=128*np.finfo(float).eps*max(1.,ss[old])
     if newss < -tol:raise ArithmeticError('negative Welford scatter')
     n[old]=count-1;means[old]=newmean;ss[old]=max(0.,newss)
    active=np.flatnonzero(n);empty=int(np.flatnonzero(n==0)[0]);ids=np.r_[active,empty]
    counts=n[ids];m=means[ids];S=ss[ids];newmean=(counts*m+x)/(counts+1);newS=S+counts/(counts+1)*(x-m)**2
    lp=np.log(np.r_[counts[:-1],p.alpha])+log_marginal(counts+1,newmean,newS,self.g,p)-log_marginal(counts,m,S,self.g,p)
    probs=np.exp(lp-logsumexp(lp));u=self.rng.random();choice=int(np.searchsorted(np.cumsum(probs),u))
    if choice==len(ids):raise ArithmeticError('allocation CDF roundoff')
    j=ids[choice];self.labels[i]=j;n[j]+=1;means[j]=newmean[choice];ss[j]=newS[choice]
  ids,n,means,k,a,b=parameters(z,self.labels,self.g,p)
  v=variance_draw(self.rng,a,b,p)
  center,var=collapsed_global_posterior(n,n*means,v,p)
  self.g=float(center+math.sqrt(var)*self.rng.normal());self.iteration+=1
 def atoms(self,rng):
  ids,n,means,k,a,b=parameters(self.z,self.labels,self.g,self.p)
  v=variance_draw(rng,a,b,self.p);theta=(self.p.mean_precision*self.g+n*means)/k+np.sqrt(v/k)*rng.normal(size=len(n))
  return n,theta,v

def partition_log_target(z,labels,g,p):
 ids,n,m,k,a,b=parameters(np.asarray(z,float),np.asarray(labels,int),g,p)
 return float(len(ids)*math.log(p.alpha)+gammaln(n).sum()+sum(log_cluster(np.asarray(z)[np.asarray(labels)==j],g,p) for j in ids))
