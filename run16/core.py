import numpy as np, ctypes as ct
from scipy.special import ndtr,ndtri,gammainc,expit
from scipy import stats
from legacy.laws import H,M,quantile,cdf_moment,sd
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
laws=['LN125','Matched','Stretch','Shift100','Shift20','LN150','Exp','Gamma','Weibull','Normal','Shift12']
def sample(l,b,phase,n=500,m=100):
 r=np.random.default_rng([151602,phase,l,b]);u=r.random((m,n))
 if l<3:y=quantile(l+1,u)
 elif l in [3,4]:y=-np.log1p(-u)+(100 if l==3 else 20)*(r.random(u.shape)<.015)
 elif l==5:y=np.exp(1.5*ndtri(u)-1.125)
 elif l==6:y=-np.log1p(-u)
 elif l==7:y=r.gamma(.5,size=u.shape)
 elif l==8:y=np.log1p(-u)**2
 elif l==9:y=ndtri(u)
 else:y=-np.log1p(-u)+100*(r.random(u.shape)<.012)
 scale=np.exp(r.uniform(-2,2,(m,1)))
 return y*scale,scale
def truth(l,y):
 if l!=9:y=np.clip(y,1e-300,1e200)
 if l<3:return (*cdf_moment(l+1,y),1,sd[l+1])
 if l in [3,4]:
  a=100 if l==3 else 20
  p,m=cdf_moment(0,y);q,g=cdf_moment(0,np.maximum(y-a,0))
  return .985*p+.015*q,.985*m+.015*(g+a*q),1+.015*a,np.sqrt(1+.015*.985*a*a)
 if l==5:
  z=(np.log(y)+1.125)/1.5
  return ndtr(z),ndtr(z-1.5),1,np.sqrt(np.expm1(2.25))
 if l==6:return (*cdf_moment(0,y),1,1)
 if l==7:return gammainc(.5,y),.5*gammainc(1.5,y),.5,np.sqrt(.5)
 if l==8:return -np.expm1(-np.sqrt(y)),2*gammainc(3,np.sqrt(y)),2,np.sqrt(20)
 if l==9:return ndtr(y),-stats.norm.pdf(y),0,1
 p,m=cdf_moment(0,y);q,g=cdf_moment(0,np.maximum(y-100,0));return .988*p+.012*q,.988*m+.012*(g+100*q),2.2,np.sqrt(119.56)
from functools import lru_cache
from scan import required
lib=ct.CDLL('./engine.so');i,d=ct.c_int,ct.c_double
vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
ints=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
lib.profile.argtypes=[i,i,vec,vec,d,d,vec,ints];lib.profile.restype=None
lib.draw.argtypes=[i,vec,i,ct.c_uint64,d,d,d,d,vec,ints];lib.draw.restype=d
def profile(x,w,c=.9,e=.1,check=False):
 x=np.ascontiguousarray(x,float);w=np.ascontiguousarray(w,float);n=len(x)
 if x.shape!=w.shape or x.ndim!=1 or n<2 or not np.all(np.diff(x)>0) or not np.all(w>0) or not 0<c<1 or e<0:raise ValueError
 z=np.empty(13);D=np.zeros((n,n+1) if check else (1,1),np.int32)
 lib.profile(int(check),n,x,w,c,e,z,D)
 if not np.isfinite(z).all():raise ArithmeticError
 return (z,D[:,:-1].cumsum(1)) if check else z
@lru_cache(None)
def grid(g,n):return np.exp(ndtri((np.arange(g)+.5)/g)*np.sqrt(1+1/(n+.01)))
def predictive(x,a,c=.9,e=.1,g=4096):
 if not a:return profile(x,np.ones(len(x)),c,e)
 y=np.r_[x,grid(g,len(x))*np.exp(np.log(x).sum()/(len(x)+.01))];j=y.argsort()
 return profile(y[j],np.r_[np.ones(len(x)),np.full(g,a/g)][j],c,e)
@lru_cache(None)
def gate(n,c):return required(n,str(c))
@lru_cache(None)
def betagate(n,c):
 return next((k for k in range(1,n) if stats.beta.sf(c,k,n-k)>=.95),n)
def learn(data,seed=1,B=384,c=.9,e=.1,alpha=1.,g=4096):
 x=np.sort(np.asarray(data,float));n=len(x)
 if x.ndim!=1 or n<3 or not np.isfinite(x).all() or not np.all(np.diff(x)>0) or (alpha and x[0]<=0) or not 0<=alpha<=10 or not .5<=c<1 or e<0 or B<1:raise ValueError
 D=np.zeros((1+int(alpha>0),2,n,n+1),np.int32);O=np.zeros((len(D),2*B,13))
 rem=lib.draw(n,x,B,int(seed),alpha,np.log(x).sum()/(n+.01) if alpha else 0,c,e,O,D)
 if rem>1e-15 or not np.isfinite(O).all():raise ArithmeticError
 out={}
 for r,name in enumerate(['BB','DP'][:len(D)]):
  h=np.flatnonzero(D[r].any(axis=(0,2)));h=h[-1]+1 if len(h) else 1
  count=D[r,:,:h,:n].cumsum(2,dtype=np.int32);opts={}
  for kind,frac,minimum in [('direct',.95,2),('tight',.975,2),('scan',.95,gate(n,c)),('hybrid',.975,gate(n,c)),('beta',.95,betagate(n,c))]:
   a,b=np.where(count[0]>=B*frac);ok=b-a+1>=(minimum or n+1);a,b=a[ok],b[ok]
   if len(a):
    t=np.argmin(x[b]-x[a]);l,u=a[t],b[t]
    opts[kind]=(x[l],x[u],count[0,l,u]/B,count[1,l,u]/B,l,u)
   else:opts[kind]=(np.nan,)*6
  out[name]=(predictive(x,alpha if r else 0,c,e,g),O[r],opts)
 return out
