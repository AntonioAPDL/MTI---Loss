"""Stage 15B research API. All inputs and outputs use the caller's units."""
from core import *
def fixed_tilt(points,weights,c,delta):
 """Tight endpoints for the MTI estimating equations, delta in response units."""
 x=np.asarray(points,float);w=np.asarray(weights,float)
 if not 0<c<1 or x.ndim!=1 or x.shape!=w.shape or len(x)<2 or not np.all(np.isfinite(x)) or not np.isfinite(delta) or not np.all(np.isfinite(w)&(w>0)):raise ValueError
 v=np.argsort(x);x=x[v];w=w[v]/w.sum()
 if min(np.diff(x))<=0:raise ValueError('combine equal support points first')
 P=np.r_[0,w.cumsum()];M=np.r_[0,(w*x).cumsum()];P[-1]=1.
 breaks=np.unique(np.clip(np.r_[P,P-c],0,1-c))
 def mom(t):return np.interp(t,P,M)
 D=(mom(breaks+c)-mom(breaks))/c-M[-1]
 eps=1e-12*(x[-1]-x[0])
 if delta<D.min()-eps or delta>D.max()+eps:raise ValueError('unattainable tilt')
 j=int(np.argmin(abs(D-delta)))
 if abs(D[j]-delta)<=eps:t=breaks[j]
 else:
  i=D.searchsorted(delta);t=breaks[i-1]+(delta-D[i-1])*(breaks[i]-breaks[i-1])/(D[i]-D[i-1])
 alloc=np.maximum(0,np.minimum(P[1:],t+c)-np.maximum(P[:-1],t))
 included=np.flatnonzero(alloc>1e-13)
 return x[included[0]],x[included[-1]],alloc
def infer(data,seed,alpha=0,B=768,c=.9,e=.1):
 """Returns both posterior families if alpha>0. If alpha=0, computes BB only."""
 x=np.sort(np.asarray(data,float));results={}
 for name,(pp,z,actions) in learn(x,seed,B,c,e,alpha).items():
  q=actions['hybrid'];passed=np.isfinite(q[3]) and stats.binom.sf(round(q[3]*B)-1,B,.95)<=.01
  validated=None
  if name=='BB' and gate(len(x),c) is not None:
   validated=q[:2] if passed else (x[0],x[-1])
  tau=e*z[:,10].mean()/pp[10]
  results[name]=dict(predictive=pp,standardized=predictive(x,0 if name=='BB' else alpha,c,tau),draws=z,
   endpoint_median=np.median(z[:,:2],axis=0),intervals=np.quantile(z,[.025,.975],axis=0),actions=actions,validated=validated)
 return results
if __name__=='__main__':
 x=np.random.default_rng(11).lognormal(size=500)
 print(infer(x,471,1)['BB']['validated'])
 for c in [.75,.87,.90]:
  for i in range(100):
   rng=np.random.default_rng(i);v=np.sort(rng.normal(size=30));w=rng.exponential(size=30)
   z=profile(v,w,c);delta=z[3]*z[10]
   a,b,h=fixed_tilt(v,w,c,delta)
   assert abs(h.sum()-c)<1e-10 and abs(h@v/c-w@v/w.sum()-delta)<1e-9 and abs(b-a-z[2])<1e-9
 print('300 fixed tilt inversions verified')
