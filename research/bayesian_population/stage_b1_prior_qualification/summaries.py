"""Independent-outer-population uncertainty; failures remain in denominators."""
import math
import numpy as np
from scipy.stats import beta,binom

def event_interval(lower,upper,alpha=.05,exception=.0001):
 l,u=np.asarray(lower,int),np.asarray(upper,int)
 if l.ndim!=1 or l.shape!=u.shape or len(l)==0 or not 0<alpha<1 or not 0<=exception<1 or np.any(l<0) or np.any(u>1) or np.any(l>u):raise ValueError('ordered binary outer-population event indicators')
 n=len(l);k=int(l.sum());j=int(u.sum())
 lo=0. if k==0 else float(beta.ppf(alpha/2,k,n-k+1))
 hi=1. if j==n else float(beta.ppf(1-alpha/2,j+1,n-j))
 return dict(N_outer=n,definite_successes=k,possible_successes=j,ambiguous=int((u-l).sum()),lower=max(0,lo-exception),upper=min(1,hi+exception),confidence=1-alpha,residual_exception=exception,precision_met=(hi-lo)/2<=.025,method='Clopper-Pearson outer indicator bounds plus residual bad-event allowance; not component/sample count')

def quantile_interval(lower,upper,q=.5,alpha=.05,exception=.0001):
 l,u=np.asarray(lower,float),np.asarray(upper,float)
 if l.ndim!=1 or l.shape!=u.shape or len(l)==0 or np.isnan(l).any() or np.isnan(u).any() or np.any(l>u) or not 0<q<1 or not 0<alpha<1 or not 0<=exception<min(q,1-q):raise ValueError('ordered enclosures and interior quantile')
 n=len(l);l=np.sort(l);u=np.sort(u)
 # F_L(t)-delta <= F_true(t) <= F_U(t)+delta: invert shifted levels.
 a=int(binom.ppf(alpha/2,n,q-exception))
 b=int(binom.ppf(1-alpha/2,n,q+exception))+1
 lo=-math.inf if a==0 else float(l[a-1])
 hi=math.inf if b>n else float(u[b-1])
 point=float(np.quantile((l+u)/2,q)) if np.isfinite(l).all() and np.isfinite(u).all() else None
 width=hi-lo
 return dict(N_outer=n,q=q,lower=None if not math.isfinite(lo) else lo,upper=None if not math.isfinite(hi) else hi,lower_unbounded=not math.isfinite(lo),upper_unbounded=not math.isfinite(hi),ranks=[a,b],residual_exception=exception,confidence=1-alpha,status='UNRESOLVED' if not math.isfinite(width) or width>.15*max(1,abs(point or 0)) else 'PASS',scope='Distribution-free order ranks for enclosed iid outer values with residual-risk level shifts; numerical kernel enclosure validity is separate')

def mean_interval(values,second_moment_upper,alpha=.05):
 x=np.asarray(values,float)
 if x.ndim!=1 or not len(x) or not np.isfinite(x).all() or not math.isfinite(second_moment_upper) or second_moment_upper<0 or not 0<alpha<1:raise ValueError('finite values and valid analytic moment bound')
 mean=float(x.mean());radius=math.sqrt(second_moment_upper/(len(x)*alpha))
 nonnegative=bool((x>=0).all());top=max(1,int(math.ceil(len(x)*.01)))
 return dict(N_outer=len(x),mean=mean,lower=mean-radius,upper=mean+radius,method='Chebyshev with analytic bound, not fitted CLT',max=float(x.max()),top_1_percent_share=float(np.sort(x)[-top:].sum()/x.sum()) if nonnegative and x.sum()>0 else None,illustrative_only=True)

def missing_events(n):
 if not isinstance(n,int) or n<=0:raise ValueError('positive outer N')
 return event_interval([0]*n,[1]*n)
