"""Independent tiny-DP posterior predictive first/second moment quadrature."""
import math
import numpy as np
from scipy.integrate import quad,quad_vec
from scipy.special import gammaincc,gammaln,logsumexp
from .oracles import partitions

def variance_exponential(A,B,cap,coefficient):
 """Direct physical-V integration, independent of production quadrature."""
 q=float(gammaincc(A,B/cap))
 if q<=0:raise ArithmeticError('independent reference Gamma tail underflow')
 logden=gammaln(A)-A*math.log(B)+math.log(q)
 def logf(v):return -(A+1)*math.log(v)-B/v+coefficient*v
 mode=min(cap,B/(A+1));points=[mode,cap]
 disc=(A+1)**2-4*coefficient*B
 if coefficient>0 and disc>0:
  for x in [(A+1-math.sqrt(disc))/(2*coefficient),(A+1+math.sqrt(disc))/(2*coefficient)]:
   if 0<x<cap:points.append(x)
 peak=max(logf(v) for v in points)
 val,err=quad(lambda v:math.exp(logf(v)-peak) if v else 0.,0,cap,epsabs=1e-11,epsrel=1e-10,limit=160,points=sorted(set(points)))
 if val<=0 or err>1e-7*val:raise ArithmeticError('independent physical moment integral unresolved')
 return math.exp(peak+math.log(val)-logden)

def reference(z,p,domain):
 """Enumerate unlabelled partitions; integrate g, occupied atoms and a new Y.

 Conditional new-observation moments equal posterior expectations of population
 linear moments. No Markov chain, production RB helper or full G draw is used.
 """
 z=np.asarray(z,float);n=len(z);parts=list(partitions(n));rows=[]
 baseEv=p.variance_scale/(p.variance_shape-1)*gammaincc(p.variance_shape-1,p.variance_scale/p.variance_max)/gammaincc(p.variance_shape,p.variance_scale/p.variance_max)
 base_positive=[variance_exponential(p.variance_shape,p.variance_scale,p.variance_max,.5*r*r*(1+1/p.mean_precision)) for r in [1,2]] if domain=='positive' else None
 for labels in parts:
  groups=[z[np.asarray(labels)==j] for j in range(max(labels)+1)]
  EPPF=len(groups)*math.log(p.alpha)+sum(gammaln(len(a)) for a in groups)+gammaln(p.alpha)-gammaln(p.alpha+n)
  stats=[]
  for a in groups:
   m=len(a);mean=float(a.mean());S=float(np.dot(a-mean,a-mean));stats.append((m,mean,S,p.variance_shape+m/2,p.mean_precision+m))
  def integrand(g,moments):
   lp=EPPF-.5*((g-p.center)/p.global_sd)**2-math.log(p.global_sd*math.sqrt(2*math.pi));total1=0.;total2=0.
   for count,mean,S,A,k in stats:
    B=p.variance_scale+.5*(S+p.mean_precision*count/k*(mean-g)**2);M=(p.mean_precision*g+count*mean)/k
    q=float(gammaincc(A,B/p.variance_max))
    if q<=0:raise ArithmeticError('tiny reference support cutoff insufficient')
    lp+=-.5*count*math.log(2*math.pi)+.5*math.log(p.mean_precision/k)+p.variance_shape*math.log(p.variance_scale)-gammaln(p.variance_shape)+gammaln(A)-A*math.log(B)+math.log(q)-math.log(gammaincc(p.variance_shape,p.variance_scale/p.variance_max))
    if moments:
     if domain=='real':
      Ev=B/(A-1)*gammaincc(A-1,B/p.variance_max)/q;m1=M;m2=M*M+(1+1/k)*Ev
     else:
      m1=math.exp(M)*variance_exponential(A,B,p.variance_max,.5*(1+1/k));m2=math.exp(2*M)*variance_exponential(A,B,p.variance_max,2*(1+1/k))
     total1+=count*m1;total2+=count*m2
   if not moments:return lp
   prior1=g if domain=='real' else math.exp(g)*base_positive[0]
   prior2=g*g+(1+1/p.mean_precision)*baseEv if domain=='real' else math.exp(2*g)*base_positive[1]
   return lp,(total1+p.alpha*prior1)/(n+p.alpha),(total2+p.alpha*prior2)/(n+p.alpha)
  lo=p.center-12*p.global_sd;hi=p.center+12*p.global_sd;peak=max(integrand(g,False) for g in np.linspace(lo,hi,65))
  def f(g):
   lp,m1,m2=integrand(g,True);return math.exp(lp-peak)*np.array([1.,m1,m2])
  value,error=quad_vec(f,lo,hi,epsabs=1e-10,epsrel=1e-9,limit=200)
  rows.append(dict(partition=list(labels),log_weight=peak+math.log(value[0]),mu=value[1]/value[0],M2=value[2]/value[0],quadrature_error=error))
 weights=np.exp(np.array([r['log_weight'] for r in rows])-logsumexp([r['log_weight'] for r in rows]))
 return dict(mu=float(weights@np.array([r['mu'] for r in rows])),M2=float(weights@np.array([r['M2'] for r in rows])),partition_probabilities=weights.tolist(),partitions=[r['partition'] for r in rows],N_partitions=len(rows),method='Independent physical-V integration plus g/partition posterior predictive disintegration; twelve-prior-SD cutoff; ordinary numerical reference, not formal certificate')
