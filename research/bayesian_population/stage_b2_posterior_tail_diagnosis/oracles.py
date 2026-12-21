"""Independent partition/g integration and high-precision physical references."""
import itertools,math
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaincc,gammaln,logsumexp

def partitions(n):
 if not isinstance(n,int) or n<1:raise ValueError('positive n')
 def rec(a):
  if len(a)==n:yield tuple(a);return
  for j in range(max(a)+2):yield from rec(a+[j])
 yield from rec([0])
def canonical(labels):
 table={};return tuple(table.setdefault(int(x),len(table)) for x in labels)

def independent_cluster(z,g,p,dps=60):
 import mpmath as mp
 with mp.workdps(dps):
  z=list(map(lambda x:mp.mpf(str(x)),z));N=len(z)
  if not N:return 0.
  k,a,b=map(lambda x:mp.mpf(str(x)),[p.mean_precision,p.variance_shape,p.variance_scale]);g=mp.mpf(str(g));vmax=mp.mpf(str(p.variance_max))
  mean=mp.fsum(z)/N;S=mp.fsum((x-mean)**2 for x in z);A=a+mp.mpf(N)/2;B=b+(S+k*N/(k+N)*(mean-g)**2)/2
  norm=mp.gammainc(a,b/vmax,mp.inf)
  # Integrate precision T=B/v directly, keeping the incomplete-Gamma tail.
  value=-mp.mpf(N)/2*mp.log(2*mp.pi)+mp.log(k/(k+N))/2+a*mp.log(b)-A*mp.log(B)+mp.log(mp.gammainc(A,B/vmax,mp.inf))-mp.log(norm)
  return float(value)

def physical_cluster(z,g,p):
 # Direct V-density integral of the normal marginal covariance, no primary
 # log-marginal helper or incomplete-Gamma formula for the updated cluster.
 z=np.asarray(z,float);N=len(z)
 if not N:return 1.
 delta=z-g;matrix=np.eye(N)+np.ones((N,N))/p.mean_precision
 sign,logdet=np.linalg.slogdet(matrix);quadratic=float(delta@np.linalg.solve(matrix,delta))
 a,b=p.variance_shape,p.variance_scale;normalizer=gammaincc(a,b/p.variance_max)
 def logf(v):return -.5*N*math.log(2*math.pi*v)-.5*logdet-quadratic/(2*v)+a*math.log(b)-gammaln(a)-(a+1)*math.log(v)-b/v-math.log(normalizer)
 mode=min(p.variance_max,(b+quadratic/2)/(a+N/2+1));peak=logf(mode)
 val,err=quad(lambda v:math.exp(logf(v)-peak) if v else 0.,0,p.variance_max,epsabs=1e-12,epsrel=2e-12,limit=300,points=[mode])
 if err>1e-8*val:raise ArithmeticError('independent physical integral unresolved')
 return math.exp(peak)*val

def partition_reference(z,p):
 # Independent collapsed normal covariance determinant + explicit updated
 # Gamma tail. One-dimensional g integrals include all UNLABELLED partitions.
 z=np.asarray(z,float);parts=list(partitions(len(z)));logs=[];means=[];errors=[]
 for labels in parts:
  groups=[z[np.asarray(labels)==j] for j in range(max(labels)+1)]
  eppf=len(groups)*math.log(p.alpha)+sum(gammaln(len(group)) for group in groups)+gammaln(p.alpha)-gammaln(p.alpha+len(z))
  def log_density(g):
   value=-.5*((g-p.center)/p.global_sd)**2-math.log(p.global_sd*math.sqrt(2*math.pi))+eppf
   for group in groups:
    N=len(group);m=float(group.mean());scatter=float(np.dot(group-m,group-m));A=p.variance_shape+N/2;B=p.variance_scale+.5*(scatter+N*p.mean_precision/(N+p.mean_precision)*(m-g)**2)
    value+=-.5*N*math.log(2*math.pi)+.5*math.log(p.mean_precision/(p.mean_precision+N))+p.variance_shape*math.log(p.variance_scale)-gammaln(p.variance_shape)+gammaln(A)-A*math.log(B)+math.log(gammaincc(A,B/p.variance_max))-math.log(gammaincc(p.variance_shape,p.variance_scale/p.variance_max))
   return value
  # Twelve prior SD support cutoff: omitted prior probability <4e-33. This
  # independent practical integral is not an outward posterior certificate.
  lo=p.center-12*p.global_sd;hi=p.center+12*p.global_sd
  grid=np.linspace(lo,hi,129);peak=max(log_density(g) for g in grid)
  f=lambda g:math.exp(log_density(g)-peak)
  area,err=quad(f,lo,hi,epsabs=1e-11,epsrel=1e-10,limit=200)
  moment=quad(lambda g:g*f(g),lo,hi,epsabs=1e-11,epsrel=1e-10,limit=200)[0]/area
  logs.append(math.log(area)+peak);means.append(moment);errors.append(err/area)
 probabilities=np.exp(np.array(logs)-logsumexp(logs))
 return dict(partitions=[list(x) for x in parts],probabilities=probabilities.tolist(),E_g=float(probabilities@np.array(means)),E_K=float(probabilities@np.array([max(x)+1 for x in parts])),relative_quadrature_error=max(errors),scope='Independent ordinary floating integral with prior g cut at twelve SD; not formal enclosure')
