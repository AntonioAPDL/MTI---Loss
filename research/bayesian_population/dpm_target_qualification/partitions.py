"""Tiny exact partition target oracle at fixed g; no Markov chain execution."""
import math
import numpy as np
from scipy.special import logsumexp,gammaln
from .model import log_cluster

def partitions(n):
 if n<0 or n>8:raise ValueError('enumeration restricted to n<=8')
 def visit(labels):
  if len(labels)==n:yield tuple(labels);return
  for k in range(max(labels,default=-1)+2):yield from visit(labels+[k])
 return list(visit([]))
def canonical(labels):
 mapping={};return tuple(mapping.setdefault(k,len(mapping)) for k in labels)
def log_target(x,labels,g,p):
 x=np.asarray(x,float);labels=canonical(labels)
 if len(labels)!=len(x):raise ValueError('one label per observation')
 value=gammaln(p.alpha)-gammaln(p.alpha+len(x))
 for k in sorted(set(labels)):
  cluster=x[np.array(labels)==k];value+=math.log(p.alpha)+gammaln(len(cluster))+log_cluster(cluster,g,p)
 return float(value)
def target(x,g,p):
 keys=partitions(len(x));logs=[log_target(x,k,g,p) for k in keys];z=logsumexp(logs)
 return keys,np.exp(np.array(logs)-z)
def conditional(x,labels,index,g,p):
 """CRP cluster-marginal ratios, independent of full target normalization."""
 x=np.asarray(x,float);others=[j for j in range(len(x)) if j!=index]
 rem=canonical([labels[j] for j in others]);groups=sorted(set(rem));keys=[];logs=[]
 for k in groups+[len(groups)]:
  members=[others[j] for j in range(len(others)) if rem[j]==k];cluster=x[members]
  logs.append(math.log(len(cluster)) + log_cluster(np.r_[cluster,x[index]],g,p)-log_cluster(cluster,g,p) if len(cluster) else math.log(p.alpha)+log_cluster([x[index]],g,p))
  lab=list(rem);lab.insert(index,k);keys.append(canonical(lab))
 return keys,np.exp(np.array(logs)-logsumexp(logs))
