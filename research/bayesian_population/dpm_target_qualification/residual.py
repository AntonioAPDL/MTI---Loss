"""Exact algebra on supplied moment enclosures; conditional on their validity.

This does not outward-round Gaussian/lognormal kernels. Point floating queries
are not automatically valid input certificates. No omitted mass is normalized
away. Returned lower/upper event indicators retain ambiguity explicitly.
"""
from fractions import Fraction as F
from .stability import rational as R

def pair(x):
 l,u=map(R,x)
 if l>u:raise ValueError('ordered enclosure required')
 return l,u
def square_interval(x):
 l,u=pair(x);return (F(0) if l<=0<=u else min(l*l,u*u),max(l*l,u*u))
def enclose(retained,residual_mass,omitted_abs_first,omitted_second,c='.9',eta='.1'):
 r,a1,a2,c,h=map(R,(residual_mass,omitted_abs_first,omitted_second,c,eta))
 if not 0<=r<1 or min(a1,a2,h)<0 or not 0<c<1:raise ValueError('valid residual/moment/target values required')
 p=pair(retained['mass']);b=pair(retained['first']);mu=pair(retained['mean']);q=pair(retained['second'])
 if not 0<=p[0]<=p[1]<=1 or q[0]<0:raise ValueError('valid retained probability/second moment enclosures')
 keep=1-r;mass=(keep*p[0],min(F(1),keep*p[1]+r));first=(keep*b[0]-a1,keep*b[1]+a1)
 mean=(keep*mu[0]-a1,keep*mu[1]+a1);second=(keep*q[0],keep*q[1]+a2)
 m2=square_interval(mean);variance=(max(F(0),second[0]-m2[1]),max(F(0),second[1]-m2[0]))
 if mass[0]>0:
  ratios=[a/p for a in first for p in mass];conditional=(min(ratios),max(ratios));displacement=(conditional[0]-mean[1],conditional[1]-mean[0]);d2=square_interval(displacement)
  lower=bool(mass[0]>=c and d2[1]<=h*h*variance[0]);upper=bool(mass[1]>=c and d2[0]<=h*h*variance[1])
 else:conditional=displacement=None;lower=False;upper=bool(mass[1]>=c)
 return dict(mass=mass,first=first,mean=mean,second=second,variance=variance,retained_mean=conditional,raw_displacement=displacement,success_lower=lower,success_upper=upper,w2_squared_upper=2*r*q[1]+2*a2,scope='Exact enclosure algebra conditional on input enclosures and omitted-moment good event; positive true variance assumed. Not a deterministic posterior-tail guarantee.')
