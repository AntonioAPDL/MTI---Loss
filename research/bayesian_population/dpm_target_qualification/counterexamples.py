"""Closed-form laws for analytical counterexamples. No simulated datasets."""
import math
from scipy.integrate import quad
from scipy.optimize import brentq

def uniform_quantile(t,e):
 if not 0<=t<=1 or not 0<=e<1:raise ValueError('unit probabilities and 0<=epsilon<1')
 return t if e==0 else 2*t/(1-e+math.sqrt((1-e)**2+4*e*t))
def uniform_profile(e,c=.9,eta=.1):
 q=lambda t:uniform_quantile(t,e)
 mu=.5+e/6;sd=math.sqrt(1/12-e*e/36)
 mean=lambda u:quad(q,u,u+c,epsabs=1e-13,epsrel=1e-13)[0]/c
 d=lambda u:(mean(u)-mu)/sd
 width=lambda u:q(u+c)-q(u)
 # Increasing density => strictly decreasing width for e>0. At e=0
 # use explicitly declared leftmost selector for the unconstrained problem.
 free=1-c if e else 0.
 start=free if abs(d(free))<=eta else brentq(lambda u:d(u)-eta,0,1-c,xtol=1e-14) if e else (1-c)/2
 # At e=0 the objective is analytically the constant c, including ties.
 wfree=width(free) if e else c;w=width(start) if e else c
 return dict(epsilon=e,mean=mu,SD=sd,free_start=free,selected_free_tilt=d(free),critical_allowance=abs(d(free)) if e else 0.,constrained_start=start,free_width=wfree,width=w,price=w-wfree,zero_price=(e==0 or start==free))

def exponential_A(t):
 if not 0<=t<=1:raise ValueError('unit probability')
 s=1-t
 return s*math.log(s)-s if s else 0.
def exponential_profile(e=0.,separation=0.,c=.9,eta=.1):
 """Exact body-window optimizer when remote-overlap is certified absent.

 F=(1-e)Exp(1)+e(M+Exp(1)). The explicit crossing bound rules
 out any interval with returned-or-smaller width touching M. Thus all
 competing windows lie below M and body formulas are globally sufficient.
 """
 if not 0<=e<1-c or separation<0 or not 0<c<1 or eta<0:raise ValueError('valid separated exponential fixture')
 scale=1-e;mu=1+e*separation;sd=math.sqrt(1+e*(1-e)*separation**2)
 q=lambda t:-math.log1p(-t/scale)
 mean=lambda u:scale*(exponential_A((u+c)/scale)-exponential_A(u/scale))/c
 w=lambda u:q(u+c)-q(u)
 target=mu-eta*sd
 if mean(0)>=target:start=0.
 else:
  stop=math.nextafter(scale-c,0.)
  if mean(stop)<target:raise ArithmeticError('fixture requires a remote window; not certified by this body oracle')
  start=brentq(lambda u:mean(u)-target,0,stop,xtol=1e-14)
 W=w(start)
 if e and (W>=separation or e+scale*math.exp(-(separation-W))>=c):raise ArithmeticError('remote crossing exclusion unresolved')
 return dict(epsilon=e,separation=separation,mean=mu,SD=sd,free_width=w(0),width=W,price=W-w(0),start=start,TV_upper=e,body_window_certified=True)
