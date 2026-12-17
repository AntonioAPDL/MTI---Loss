from pathlib import Path
import pandas as pd,numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri
r=Path(__file__).resolve().parents[2]/'run16/out'
f=pd.read_csv(r/'function.csv');c=pd.read_csv(r/'coverage.csv');p=pd.read_csv(r/'protection.csv');d=pd.read_csv(r/'contrasts.csv')
def fval(l,k,col,e=.1,n=500):return f[(f.law==l)&(f.method==k)&np.isclose(f.eta,e)&(f.n==n)][col].item()
def cv(l,n,k,e=.1):return c[(c.law==l)&(c.n==n)&(c.key==k)&np.isclose(c.eta,e)].coverage.item()
for l,k,col,target,digits in [('heavy','emp','maeW',.360,3),('heavy','short','maeW',1.210,3),('heavy','zero','maeW',4.662,3),('normal','equal','maeW',.105,3),('active','minus','maeW',.150,3),('active','plus','maeW',2.514,3),('left','minus','maeW',2.546,3),('left','plus','maeW',.150,3)]:assert abs(fval(l,k,col)-target)<=.5*10**-digits,(l,k)
assert fval('heavy','plus','available')==0 and np.isclose(fval('left','minus','available'),1999/2000)
assert np.isclose(cv('split',1500,'W',.2),.9445) and np.isclose(cv('split',1500,'W',.25),.873)
# Independently compute the heavy-lognormal free/mean-preserving/constrained widths.
h=1.25;sd=np.sqrt(np.expm1(h*h));q=lambda u:np.exp(h*ndtri(u)-h*h/2);H=lambda u:ndtr(ndtri(u)-h)
z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-.9,0,10);u0=ndtr(-h-z)
shift=lambda u:((H(u+.9)-H(u))/.9-1)/sd
for eta,target in [(1,2.269),(.1,4.598),(0,11.168)]:
 u=u0 if abs(shift(u0))<=eta else brentq(lambda u:shift(u)+eta,u0,.099999999999)
 assert abs((q(u+.9)-q(u))-target)<.0005
assert abs(shift(u0)+.222)<.0005
# Evaluate mean threshold for the frozen Below law without fitting any sample.
mu_body=(1-11*np.exp(-10))/(1-np.exp(-10));second_body=(2-122*np.exp(-10))/(1-np.exp(-10))
mu=.99*mu_body+.01*101;sdB=np.sqrt(.99*second_body+.01*(101**2+1)-mu**2)
assert abs(mu_body-.999546)<.0000005 and abs(mu-.1*sdB-.999569)<.0000005
print('All retained prose error/availability, gap coverage, heavy population width and Below threshold anchors: PASS')
