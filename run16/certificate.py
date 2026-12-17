"""Finite-sample rank certificates. Fractions avoid rounding a confidence threshold."""
from fractions import Fraction as F
from math import comb
def tail(n,m,r):
 return sum(comb(n,j)*r**j*(1-r)**(n-j) for j in range(m+1))
def bounds(n,m=0,c=F(9,10),e=F(1,10),s=F(13,1000),b=F(37,1000)):
 assert 0<=m and 2*m+2<=n and 0<c<1 and e>0
 a=e*e/(1+e*e)
 assert a<s<=b and s+b<=1 and e**2*((1-s)**2/s+(1-b)**2/b)>1
 C=tail(n,2*m+1,1-c)
 D=max(2*tail(n,m,s),tail(n,m,a)+tail(n,m,b))
 return max(F(0),1-C-D),1-tail(n,m,a)
def certified(x,m=1):
 import numpy as np
 y=np.sort(np.asarray(x,float))
 if y.ndim!=1 or not np.isfinite(y).all() or not (np.diff(y)>0).all():raise ValueError
 if bounds(len(y),m)[0]<F(19,20):raise ValueError('uncertified for this n and m')
 return y[m],y[-1-m]
if __name__=='__main__':
 import csv
 with open('out/bounds.csv','w') as f:
  w=csv.writer(f);w.writerow(['n','m','lower','upper'])
  for n in (100,250,301,302,350,477,478,500,1000,1500):
   for m in range(4):w.writerow([n,m,*map(float,bounds(n,m))])
 for m in range(6):
  lo=2*m+2;hi=3000
  while lo<hi:
   j=(lo+hi)//2
   if bounds(j,m)[0]>=F(19,20):hi=j
   else:lo=j+1
  print(m,hi,float(bounds(hi,m)[0]),float(bounds(hi-1,m)[1]))
 assert bounds(301)[1]<F(19,20)<=bounds(302)[0]
 assert bounds(500,2)[1]<F(19,20)<=bounds(500,1)[0]
