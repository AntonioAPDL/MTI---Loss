# Independent check: direct binomial sums plus a separate SciPy/beta implementation.
from fractions import Fraction as F
from math import comb
from scipy.stats import binom,beta
from pathlib import Path
import json

def cdf_exact(n,k,num,den):
 return F(sum(comb(n,j)*num**j*(den-num)**(n-j) for j in range(k+1)),den**n)
def values(n,m):
 C=cdf_exact(n,2*m+1,1,10)
 A=cdf_exact(n,m,1,101)
 s=cdf_exact(n,m,13,1000); b=cdf_exact(n,m,37,1000)
 return 1-C-max(2*s,A+b),1-A
rows=[]
for n,m in [(301,0),(302,0),(477,1),(478,1),(500,0),(500,1),(500,2)]:
 lo,hi=values(n,m)
 lo2=1-beta.cdf(.9,n-2*m-1,2*m+2)-max(2*binom.cdf(m,n,.013),binom.cdf(m,n,1/101)+binom.cdf(m,n,.037))
 hi2=binom.sf(m,n,1/101)
 assert abs(float(lo)-lo2)<1e-13 and abs(float(hi)-hi2)<1e-13
 rows.append(dict(n=n,m=m,lower=float(lo),upper=float(hi)))
 print(n,m,format(float(lo),'.12f'),format(float(hi),'.12f'))
assert values(301,0)[1]<F(19,20)<=values(302,0)[0]
assert values(500,2)[1]<F(19,20)<=values(500,1)[0]
e=F(1,10);s=F(13,1000);b=F(37,1000)
assert e*e*((1-s)**2/s+(1-b)**2/b)>1
# Independent scan calculation: finite sign-path recurrence, not scan.confidence.
def scan(n,k):
 h=n-k+1; total=F(0)
 for m in range(2*h,n+1):
  # DP over initial omitted count j and partial signs, fair 1/2 at each step.
  safe=0
  for j in range(h,m-h+1):
   # Conditional j down steps, starts at j; constrain every partial height >=h.
   dp={(0,0):1}
   for step in range(m):
    nxt={}
    for (up,dn),v in dp.items():
     if up<m-j and j+up-dn+1>=h:nxt[(up+1,dn)]=nxt.get((up+1,dn),0)+v
     if dn<j and j+up-dn-1>=h:nxt[(up,dn+1)]=nxt.get((up,dn+1),0)+v
    dp=nxt
   safe+=dp.get((m-j,j),0)
  total+=F(comb(n,m)*safe*8**(n-m),10**n)
 return total
# Use reflection independently at n=500; verify it by DP on small n first.
def reflect(n,k):
 h=n-k+1
 return sum((F(comb(n,m)*sum(comb(m,j)-comb(m,h-1) for j in range(h,m-h+1))*8**(n-m),10**n) for m in range(2*h,n+1)),F(0))
for n in range(2,15):
 for k in range(2,n+1):assert scan(n,k)==reflect(n,k)
for k in (466,467):print('simultaneous content',k,format(float(reflect(500,k)),'.12f'))
# Numerical sign condition for the whole population class; no simulated samples.
print('Exact 301/302 crossover, independent beta/binomial checks, small sign-path counts and 466/467 scan: PASS')
