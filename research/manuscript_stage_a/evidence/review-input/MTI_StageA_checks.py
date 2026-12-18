"""Independent deterministic Stage A arithmetic checks. Python 3 + SciPy.
No repository import, no simulation, no stochastic seed.
"""
from math import comb, exp, sqrt, log
from fractions import Fraction as F
from scipy.stats import norm
from scipy.optimize import brentq

def bin_cdf(n, j, p):
    return sum((comb(n,k)*p**k*(1-p)**(n-k) for k in range(j+1)), F(0))

def rank(n,m):
    c,eta,s,b=F(9,10),F(1,10),F(13,1000),F(37,1000)
    a=eta**2/(1+eta**2)
    g=lambda x: eta**2*(1-x)**2/x
    assert a<s<=b and s+b<=1 and g(s)+g(b)>1
    lower=1-bin_cdf(n,2*m+1,1-c)-max(2*bin_cdf(n,m,s),bin_cdf(n,m,a)+bin_cdf(n,m,b))
    return lower,1-bin_cdf(n,m,a)

def scan(n,k,c):
    h=n-k+1; d=1-c
    total=F(0)
    for M in range(2*h,n+1):
        paths=sum(comb(M,j)-comb(M,h-1) for j in range(h,M-h+1))
        total+=comb(n,M)*(2*d)**M*(1-2*d)**(n-M)*F(paths,2**M)
    return total

def scan_recurrence(n,k,c):
    # independent integer path DP for small n
    h=n-k+1; d=1-c; total=F(0)
    for M in range(2*h,n+1):
        count=0
        for j in range(h,M-h+1):
            dp={(j,0):1}
            for t in range(M):
                nd={}
                for (height,down),val in dp.items():
                    for dh,dd in [(1,0),(-1,1)]:
                        a,b=height+dh,down+dd
                        if a>=h and b<=j and t+1-b<=M-j:
                            nd[a,b]=nd.get((a,b),0)+val
                dp=nd
            count+=dp.get((M-j,j),0)
        total+=comb(n,M)*(2*d)**M*(1-2*d)**(n-M)*F(count,2**M)
    return total

def contact(h,c=.9):
    # mean-one lognormal; equal endpoint densities => zL+zU=-2h
    z=brentq(lambda z:norm.cdf(-2*h-z)-norm.cdf(z)-c,-15,-h)
    u=norm.cdf(z); zl,zr=z,-2*h-z
    L,U=exp(h*zl-h*h/2),exp(h*zr-h*h/2)
    sigma=sqrt(exp(h*h)-1)
    mean=(norm.cdf(zr-h)-norm.cdf(zl-h))/c
    f0=norm.pdf(zl)/(h*L)
    K=((1+(log(U)+h*h/2)/h**2)/U-(1+(log(L)+h*h/2)/h**2)/L)/f0**2
    D=(U-L)/(c*sigma)
    return (1-mean)/sigma,u,U-L,D,K,K/(2*D**2)

if __name__=="__main__":
    rho=F(100,101)
    assert 1-rho**301<F(95,100)<=1-rho**302
    for n,m in [(301,0),(302,0),(477,1),(478,1),(500,1),(500,2)]:
        lo,hi=rank(n,m); assert lo<=hi
        print(f"rank {n=} {m=}: {float(lo):.12f} {float(hi):.12f}")
    assert rank(301,0)[1]<F(95,100)<=rank(302,0)[0]
    assert rank(477,1)[1]<F(95,100)<=rank(478,1)[0]
    assert rank(500,1)[0]>F(95,100)>rank(500,2)[1]
    for n in range(2,15):
        for k in range(2,n+1):
            for c in [F(1,2),F(9,10)]:
                assert scan(n,k,c)==scan_recurrence(n,k,c)
    for k in (466,467): print(f"scan {k=}: {float(scan(500,k,F(9,10))):.12f}")
    assert scan(500,466,F(9,10))<F(95,100)<scan(500,467,F(9,10))
    qerr=2*bin_cdf(768,24,F(1,20))
    assert qerr<F(2,100)
    print(f"two-candidate posterior check bound: {float(qerr):.12f}")
    h=brentq(lambda h:contact(h)[0]-.1,.1,.3,xtol=1e-14)
    _,u,w,D,K,C=contact(h)
    print(f"lognormal h={h:.14f} u={u:.12f} width={w:.12f} D={D:.12f} K={K:.12f} C={C:.12f}")
    assert abs(h-.184240745485511)<1e-10 and abs(C-2.584595)<1e-6
    for eta in (.09,.099):
        c=.9; sigma=sqrt(exp(h*h)-1)
        def mx(v):
            return (norm.cdf(norm.ppf(v+c)-h)-norm.cdf(norm.ppf(v)-h))/c
        v=brentq(lambda v:mx(v)-1+eta*sigma,u,1-c-1e-12,xtol=1e-15)
        width=exp(h*norm.ppf(v+c)-h*h/2)-exp(h*norm.ppf(v)-h*h/2)
        print(f"price ratio at {eta}: {(width-w)/(.1-eta)**2:.12f}")
    print("All deterministic checks passed.")
