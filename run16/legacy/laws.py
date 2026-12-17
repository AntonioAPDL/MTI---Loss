"""Scalar simulations. Evaluate true interval content and partial moments separately from fitting."""
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq

def moment(h,t,j):
    return np.exp((h*j)**2/2)*ndtr(t-j*h)/ndtr(t)
def skew(h,t):
    a,b,d=(moment(h,t,j) for j in (1,2,3))
    return (d-3*a*b+2*a**3)/(b-a*a)**1.5
H=brentq(lambda h:skew(h,3.5)-skew(1.25,np.inf),1.25,2)
Q=np.exp(1.25*ndtri(.99))
A=moment(1.25,np.inf,1)
M=moment(H,3.5,1)
B=moment(1.25,np.inf,2)
u=A*ndtr(1.25-ndtri(.99))
v=B*ndtr(2.5-ndtri(.99))
S=A+2*(u-.01*Q)
sd=np.array([1,np.sqrt(B/A**2-1),np.sqrt(moment(H,3.5,2)/M**2-1),
             np.sqrt((B+8*v-12*Q*u+.04*Q*Q)/S**2-1)])
names=['Exp','LN','Matched','Stretch']
def quantile(key,p):
    if key==0:return -np.log1p(-p)
    if key==2:return np.exp(H*ndtri(p*ndtr(3.5)))/M
    y=np.exp(1.25*ndtri(p))
    if key==1:return y/A
    return (y+2*np.maximum(0,y-Q))/S
def cdf_moment(key,x):
    if key==0:return -np.expm1(-x),1-(1+x)*np.exp(-x)
    if key==2:
        z=np.minimum(np.log(M*x)/H,3.5)
        return ndtr(z)/ndtr(3.5),ndtr(z-H)/ndtr(3.5-H)
    if key==1:
        z=np.log(A*x)/1.25
        return ndtr(z),ndtr(z-1.25)
    y=S*x
    z=np.log(np.minimum(y,Q)+np.maximum(0,y-Q)/3)/1.25
    p=ndtr(z);m=A*ndtr(z-1.25)
    return p,np.where(y>Q,3*m-2*(A-u)-2*Q*(p-.99),m)/S
def generate(key,rep):
    p=np.random.default_rng([261216,10,key,rep]).random(500)
    y=quantile(key,np.sort(p))
    assert np.all(np.diff(y)>0) and y[0]>0 and np.isfinite(y[-1])
    return y
if __name__=='__main__':
    import sys
    r=int(sys.argv[1]) if len(sys.argv)>1 else 1200
    x=np.array([[generate(l,i) for i in range(r)] for l in range(4)])
    np.save('build/x.npy',x)
    np.concatenate((x,np.tile(sd[:,None,None]*.05,(1,r,1))),axis=2).tofile('build/x.bin')
    print('Matched h',H,'scales',sd)
