"""Independent SciPy density quadrature for all fourteen scheduled laws."""
import numpy as np
from scipy.stats import norm,lognorm,expon
from scipy.integrate import quad
from scipy.special import ndtri,ndtr
from .populations import FUNCTIONAL,OPERATIONAL,truth,log_scale


def density(law,x):
    if law=='normal':return norm.pdf(x)
    if law=='left':return lognorm.pdf(-x,.5,scale=np.exp(-.125)) if x<0 else 0.
    if law in ('mild','contact','active','heavy','LN160'):
        h=log_scale(law);return lognorm.pdf(x,h,scale=np.exp(-h*h/2))
    if law=='box':return float(0<=x<=1)
    if law=='split':return .94*float(0<=x<=1)+.06*float(3<=x<=4)
    if law=='Exp':return expon.pdf(x)
    if law=='Mixture':return .85*lognorm.pdf(x,.5,scale=np.exp(-.125)/1.45)+.15*lognorm.pdf(x,.7,scale=4*np.exp(-.245)/1.45)
    if law in ('Below','Diffuse'):
        p,a,b={'Below':(.01,100,1),'Diffuse':(.015,40,10)}[law]
        return (1-p)*np.exp(-x)/(-np.expm1(-10))*float(0<=x<=10)+p*expon.pdf(x,loc=a,scale=b)
    if law=='Stretch':
        h=1.25;q=np.exp(h*ndtri(.99));A=np.exp(h*h/2)
        u=A*ndtr(h-ndtri(.99));S=A+2*(u-.01*q)
        y=S*x
        return S*lognorm.pdf(y,h) if y<=q else S/3*lognorm.pdf((y+2*q)/3,h)
    raise ValueError(law)


def run():
    rows=[]
    for law in FUNCTIONAL+OPERATIONAL:
        if law in ('normal','left'):
            cuts=[-np.inf,-100,-10,-1,0,1,10,100,np.inf]
        else:
            cuts=[0,.001,.1,1,3,4,10,40,50,100,1000,np.inf]
            if law=='Stretch':
                h=1.25;q=np.exp(h*ndtri(.99));A=np.exp(h*h/2);u=A*ndtr(h-ndtri(.99));S=A+2*(u-.01*q)
                cuts=sorted(set(cuts+[q/S]))
        values=np.zeros(3);worst=0.
        for lo,hi in zip(cuts,cuts[1:]):
            for k in range(3):
                values[k]+=quad(lambda x:x**k*density(law,x),lo,hi,epsabs=1e-9,epsrel=1e-9,limit=300)[0]
            F,M,mu,sd=truth(law,np.asarray(hi))
            worst=max(worst,abs(values[0]-F),abs(values[1]-M))
        raw2_error=abs(values[2]-(mu*mu+sd*sd))
        if worst>2e-7 or raw2_error>2e-6*max(1,mu*mu+sd*sd):
            raise AssertionError((law,worst,raw2_error))
        rows.append(dict(law=law,mass=values[0],mean=values[1],raw_second=values[2],
                         max_cdf_partial_error=worst,raw_second_error=raw2_error,status='PASS'))
    return rows


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
