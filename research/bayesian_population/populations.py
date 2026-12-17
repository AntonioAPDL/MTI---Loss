"""Prospective generator and truth oracles. Never imported by fit functions.

Definitions reproduce the frozen geometries; no frozen observations are read.
"""
from functools import lru_cache
import numpy as np
from scipy.special import ndtr,ndtri,gammainc
from scipy.optimize import brentq
from .distributions import MixtureDraw
from .engines import generator

FUNCTIONAL=('normal','mild','contact','active','left','heavy','split','box')
OPERATIONAL=('Exp','Stretch','Below','LN160','Mixture','Diffuse')


def contact_constant():
    def tilt(h):
        z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-.9,0,15)
        return ((ndtr(z-2*h)-ndtr(-z-2*h))/.9-1)/np.sqrt(np.expm1(h*h))
    return brentq(lambda h:tilt(h)+.1,.15,.25)


@lru_cache(None)
def log_scale(law):
    return {'mild':.15,'contact':contact_constant(),'active':.5,'left':-.5,'heavy':1.25,'LN160':1.6}[law]


def quantile(law,u):
    u=np.asarray(u,float)
    if law=='normal':return ndtri(u)
    if law=='box':return u
    if law=='split':return np.where(u<=.94,u/.94,3+(u-.94)/.06)
    if law in FUNCTIONAL or law=='LN160':
        h=log_scale(law);return np.sign(h)*np.exp(h*ndtri(u)-h*h/2)
    if law=='Exp':return -np.log1p(-u)
    if law=='Stretch':
        h=1.25;q=np.exp(h*ndtri(.99));A=np.exp(h*h/2)
        first_tail=A*ndtr(h-ndtri(.99));S=A+2*(first_tail-.01*q)
        y=np.exp(h*ndtri(u));return (y+2*np.maximum(0,y-q))/S
    raise ValueError('mixture generator uses separate component stream')


def generate(law,n,index,entropy,phase=1):
    laws=FUNCTIONAL+OPERATIONAL
    if law not in laws or n<2 or index<0:raise ValueError('invalid prospective key')
    k=laws.index(law)
    g=generator(entropy,phase,k,n,index,0);u=g.random(n);latent=-1
    if law in FUNCTIONAL or law in ('Exp','Stretch','LN160'):
        x=quantile(law,u)
    elif law=='Mixture':
        z=g.random(n)<.15;latent=int(z.sum());h=np.where(z,.7,.5)
        x=np.where(z,4.,1.)*np.exp(h*ndtri(u)-h*h/2)/1.45
    else:
        p,a,b={'Below':(.01,100,1),'Diffuse':(.015,40,10)}[law]
        z=g.random(n)<p;latent=int(z.sum())
        x=np.where(z,a+b*g.exponential(size=n),-np.log1p(-u*(-np.expm1(-10))))
    multiplier=float(np.exp(generator(entropy,phase,k,n,index,1).uniform(-2,2)))
    return np.sort(x*multiplier),dict(law=law,n=n,index=index,phase=phase,
          multiplier=multiplier,latent_count=latent,entropy=int(entropy))


def truth(law,x):
    x=np.asarray(x,float)
    if law=='normal':return ndtr(x),-np.exp(-x*x/2)/np.sqrt(2*np.pi),0.,1.
    if law=='left':
        p,m,mu,s=truth('active',-x);return 1-p,m-mu,-mu,s
    if law in ('mild','contact','active','heavy','LN160'):
        h=log_scale(law);z=np.where(x>0,np.log(np.maximum(x,1e-300))/h+h/2,-np.inf)
        return ndtr(z),ndtr(z-h),1.,np.sqrt(np.expm1(h*h))
    if law=='Mixture':
        d=MixtureDraw([.85,.15],[-.125-np.log(1.45),np.log(4/1.45)-.245],[.25,.49],'positive')
        return d.cdf(x),d.partial_moment(x,1),d.mu,d.sigma
    if law in ('box','split'):
        a=np.clip(x,0,1)
        if law=='box':return a,a*a/2,.5,1/np.sqrt(12)
        b=np.clip(x-3,0,1)
        return .94*a+.06*b,.47*a*a+.06*(3*b+b*b/2),.68,np.sqrt(1/12+9*.94*.06)
    if law=='Exp':
        z=np.maximum(x,0);return -np.expm1(-z),gammainc(2,z),1.,1.
    if law=='Stretch':
        h=1.25;q=np.exp(h*ndtri(.99));A=np.exp(h*h/2);B=np.exp(2*h*h)
        u=A*ndtr(h-ndtri(.99));v=B*ndtr(2*h-ndtri(.99));S=A+2*(u-.01*q)
        y=np.maximum(0,S*x);orig=np.minimum(y,q)+np.maximum(0,y-q)/3
        z=np.where(orig>0,np.log(np.maximum(orig,1e-300))/h,-np.inf)
        p=ndtr(z);m=A*ndtr(z-h)
        mm=np.where(y>q,3*m-2*(A-u)-2*q*(p-.99),m)/S
        s=np.sqrt((B+8*v-12*q*u+.04*q*q)/S**2-1)
        return p,mm,1.,s
    if law in ('Below','Diffuse'):
        p,t,g={'Below':(.01,100,1),'Diffuse':(.015,40,10)}[law]
        body=np.clip(x,0,10);norm=-np.expm1(-10)
        tail=np.maximum(0,(x-t)/g);q=-np.expm1(-tail)
        F=(1-p)*(-np.expm1(-body))/norm+p*q
        M=(1-p)*gammainc(2,body)/norm+p*(t*q+g*gammainc(2,tail))
        mu=(1-p)*gammainc(2,10)/norm+p*(t+g)
        v=(1-p)*2*gammainc(3,10)/norm+p*(t*t+2*t*g+2*g*g)-mu*mu
        return F,M,mu,np.sqrt(v)
    raise ValueError('unknown law')


@lru_cache(None)
def oracle(law,eta=.1,c=.9):
    if law not in FUNCTIONAL or c!=.9:raise ValueError('analytic oracle covers eight locked c=.9 geometries')
    mu,sd=truth(law,np.array([0.]))[2:]
    def integrated(u):
        if law=='normal':return -np.exp(-ndtri(u)**2/2)/np.sqrt(2*np.pi)
        if law=='box':return u*u/2
        if law=='split':return min(u,.94)**2/1.88+3*max(u-.94,0)+max(u-.94,0)**2/.12
        h=log_scale(law);return np.sign(h)*ndtr(ndtri(u)-h)
    def disp(u):return ((integrated(u+c)-integrated(u))/c-mu)/sd
    def root(target):
        return 0. if disp(0)>=target else 1-c if disp(1-c)<=target else brentq(lambda u:disp(u)-target,0,1-c,xtol=3e-16)
    a,b=root(-eta),root(eta)
    if law=='box':free=.05;tie=b>a+1e-12
    elif law=='normal':free=.05;tie=False
    elif law=='split':free=0.;tie=min(b,.04)>a+1e-12
    else:
        h=log_scale(law);z=brentq(lambda z:ndtr(z-h)-ndtr(-z-h)-c,0,15)
        free=float(ndtr(-h-z));tie=False
    start=float(np.clip(free,a,b));L,U=map(float,quantile(law,[start,start+c]))
    return dict(L=L,U=U,W=U-L,mu=mu,sd=sd,start=start,tie=tie,
                start_set=[a,min(b,.04) if law=='split' and tie else b] if tie else [start,start],
                displacement=float(disp(start)*sd),mass=c,eta=eta)
