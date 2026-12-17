from pilot import *
from scipy.integrate import quad
# Independent numerical integration of mixture densities, including the stretch transformation
def checkmoments():
 checks=0;worst=0.
 for l in range(len(names)):
  if l in [0,1]:
   h=1.25;q=np.exp(h*ndtri(.99)-h*h/2)
   K=1 if l==0 else 1+2*(ndtr(h-ndtri(.99))-.01*q)
   def f(x):
    y=K*x;g=1 if l==0 or y<=q else 3
    v=y if g==1 else (y+2*q)/3
    return K*np.exp(-.5*((np.log(v)+h*h/2)/h)**2)/(g*v*h*np.sqrt(2*np.pi))
   cuts=[q/K]
  else:
   p,t,g=[(.015,100,1),(.015,20,1),(.012,100,1),(0,10,1),(.012,100,1),(.02,6,1),(.01,100,1),(.014,100,1),(.015,40,10),(.0119,100,1),(.0116,100,1)][l-2]
   def f(x):
    body=np.exp(-x) if l<6 else (np.exp(-x)/(1-np.exp(-10)) if x<10 else 0)
    return (1-p)*body+(p/g*np.exp(-(x-t)/g) if x>t else 0)
   cuts=[t,10]
  edges=sorted(set([0,.01,1,4,10,20,50,100,101,210,*cuts,np.inf]));v=np.zeros(3)
  for a,b in zip(edges,edges[1:]):
   for k in range(3):v[k]+=quad(lambda x:x**k*f(x),a,b,epsabs=1e-11,epsrel=1e-11)[0]
   F,m,mu,s=pop15(l,min(1e10,b))
   err=np.max(abs(v[:2]-[F,m]));worst=max(worst,err)
   assert err<1e-7,(l,b,v,F,m)
   checks+=1
  assert abs(v[2]-s*s-mu**2)<1e-7
 print('CDF and partial moment checks',checks,'max error',worst,'second moments',len(names))
if __name__=='__main__':checkmoments()
