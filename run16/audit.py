from pilot import *
import subprocess
from pathlib import Path
from certificate import bounds
def test():
 src=Path('pilot.cpp').read_text()
 brute=src[:src.index('  int mass=')] + '''
  for(int i=0;i<h;i++)for(int j=0;j<m;j++){
    const double prob=(p[j]-P[i])/total;
    if(prob>=.9 && fabs((y[j]-M[i])/(p[j]-P[i])-mu)<=.1*sd)out[((b>=B)*h+i)*m+j]++;
  }
 '''+src[src.index('  P[0]=M[0]=0;',src.index('  int mass=')):]
 subprocess.run(['g++','-O3','-shared','-fPIC','-x','c++','-','-o','brute.so'],input=brute,text=True,check=True)
 alt=ct.CDLL('./brute.so').simulate;alt.argtypes=sim.argtypes;alt.restype=None
 total=0
 for l in range(11):
  for n in [100,500]:
   for j,x in enumerate(data15(l,0,3,n,77)):
    for f in range(3):
     B=80;u,O,T=posterior(x,B,j,f);V=np.zeros_like(O);Z=np.empty_like(T)
     alt(x,n,u,len(u),O.shape[1],B,j,f,.5,Z,V)
     assert np.array_equal(V,O) and np.array_equal(Z,T)
     total+=B*O.size
     if f==0:
      d=learn(x,j,B,alpha=0)['BB'][2]['hybrid'];v=decide(x,u,O,B)[0]
      np.testing.assert_allclose([*d[:2],d[3]*B],v[:3])
 print('predicates',total,'and 66 BB primary actions checked')
 for k in (0,1,4,13):
  x=np.r_[np.linspace(.01,3,500-k),np.linspace(100,101,k)]
  u,O,T=posterior(x,6000,991+k,2)
  a=.5+k;z=550
  assert abs(T[:,2].mean()-a/z)<5*np.sqrt(a*(z-a)/(z*z*(z+1)*len(T)))
  # expected tail offset for k>0 is essentially 1/k below minimum, else uniform
  m=(1-a/z)*x[:500-k].mean()+a/z*(106 if not k else 101-1/k)
  assert abs(T[:,0].mean()-m)<5*T[:,0].std()/np.sqrt(len(T))
 print('posterior moments verified')
 for n in [301,302,478,500]:
  for j in (0,1,2):
   a=stats.binom.cdf(j,n,1/101);b=stats.binom.cdf(j,n,.037);d=2*stats.binom.cdf(j,n,.013)
   v=1-stats.beta.cdf(.90,n-1-2*j,2+2*j)-max(a+b,d)
   assert abs(v-float(bounds(n,j)[0]))<1e-12
 print('12 rational certificates checked against SciPy')
if __name__=='__main__':test()
