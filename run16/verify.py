from analysis import *
from study import data
from scipy.optimize import linprog
def brute(x,w,c,e):
 w=w/w.sum();P=np.r_[0,w.cumsum()];mu=x@w;s=np.sqrt(((x-mu)**2)@w)
 F=np.zeros((len(x),len(x)),int);z=[]
 for i in range(len(x)):
  for j in range(i,len(x)):
   a,b=x[i],x[j]
   # minimum and maximum moment for any c-slice inside [a,b] with interior full
   p=w[i:j+1].sum()
   if p<c-1e-12:continue
   if j>i:F[i,j]=abs(x[i:j+1]@w[i:j+1]/p-mu)<=e*s+1e-12
   interior=w[i+1:j].sum()
   if interior>c+1e-12:continue
   if i==j:u=v=(a-mu)/s
   else:
    f=lambda h:((x[i+1:j]@w[i+1:j]+a*h+b*(c-interior-h))/c-mu)/s
    u=f(min(w[i],c-interior));v=f(max(0,c-interior-w[j]))
   if u<=e+1e-12 and v>=-e-1e-12:z.append((b-a,a,b))
 return min(z),F
def test():
 rng=np.random.default_rng(121);cases=0;err=[]
 for n in [5,8,10,13,20,29]:
  for k in range(160):
   x=np.sort(rng.normal(size=n));w=rng.exponential(size=n) if k%2 else np.ones(n)
   c=[.5,.75,.8,.9][(k//2)%4];e=[0,.05,.1,.4,1][k%5]
   t,D=profile(x,w,c,e,True);b,R=brute(x,w,c,e)
   assert abs(t[2]-b[0])<1e-9 and np.array_equal(D,R),(n,k,t,b)
   if t[2]>0:
    # epigraph LP for sum w_i rho_c(x_i^2-s x_i+v)-c*delta*s
    delta=t[3]*t[10];W=w/w.sum()
    obj=np.r_[c*(-x@W-delta),c,W]
    A=np.c_[x,-np.ones(n),-np.eye(n)]
    fit=linprog(obj,A,x*x,bounds=[(None,None)]*2+[(0,None)]*n)
    a,b=t[:2];val=np.r_[a+b,a*b,np.maximum(0,-(x-a)*(x-b))]@obj
    assert fit.success;err.append(abs(fit.fun-val))
   cases+=1
 print('brute and score matrices',cases,'LP',len(err),max(err));assert max(err)<1e-7
 for l in range(11):
  z=target(l);p,m,mu,s=truth(l,z[:2]);assert abs(np.diff(p)[0]-.9)<1e-10 and abs((np.diff(m)[0]/.9-mu)/s-z[3])<1e-10
  u=np.linspace(1e-8,.1-1e-8,10001)
  a=np.array([Q(l,y) for y in u]) if l in (3,4,10) else Q(l,u)
  b=np.array([Q(l,y+.9) for y in u]) if l in (3,4,10) else Q(l,u+.9)
  ok=abs((truth(l,b)[1]-truth(l,a)[1])/.9-mu)<=.1*s
  assert z[2]<=(b-a)[ok].min()+1e-7
 print('population profiles 11 passed')
def stability():
 rows=[]
 for l in [0,1,3,6,10]:
  for n in [100,500]:
   x,a=data(l,n,0)
   for j,y in enumerate(np.sort(x)):
    for alpha in [1,10]:
     pp=predictive(y,alpha);pp2=predictive(y,alpha,g=32768)
     rows.append(dict(law=laws[l],n=n,alpha=alpha,r=j,dW=abs(pp[2]-pp2[2])/(a[j,0]*moments(l)),dMPI=abs(pp[6]-pp2[6])/(a[j,0]*moments(l))))
 pd.DataFrame(rows).to_csv('out/grid.csv',index=False)
def moments(l):return truth(l,1.)[3]
if __name__=='__main__':test();stability()
