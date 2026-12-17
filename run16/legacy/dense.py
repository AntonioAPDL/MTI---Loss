import numpy as np
def spans(n,k):
 h=n-k
 l=np.concatenate([np.arange(j+1) for j in range(h,-1,-1)])
 return l,l+np.repeat(np.arange(k,n+1),np.arange(h+1,0,-1))-1
def shape(x,k,eta):
 m,n=x.shape;h=n-k
 if h<0 or k<2 or not np.isfinite(x).all() or np.any(np.diff(x)<=0):raise ValueError
 L,U=spans(n,k);N=2*h+1;L,U=L[:N],U[:N]
 s=x.std(1,keepdims=True);z=(x-x.mean(1,keepdims=True))/s
 def inside(t):
  b=np.c_[np.zeros(m),t.cumsum(1)]
  return (b[:,U+1]-b[:,L])/(U-L+1)
 d=inside(z);w=(x[:,U]-x[:,L])/s
 b=np.full_like(w,np.inf);b[:,:h+1]=abs(d[:,:h+1])
 if h:
  for j in range(m):
   a=np.searchsorted(d[j,:h+1],0)
   if abs(d[j,min(a,h)])<1e-13:b[j,min(a,h)]=0
   elif a and abs(d[j,a-1])<1e-13:b[j,a-1]=0
   else:
    assert 0<a<=h
    b[j,h+a]=0
 order=np.argsort(w,axis=1,kind='stable');I=np.arange(m)[:,None]
 t=b[I,order];ok=(t<=eta)&(t<np.c_[np.full(m,np.inf),np.minimum.accumulate(t,1)[:,:-1]])
 mask=np.zeros_like(ok);mask[I,order]=ok
 A=np.column_stack([np.where(b<=eta*j/32,w,np.inf).argmin(1) for j in range(33)])
 return L,U,s,z,inside,d,w,mask,A
