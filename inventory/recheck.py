from pathlib import Path
import numpy as np,pandas as pd,hashlib,urllib.request
here=Path(__file__).resolve().parent
old=pd.read_csv(here/'grain_sensitivity.csv')
rows=[]
for line in (here/'log').read_text().splitlines():
 parts=line.split()
 if len(parts)!=2:continue
 lot,digest=parts
 file=here/(lot+'.csv')
 if not file.exists():urllib.request.urlretrieve('https://sand-atlas.scigem.com/assets/sands/'+file.name,file)
 assert hashlib.sha256(file.read_bytes()).hexdigest()==digest
 t=pd.read_csv(file)
 v=t.iloc[:,1].values.astype(np.longdouble);x=t.iloc[:,2].values.astype(np.longdouble)
 assert (v>0).all() and np.allclose((6*v/np.pi)**(1/3),x)
 z,i=np.unique(x,return_inverse=True)
 for measure in ['volume','number']:
  wt=v if measure=='volume' else np.ones_like(v)
  W=np.zeros_like(z);np.add.at(W,i,wt/wt.sum())
  C=np.r_[0,W.cumsum()];H=np.r_[0,(W*z).cumsum()]
  mu=H[-1];eps=[1,5,10,25,50,2000]
  best={e:(np.inf,) for e in eps};N=0
  for j in range(len(z)):
   if C[-1]-C[j]<.8-1e-13:break
   ids=np.flatnonzero(C[j+1:]-C[j]>=.8-1e-13)+j
   D=abs((H[ids+1]-H[j])/(C[ids+1]-C[j])-mu);N+=len(D)
   for e in eps:
    f=np.flatnonzero(D<=e+1e-10)
    if len(f):
     k=ids[f[0]];best[e]=min(best[e],(z[k]-z[j],z[j],z[k]))
  for e,(w,a,b) in best.items():
   keep=(x>=a)&(x<=b)
   def disp(weight):return (x[keep]@weight[keep])/weight[keep].sum()-(x@weight)/weight.sum()
   res=[a,b,w,keep.mean(),v[keep].sum()/v.sum(),disp(v)]
   ref=old[(old.lot==lot)&(old['by']==measure)&(old.c==.8)&(old.eps==e)]
   np.testing.assert_allclose(res,ref[['L','U','width','count_share','vol_share','Dvol']].iloc[0].values,atol=1e-8,rtol=1e-11)
   rows.append([lot,measure,e,*res,disp(np.ones_like(v)),N])
  print(lot,len(x),len(z),measure,N)
d=pd.DataFrame(rows,columns='lot measure allowance lower upper width fraction volume Dvolume Dcount spans'.split())
d.to_csv(here/'results.csv',index=False)
print(d[d.allowance.isin([5,10,2000])].round(4).to_string(index=False))
