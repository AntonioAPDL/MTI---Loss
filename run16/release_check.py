"""Independent release checks on all saved primary rows, including repeated policy actions."""
from aggregate import *
from scipy.stats import t as student
from scipy.special import kl_div
from scipy.stats import binom
from scipy.special import xlogy
import hashlib
for line in Path('frozen.sha').read_text().splitlines():
 h,f=line.split()
 assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
L=pd.read_csv('fits/ledger.csv')
assert len(L)==2280 and L.errors.sum()==0 and L.N.sum()==228000
pr=pd.read_csv('out/protection.csv'); gr=pd.read_csv('out/groups.csv'); cr=pd.read_csv('out/contrasts.csv')
fc=pd.read_csv('out/function.csv');uc=pd.read_csv('out/coverage.csv')
assert not pr.duplicated(['law','method']).any() and not fc.duplicated(['law','n','eta','method']).any()
assert not uc.duplicated(['law','n','eta','key']).any()
assert len(pr)==135 and len(uc)==1062 and len(fc)==2016 and (pr.available==1).all()
for cell,law in schedule.population.items():
 v,m=get(cell,True);n=len(m)
 assert np.array_equal(m[:,0],np.arange(n))
 if cell>=100:
  q=v[:,1:].reshape(n,12,-1);assert q.shape[2]==len(fcols)
  np.testing.assert_array_equal(q[:,:,0],np.tile(eta,(n,1)))
  for method in acts:
   ix=fcols.index(method+'L'); mask=np.isfinite(q[:,:,ix]);assert np.array_equal(mask,np.isfinite(q[:,:,ix+1]))
   assert np.all(q[:,:,ix][mask]<=q[:,:,ix+1][mask])
   h=fc[(fc.law==law)&(fc.method==method)&(fc.n==schedule.loc[cell,'n'])].sort_values('eta')
   np.testing.assert_allclose(mask.mean(0),h.available)
  for key in ('L','U','W','Price'):
   a,b,c=[q[:,:,fcols.index(tag+key)]/m[:,1,None] for tag in ('lo','med','hi')]
   assert (a<=b).all() and (b<=c).all()
   h=uc[(uc.law==law)&(uc.key==key)&(uc.n==schedule.loc[cell,'n'])].sort_values('eta')
   ix=np.isin(eta,h.eta);t=h.truth.values;s=pop(law,.1)[4]
   np.testing.assert_allclose(((a[:,ix]-1e-12*s<=t)&(t<=c[:,ix]+1e-12*s)).mean(0),h.coverage)
   np.testing.assert_allclose(np.abs(b[:,ix]-t).mean(0)/s,h.mae,atol=1e-12)
  continue
 data=np.load('out/pairs_'+law+'.npz')
 for i,k in enumerate(methods):
  z=v[v[:,1]==i];id=z[:,0].astype(int)
  assert len(z)==n if i!=0 else n<=len(z)<=2*n
  np.testing.assert_allclose(np.bincount(id,weights=z[:,4]),1,atol=1e-10,rtol=0)
  table=pr[(pr.law==law)&(pr.method==k)].iloc[0]
  r=pd.DataFrame(z[:,1:],columns=pcols);r["method"]=id # each single-method frame groups by dataset
  y=scoreP(law,r,m[id,1,None]);assert not y.flag.any()
  g=y[['W','content','d','contentOK','meanOK','J']].multiply(y.weight,axis=0).groupby(id).sum()
  np.testing.assert_allclose(g.mean(),table[['W','mass','shift','content','balance','J']].values.astype(float),atol=1e-11)
  if k in primary:
   np.testing.assert_allclose(g.values,data[k][:,:6],atol=1e-12)
   x=table.J;p=table.lower
   if x==0:assert p==0
   else:
    np.testing.assert_allclose(n*(xlogy(x,x/p)+xlogy(1-x,(1-x)/(1-p))),np.log(3000),atol=1e-6)
  for t in gr[(gr.law==law)&(gr.method==k)].itertuples():
   u=m[:,2 if t.countSource=='latent' else 3]
   take={'0-2':u<3,'3-4':(u>=3)&(u<5),'5+':u>=5}[t.group]
   assert take.sum()==t.N
   np.testing.assert_allclose(g.loc[take,['W','J']].mean(),[t.W,t.J],equal_nan=True)
 d=data['Strict']-data['Dense'];r=cr[cr.law==law].iloc[0]
 np.testing.assert_allclose([d[:,0].mean(),d[:,5].mean(),d[:,0].std(ddof=1)/np.sqrt(n),d[:,5].std(ddof=1)/np.sqrt(n)],[r.dW,r.dJ,r.seW,r.seJ],atol=1e-12)
 np.testing.assert_allclose(r.upper,student.isf(.025/15,n-1)*r.seW+r.dW)
 assert r.passBoth==bool(r.upper<0 and pr[(pr.law==law)&pr.method.isin(['Dense','Strict'])].lower.min()>=.95)
print('Verified hashes, all 39 cells, 135 protection rows, 75 KL inversions, 486 subgroup rows, 15 contrasts, 2016 availabilities and 1062 posterior coverage/MAE summaries')
