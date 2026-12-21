"""Run from a built disposable run16 copy. Arguments: archived fits directory, fresh output directory."""
import hashlib, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta
sys.path.insert(0, str(Path.cwd()))
from design import generate, schedule
from scoring import scores

fits, out = map(Path, sys.argv[1:])
out.mkdir()
ledger = pd.read_csv('fits/ledger.csv')
ref = pd.read_csv('out/protection.csv').set_index(['law','method'])
rows = []
i,j = np.triu_indices(500,466)
assert len(i)==595
# tolerance 3.0.0 two.sided: two adjacent asymmetric pairs, two interpolations each.
g = beta.sf(.9, [462,461], [39,40])
t = (g[0]-.95)/(g[0]-g[1])
for cell, spec in schedule.query("experiment=='protection'").iterrows():
    law = spec.population
    parts = []
    for r in ledger[ledger.cell==cell].itertuples():
        f = fits/f'{cell:03}_{r.start:05}.npz'
        assert hashlib.sha256(f.read_bytes()).hexdigest()==r.sha
        with np.load(f) as z:
            meta, pred = z['meta'],z['pred']
        batch = [generate(cell,int(a),spec.entropy) for a in meta[:,0]]
        x = np.stack([b[0] for b in batch])
        np.testing.assert_allclose(meta[:,1],[b[1] for b in batch],rtol=2e-15,atol=0)
        assert np.array_equal(meta[:,2],[b[2] for b in batch])
        assert np.array_equal(meta[:,4],[b[3] >> 32 for b in batch]) and np.array_equal(meta[:,5],[b[3] % 2**32 for b in batch])
        for key, ranks in [(1,[1,498]),(2,[0,499]),(3,[16,483]),(4,[18,481])]:
            v = pred[pred[:,1]==key]
            assert np.array_equal(v[:,0],meta[:,0])
            np.testing.assert_allclose(v[:,2:4],x[:,ranks],rtol=2e-13,atol=0)
        parts.append(x/meta[:,1,None])
    x = np.vstack(parts)
    assert x.shape==(12000,500)
    n = np.arange(len(x))
    short = (x[:,466:]-x[:,:34]).argmin(1)
    # Independent sweep by retained count, using omitted centered tail sums.
    right = x[:,::-1]
    tails = [np.column_stack([np.zeros(len(x)),(a[:,:33]-x.mean(1)[:,None]).cumsum(1)]) for a in (x,right)]
    best = np.full(len(x),np.inf)
    lo,hi = np.zeros((2,len(x)),int)
    for omit in range(34):
        l = np.arange(omit+1)
        u = 499-omit+l
        ok = abs(tails[0][:,l]+tails[1][:,omit-l]) <= (.1*x.std(1)*(500-omit))[:,None]
        w = np.where(ok,x[:,u]-x[:,l],np.inf)
        a = w.argmin(1)
        take = w[n,a]<best
        lo[take],hi[take],best[take] = a[take],u[a[take]],w[n,a][take]
        if omit==33: assert np.array_equal(short,(x[:,u]-x[:,l]).argmin(1))
    for b in range(0,len(x),300):
        y = x[b:b+300]
        sums = np.column_stack([np.zeros(len(y)),y.cumsum(1)])
        feasible = abs((sums[:,j+1]-sums[:,i])/(j-i+1)-y.mean(1)[:,None])<=.1*y.std(1)[:,None]
        a = np.where(feasible,y[:,j]-y[:,i],np.inf).argmin(1)
        assert np.array_equal(i[a],lo[b:b+300]) and np.array_equal(j[a],hi[b:b+300])
    L,U = x[:,18:20],x[:,480:482]
    low = np.column_stack([(1-t)*L+t*x[:,19:21],L])
    high = np.column_stack([U,(1-t)*U+t*x[:,479:481]])
    idx = (high-low).argmax(1)
    ym = np.c_[low[n,idx],high[n,idx]]
    np.savetxt(out/(law+'.txt'),np.c_[x[:8],ym[:8]])
    candidates = dict(Shortest=np.c_[x[n,short],x[n,short+466]], Empirical=np.c_[x[n,lo],x[n,hi]],
                      YM=ym,Ref463=x[:,[18,481]],Range=x[:,[0,499]],Central=x[:,[16,483]])
    for name, endpoints in candidates.items():
        z = scores(law,endpoints)
        assert np.min(abs(z[:,1]-.9))>1e-10 and np.min(abs(abs(z[:,2])-.1))>1e-10
        row = z[:,[3,4,5,0]].mean(0)
        if name in ['Ref463','Range','Central']:
            np.testing.assert_allclose(row,ref.loc[(law,name),['content','balance','J','W']],rtol=0,atol=1e-11)
        rows.append([law,name,*row])
    print(law,flush=True)
pd.DataFrame(rows,columns=['law','method','content','balance','J','W']).to_csv(out/'comparison.csv',index=False)
