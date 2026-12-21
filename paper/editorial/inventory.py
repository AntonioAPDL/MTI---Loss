"""Verify all bands and write the whole-grain table from the two original CSV files."""
from pathlib import Path
import sys, hashlib
import numpy as np
import pandas as pd
base = Path(__file__).resolve().parent.parent/'inventory'
old = pd.read_csv(base/'results.csv')
rows = []
for line in (base/'log').read_text().splitlines():
    if len(line.split())!=2:
        continue
    lot, digest = line.split()
    f = Path(sys.argv[1])/(lot+'.csv')
    assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
    v,x = pd.read_csv(f).iloc[:,1:3].to_numpy(dtype=np.longdouble).T
    z,k = np.unique(x,return_inverse=True)
    for measure,wt in [('number',np.ones_like(x)),('volume',v)]:
        mass = np.zeros_like(z)
        np.add.at(mass,k,wt)
        c = mass.cumsum()/mass.sum()
        m = (mass*z).cumsum()/mass.sum()
        bounds = z[np.searchsorted(c,[.1,.9])]
        ix = x.argsort()
        for q,a in zip([.1,.9],bounds):
            assert x[ix][wt[ix].cumsum()>=q*wt.sum()][0]==a
        for name,e in [('Central',None),('Shortest',2000),('Constrained',10)]:
            if e:
                # For fixed right endpoint, removing smaller grains raises the mean.
                starts = np.searchsorted(c,c-.8+1e-14,side='right')
                low = np.r_[0,c][starts]
                while True:
                    d = m-np.r_[0,m][starts]-(m[-1]+e)*(c-low)
                    bad = (d>1e-12)&(starts>0)
                    if not bad.any():break
                    starts[bad]-=1
                    low = np.r_[0,c][starts]
                ok = (c-low>=.8-1e-14)&(m-np.r_[0,m][starts]>=(m[-1]-e)*(c-low)-1e-12)
                j = np.argmin(np.where(ok,z-z[starts],np.inf))
                a,b = z[starts[j]],z[j]
                ref = old.query('lot==@lot and measure==@measure and allowance==@e').iloc[0]
                np.testing.assert_allclose([a,b],[ref.lower,ref.upper],atol=1e-9,rtol=0)
            else:
                a,b = bounds
            mask = (x>=a)&(x<=b)
            delta = np.average(x[mask],weights=wt[mask])-np.average(x,weights=wt)
            assert wt[mask].sum()/wt.sum()>=.8
            if name=='Shortest': free = delta,b-a
            if e==10: print(lot,measure,100*(1-abs(delta/free[0])),100*((b-a)/free[1]-1))
            label = lot.split('-')[0].title()+' / '+measure if not e else ''
            rows.append(f'{label} & {name} & {a:.2f} & {b:.2f} & {100*mask.mean():.3f} & {100*v[mask].sum()/v.sum():.3f} & {delta:+.2f} & {b-a:.2f}'+r'\\')
assert len(rows)==12
Path(sys.argv[2]).write_text('\n'.join(rows)+'\n')
