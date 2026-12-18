"""Post-fit arithmetic explanation on saved failures; never fits or repairs data."""
import json,time
import mpmath as mp
import numpy as np
from scipy.special import gammainc,gammaincc
from .worker import OUT
from .controller import charge
from ..storage import write_json,sha


def run(label='allocation-failure-audit'):
    start=time.process_time();rows=[]
    for f in sorted((OUT/'scientific/cases').glob('*/prediction/DPM/search/chain0/chunk-*.working/failure.json')):
        r=json.loads(f.read_text())
        if r['iteration']!=0 or len(set(r['state']['labels']))!=1:continue
        chain=f.parent.parent;identity=json.loads((chain/'identity.json').read_text());p=identity['prior'];x=np.load(chain.parents[2]/'data.npy')
        y=(x-p['offset'])/p['anchor']
        if identity['domain']=='positive':y=np.log(y)
        n=len(y);g=r['state']['g'];mean=float(np.mean(y));ss=float(np.dot(y-mean,y-mean));a=p['variance_shape']+n/2;b=p['variance_scale']+ss/2+p['mean_precision']*n*(mean-g)**2/(2*(p['mean_precision']+n));lo=b/p['variance_max'];hi=b/p['variance_min']
        z=float(gammainc(a,hi)-gammainc(a,lo) if gammainc(a,lo)<.5 else gammaincc(a,lo)-gammaincc(a,hi))
        with mp.workdps(110):
            q=mp.gammainc(a,lo,mp.inf,regularized=True)-mp.gammainc(a,hi,mp.inf,regularized=True);logq=float(mp.log(q)) if q>0 else None
        rows.append(dict(case=chain.parents[3].name,failure_sha256=sha(f),iteration=0,n=n,domain=identity['domain'],sample_SD=float(np.std(x,ddof=1)),shape=a,scale=b,variance_min=p['variance_min'],variance_max=p['variance_max'],float_restricted_IG_mass=z,independent_110_digit_log_mass=logq,underflow_demonstrated=bool(z==0 and logq is not None),error=r['error'],scope='all-in-one initial cluster marginal, required in first allocation update; no posterior probability or model inadequacy conclusion'))
    rec=dict(scope='diagnosis of saved initial allocation failures only; no sampler, prior, seeds, gates or scientific results changed',rows=rows,CPU_seconds=time.process_time()-start)
    write_json(OUT/(label+'.json'),rec);charge(dict(key=label,exit_code=0,CPU_seconds=rec['CPU_seconds']+1));print(json.dumps(rec,indent=2))


if __name__=='__main__':
    import sys
    run(sys.argv[1] if len(sys.argv)>1 else 'allocation-failure-audit')
