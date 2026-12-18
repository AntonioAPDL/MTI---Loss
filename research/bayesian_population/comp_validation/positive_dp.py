"""Predeclared small positive-domain coupled truncation engineering bank."""
import numpy as np
from ..engines import direct_dp,generator
from ..inference import save_fit
from ..storage import write_json,seal
from .resources import directory,config
from .weighted import ExactSweep


def run():
    c=config();out=directory()/'positive-dp';out.mkdir();x=np.exp(np.linspace(-1,1,21))
    seed=int(generator(c['engineering_seed'],6,2).bit_generator.random_raw())
    a=direct_dp(x,64,seed,domain='positive');b=direct_dp(x,64,seed,domain='positive',absolute_moment_error=1e-10)
    save_fit({'draws':a},out/'coarse');save_fit({'draws':b},out/'fine');np.save(out/'data.npy',x,allow_pickle=False)
    rows=[]
    for j,(aa,bb) in enumerate(zip(a,b)):
        ra=ExactSweep(aa,.9).path(c['etas']+[np.inf]);rb=ExactSweep(bb,.9).path(c['etas']+[np.inf])
        rows.append(dict(draw=j,max_scaled=max(abs(r[k]-s[k]) for r,s in zip(ra,rb) for k in ['L','U','width','price'])/aa.sigma))
    write_json(out/'rows.json',rows)
    seal(out,dict(seed=seed,draws=64,max_scaled=max(r['max_scaled'] for r in rows),passed=max(r['max_scaled'] for r in rows)<=1e-6,scope='positive engineering fixture; no scientific study'))


def coupling_replay():
    from ..native import workdir
    from ..storage import sha
    from .resources import inputs
    import json
    base=inputs()/'engineering-rehearsal-release';out=directory()/'coupling';out.mkdir()
    data=np.load(base/'data.npy');records=json.loads((base/'results.json').read_text());seed=next(r['seed'] for r in records if r['model']=='DP');rows=[]
    for name,tolerance in [('coarse',1e-8),('fine',1e-10)]:
        path=base/'DP'/('draws.npz' if name=='coarse' else 'refinement/draws.npz');bank=dict(np.load(path))
        replay=direct_dp(data,1000,seed,domain='real',absolute_moment_error=tolerance)
        support_ok=weight_ok=True
        for j,d in enumerate(replay):
            a,b=bank['offsets'][j:j+2]
            support_ok &= np.array_equal(d.x,bank['support'][a:b]);weight_ok &= np.array_equal(d.w,bank['weights'][a:b])
        rows.append(dict(bank=name,draws=1000,seed=seed,support_bitwise_equal=bool(support_ok),weights_bitwise_equal=bool(weight_ok),source_sha256=sha(path)))
    # Direct stream reconstruction verifies top weights and ordered atom prefix.
    from scipy.stats import norm
    prefix=[];base_distribution=norm(scale=2);eabs=base_distribution.expect(lambda x:abs(x));e2=4.
    for j in [0,419,999]:
        sequences=[];tops=[]
        for tolerance in [1e-8,1e-10]:
            g=generator(seed,j);top=g.dirichlet(np.r_[1.,np.ones(len(data))]);r=top[0];atoms=[];tops.append(top)
            while r>1e-12 or 2*r*eabs/1e-8>tolerance or 2*r*e2/1e-8>tolerance:
                v=g.beta(1.,1.);atoms.append(float(base_distribution.ppf(g.random())));r*=1-v
            sequences.append(atoms)
        prefix.append(dict(draw=j,top_weights_identical=bool(np.array_equal(*tops)),ordered_prefix_identical=sequences[0]==sequences[1][:len(sequences[0])],coarse_atoms=len(sequences[0]),fine_atoms=len(sequences[1])))
    write_json(out/'results.json',dict(banks=rows,ordered_prefix=prefix,passed=all(r['support_bitwise_equal'] and r['weights_bitwise_equal'] for r in rows) and all(r['top_weights_identical'] and r['ordered_prefix_identical'] for r in prefix)))
