"""Complete saved normal-bank target/q diagnostics; no sampler invocation."""
import json
import numpy as np
from .resources import directory,config
from .runner import banks,draw
from .proofs import assess_targets
from ..diagnostics import assess
from ..decisions import observed_menu,joint_probability
from ..storage import write_json


def run(label="targets-audit",law="normal"):
    out=directory()/label;out.mkdir();c=config()
    _,_,domain,z,digest=next(b for b in banks() if b[0]==law and b[1]==500)
    values=np.load(directory()/(f'fullpaths-v2/{law}-500-all-targets.npz' if label.endswith('v2') or law=='heavy' else f'fullpaths/{law}-500-all-targets.npz'))['values'];tr=z['trace'][...,:3].reshape(4000,3)
    names=['mu','sigma','CDF_data_median'];arrays=[tr]
    for j,eta in enumerate(c['etas']):
        arrays.extend([values[:,j,:5],(values[:,j,3]/tr[:,1])[:,None]])
        names += [f'{k}_eta{eta}' for k in ['L','U','W','delta','Price','tilt']]
    arrays.append(values[:,0,[9,10,11,12,8]])
    # index 9 is the quantile-width enclosure, not an unconstrained endpoint.
    names += ['quantile_width_enclosure_eta0','L_unconstrained','U_unconstrained','delta_unconstrained','W_unconstrained']
    quality=assess_targets(np.concatenate(arrays,axis=1).reshape(4,1000,-1),names,out/'functional',includes_functionals=True)
    menu=observed_menu(z['data']);ids=[0,len(menu)//2,len(menu)-1];pairs=menu[ids];ds=[draw(z,i,domain) for i in range(4000)]
    q=joint_probability(ds,pairs,chains=4);qa=[]
    for d in ds:
        s=d.closed_interval_stats(pairs[:,0],pairs[:,1]);qa.append(np.r_[s['mass'],s['displacement'],((s['mass']>=.9)&(abs(s['displacement'])<=.1*d.sigma)).astype(float)])
    qnames=[p+str(i) for p in ['mass_','delta_','joint_'] for i in ids]
    qgate=assess(np.asarray(qa).reshape(4,1000,-1),qnames,out/'fixed-actions')
    write_json(out/'results.json',dict(source_fit_sha256=digest,draws=4000,chains=4,quality=quality,fixed_action_quality=qgate,q=q['joint_lower'].tolist(),MCSE=q['mcse'].tolist(),actions=pairs.tolist(),qualified=False,scientific_R=0,
            scope='corrected numerical bank only; all posterior qualification remains explicit and false'))
