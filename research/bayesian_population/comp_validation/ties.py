"""Independent adjudication of endpoint changes versus objective changes."""
import json
import numpy as np
from fractions import Fraction as R
from ..native import workdir
from ..functional import path as legacy
from ..storage import write_json
from .resources import directory,config,inputs
from .dp_diagnostic import restore
from .weighted import ExactSweep,pair_oracle


def run():
    w=inputs();out=directory()/'ties';out.mkdir();base=w/'engineering-rehearsal-release';etas=config()['etas'];records=[]
    for model in ['BB','DP']:
        bank=dict(np.load(base/model/'draws.npz'));saved=np.load(base/model/'path.npz');columns=saved['columns'].tolist();old=saved['values'].reshape(1000,12,-1)
        maxima={key:0. for key in ['L','U','width','price']};worst=[]
        for j in range(1000):
            d=restore(bank,j,model);sweep=ExactSweep(d,.9);new=sweep.path(etas+[np.inf])
            for i,r in enumerate(new[:12]):
                delta={key:abs(r[key]-old[j,i,columns.index(key)])/d.sigma for key in maxima}
                for k,v in delta.items():maxima[k]=max(maxima[k],v)
                if max(delta['L'],delta['U'])>1e-6:
                    L,U=old[j,i,columns.index('L')],old[j,i,columns.index('U')];ii,jj=np.searchsorted(d.x,[L,U])
                    allowance=R(float(etas[i]))**2*sweep.var
                    candidates=[]
                    for row in sweep.candidates:
                        width,lo,hi,a,b,da,db,opened=row
                        if (lo,hi)!=(ii,jj):continue
                        if not opened or da==db:ok=da*da<=allowance
                        elif da<0<db:ok=True
                        elif da>=0:ok=da*da<allowance
                        else:ok=db*db<allowance
                        if ok:candidates.append(row)
                    worst.append(dict(draw_id=j,eta=etas[i],old_support=[int(ii),int(jj)],new_support=r['support_ids'],scaled_errors=delta,
                                      old_support_exactly_feasible=bool(candidates),old_width_minus_exact=float(U-L-r['width']),
                                      exact_tied_supports=r['tied_support_ids']))
        write_json(out/f'{model}-endpoint-changes.json',worst)
        records.append(dict(model=model,draws=1000,finite_rows=12000,max_scaled_errors=maxima,endpoint_changed_rows=len(worst),
                            changed_feasible_rows=sum(v['old_support_exactly_feasible'] for v in worst),
                            objective_within_1e12=all(v['scaled_errors']['width']<=1e-12 and v['scaled_errors']['price']<=1e-12 for v in worst)))
        if worst:
            j=worst[0]['draw_id'];d=restore(bank,j,model)
            oracle=pair_oracle(d,.9,worst[0]['eta']);exact=ExactSweep(d,.9).path([worst[0]['eta'],np.inf])[0]['width']
            records[-1]['independent_pair_oracle_error']=abs(oracle-exact)
            replay=legacy([d],etas);records[-1]['legacy_replay_max_error']=max(abs(r[k]-old[j,i,columns.index(k)]) for i,r in enumerate(replay) for k in ['L','U','width','price'])
    # Recompute the old paired DP refinement on exactly archived fixed laws.
    a=dict(np.load(base/'DP/draws.npz'));b=dict(np.load(base/'DP/refinement/draws.npz'));changes=[]
    for j in range(1000):
        da,db=restore(a,j),restore(b,j);ra,rb=legacy([da],etas),legacy([db],etas)
        delta={k:max(abs(x[k]-y[k]) for x,y in zip(ra,rb))/da.sigma for k in ['L','U','width','price']}
        changes.append(dict(draw_id=j,**delta))
    write_json(out/'legacy-refinement.json',changes)
    write_json(out/'summary.json',dict(fixed_law=records,old_paired_max={k:max(r[k] for r in changes) for k in ['L','U','width','price']},
               interpretation='Endpoint selection and width/price errors separated; archive remains unchanged.'))
    print(json.dumps(records,indent=2),flush=True)
