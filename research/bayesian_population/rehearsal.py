"""Bounded signed-fixture replay with complete lineage; no study generator."""
import hashlib
import numpy as np
from .native import workdir
from .engines import generator
from .inference import fit_population,functional_prediction,save_fit
from .storage import write_json,seal,verify,source_hashes,canonical,sha


def run(config):
    root=workdir()/'engineering-rehearsal-release'
    if root.exists():
        verify(root)
        return root
    root.mkdir(parents=True)
    x=np.linspace(-1.,2.,21);np.save(root/'data.npy',x,allow_pickle=False)
    results=[]
    for index,model in enumerate(['BB','DP']):
        seed=int(generator(config['seeds']['engineering'],83,index).bit_generator.random_raw())
        fit=fit_population(x,'real',config,seed,model)
        dest=root/model;save_fit(fit,dest)
        if 'refinement_draws' in fit:
            save_fit({'draws':fit['refinement_draws']},dest/'refinement')
        pred=functional_prediction(fit,config)
        columns=['eta','L','U','width','price','raw_price','price_error_bound']
        np.savez_compressed(dest/'path.npz',columns=np.array(columns),
                            values=np.array([[r[k] for k in columns] for r in pred.pop('rows')]))
        write_json(dest/'prediction.json',pred)
        results.append(dict(model=model,seed=seed,posterior_draws=len(fit['draws']),
                            path_rows=1000*len(config['etas']),quality=pred['quality']))
    write_json(root/'results.json',results)
    seal(root,dict(schema='mti-bp-engineering/1',scope='deterministic fixture; no development or confirmation',
                   data_sha256=sha(root/'data.npy'),source_hashes=source_hashes(),
                   config_sha256=hashlib.sha256(canonical(config)).hexdigest()))
    verify(root)
    return root
