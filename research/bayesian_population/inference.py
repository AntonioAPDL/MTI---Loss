"""Predictor boundary: receives data/support/config/seed; no population truth."""
from pathlib import Path
import numpy as np
from .engines import bb,direct_dp,dpm,Prior,configured_prior
from .functional import path
from .diagnostics import assess


def fit_population(data,support,config,seed,model='DPM'):
    if model=='BB':
        ds=bb(data,1000,seed);return dict(draws=ds,metadata={'model':model,'independent':True})
    if model=='DP':
        settings={k:v for k,v in config['dp'].items() if k not in ('base_real_sd','base_log_sd','refinement_factor')}
        settings['base_sd']=config['dp']['base_log_sd' if support=='positive' else 'base_real_sd']
        ds=direct_dp(data,1000,seed,domain=support,**settings)
        settings['absolute_moment_error']/=config['dp'].get('refinement_factor',100)
        fine=direct_dp(data,1000,seed,domain=support,**settings)
        return dict(draws=ds,refinement_draws=fine,metadata={'model':model,'independent':True,'refinement_factor':config['dp'].get('refinement_factor',100)})
    if model not in ('DPM','parametric'):raise ValueError('unknown model; no silent model fallback')
    c=config['mcmc']
    return dpm(data,draws=c['retained'],warmup=c['warmup'],chains=c['chains'],
               K=1 if model=='parametric' else c['K'],seed=seed,domain=support,
               prior=configured_prior(config,support))


def functional_prediction(fit,config,diagnostic_directory=None):
    rows=path(fit['draws'],config['etas'],config['content'],**config['solver'])
    numeric=all(r['status']!='unresolved_global_gap' and r['free_status']!='unresolved_global_gap' for r in rows)
    if fit['metadata']['model']=='DPM':
        if diagnostic_directory is None:raise ValueError('target diagnostic directory required')
        C,B=fit['weights'].shape[:2];E=len(config['etas'])
        array=np.array([[r[k] for k in ['L','U','width','price']] for r in rows]).reshape(C,B,E,4)
        primary=config['etas'].index(.1)
        values=np.concatenate([fit['trace'][...,:3],array[:,:,primary,:]],axis=2)
        gate=assess(values,['mu','sigma','cdf_data_median','L','U','W','price'],diagnostic_directory,
                    includes_functionals=True,rhat=config['mcmc']['rhat'],ess=config['mcmc']['ess'])
        gate['terminal_mass_max']=float(fit['weights'][...,-1].max())
        gate['terminal_mass_passed']=bool(gate['terminal_mass_max']<=config['mcmc']['terminal_mass_max'])
        gate['passed']=bool(gate['passed'] and gate['terminal_mass_passed'])
    else:
        gate=dict(passed=True,includes_functionals=True,scope='independent exact/controlled-truncation draws')
        if fit['metadata']['model']=='DP':
            if 'refinement_draws' not in fit:raise RuntimeError('DP functional refinement missing')
            fine=path(fit['refinement_draws'],config['etas'],config['content'],**config['solver'])
            err=max(max(abs(a[k]-b[k]) for k in ['L','U','width','price'])/d.sigma
                    for a,b,d in zip(rows,fine,[d for d in fit['draws'] for _ in config['etas']]))
            gate['truncation_refinement_max_scaled_change']=err
            gate['passed']=bool(err<=config['solver']['relative_gap'])
    gate['numerical_passed']=numeric;gate['passed']=bool(gate['passed'] and numeric)
    summaries=[]
    for eta in config['etas']:
        a=np.array([[r[k] for k in ['L','U','width','price']] for r in rows if r['eta']==eta])
        q=np.quantile(a,[.025,.5,.975],axis=0)
        summaries.append(dict(eta=eta,lower=q[0].tolist(),median=q[1].tolist(),upper=q[2].tolist(),
            binding_probability=float(np.mean([r['raw_price']>r['price_error_bound'] for r in rows if r['eta']==eta])),
            width_of_median_endpoints=float(q[1,1]-q[1,0])))
    return dict(rows=rows,summaries=summaries,quality=gate)


def save_fit(fit,directory):
    d=Path(directory);d.mkdir(parents=True,exist_ok=True)
    if 'weights' in fit:
        np.savez_compressed(d/'draws.npz',weights=fit['weights'],location=fit['location'],variance=fit['variance'],trace=fit['trace'])
    else:
        draws=fit['draws'];sizes=np.array([len(p.x) for p in draws])
        np.savez_compressed(d/'draws.npz',support=np.concatenate([p.x for p in draws]),
                            weights=np.concatenate([p.w for p in draws]),offsets=np.r_[0,sizes.cumsum()],
                            truncation=np.array([[p.metadata.get(k,0.) for k in
                                  ['residual_mass','first_moment_bound','second_moment_bound','moment_risk']]
                                  for p in draws]))


def operational_prediction(data,support,config,seed,model,directory):
    """Common observed menu with independent model/chain banks; never truth input."""
    from copy import deepcopy
    from .engines import generator
    from .decisions import common_decision,observed_menu,joint_probability
    dest=Path(directory);banks=[];gates=[];metadata=[];fits=[]
    for bank in [0,1]:
        bank_seed=int(generator(seed,bank,334).bit_generator.random_raw())
        fit=fit_population(data,support,config,bank_seed,model)
        save_fit(fit,dest/f'bank-{bank}')
        metadata.append(fit['metadata'])
        fits.append(fit)
        if model=='DPM':
            minimal=deepcopy(config);minimal['etas']=[.1]
            checked=functional_prediction(fit,minimal,dest/f'bank-{bank}'/'diagnostics')
            gates.append(checked['quality'])
            banks.append(fit['draws'])
        else:
            banks.append(fit['draws'][:config['decision']['iid_draws']])
    chains=config['mcmc']['chains'] if model=='DPM' else None
    if model=='DPM':
        menu=observed_menu(data,config['decision']['count'])
        q=joint_probability(banks[0],menu,chains=chains)
        ids={len(menu)-1}
        for threshold in [.99,.997]:
            eligible=np.flatnonzero(q['joint_lower']>=threshold)
            if len(eligible):ids.add(int(eligible[0]))
        pairs=menu[sorted(ids)]
        for bank,fit in enumerate(fits):
            values=[]
            for draw in banks[bank]:
                s=draw.closed_interval_stats(pairs[:,0],pairs[:,1]);p=s['mass'];d=s['standardized_displacement']
                values.append(np.r_[p,d,((p>=config['content'])&(abs(d)<=config['eta'])).astype(float)])
            array=np.asarray(values).reshape(chains,config['mcmc']['retained'],-1)
            names=[prefix+str(i) for prefix in ['mass','displacement','joint'] for i in sorted(ids)]
            gates.append(assess(array,names,dest/f'bank-{bank}'/'candidate-diagnostics',includes_functionals=True))
    quality=dict(passed=bool(gates and all(g['passed'] for g in gates)),includes_functionals=True)
    if (model=='DPM' and not quality['passed']
            and all(g.get('numerical_passed',True) for g in gates)
            and all(g.get('terminal_mass_passed',True) for g in gates)
            and config['mcmc']['retained']<config['mcmc']['maximum_retained']):
        extended=deepcopy(config)
        extended['mcmc']['retained']*=config['mcmc']['extension_multiplier']
        later=operational_prediction(data,support,extended,seed,model,
                   dest/f'extension-{extended["mcmc"]["retained"]}')
        later.setdefault('extension_history',[]).insert(0,
              dict(retained=config['mcmc']['retained'],bank_diagnostics=gates))
        return later
    action=common_decision(data,*banks,c=config['content'],eta=config['eta'],
                           count=config['decision']['count'],chains=chains,quality=quality)
    posterior_only=None if action['fallback'] else action['interval']
    return dict(action=action,posterior_only=posterior_only,bank_metadata=metadata,
                quality=quality if model=='DPM' else {'passed':True,'includes_functionals':True},
                bank_diagnostics=gates)
