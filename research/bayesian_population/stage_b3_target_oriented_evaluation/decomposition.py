"""Post-fit read-only designated-state replay and label-invariant diagnostics."""
import math
import numpy as np
from .common import OUT,configuration,read,write,sha
from .study import load_fit
from .emissions import population,full_targets
from ..engines import generator
from ..stage_b2_posterior_tail_diagnosis.posterior import Sampler,parameters
from ..stage_b2_posterior_tail_diagnosis.study import identity_seed
from ..stage_b2_posterior_tail_diagnosis.functionals import linear_values

def decompose(spec,arrays=None,cfg=None):
 cfg=configuration() if cfg is None else cfg;path=OUT/'fits'/spec['id']/'decomposition.json'
 if path.exists():return read(path)
 arrays=load_fit(spec) if arrays is None else arrays;origin=spec.get('paired_id',spec['id']);truth=read(OUT/'datasets'/origin/'truth.json');remote=np.asarray(truth['labels'])==1;rows=[];margins=[]
 for c in range(4):
  sampler=Sampler(spec['data'],spec['domain'],cfg['master_seed']+identity_seed(spec['id']),c,fixed_labels=spec.get('oracle_labels'));seed=cfg['master_seed']+identity_seed(spec['id']+'emission')+c
  for i in range(0,arrays['raw'].shape[1],16):
   sampler.labels=arrays['labels'][c,i].astype(int);sampler.g=float(arrays['state'][c,i,0]);sampler.iteration=int(arrays['state'][c,i,2]);rng=generator(seed,sampler.iteration,801);n,t,v=sampler.atoms(rng);w,T,V,error=population(n,t,v,sampler.g,sampler.p,sampler.domain,generator(seed,sampler.iteration,802,0),cfg['numerical']);replay=full_targets(w,T,V,sampler.domain,spec['threshold'],spec['actions'],error)
   assert np.array_equal(replay,arrays['raw'][c,i,0])
   ids,n,means,k,a,b=parameters(sampler.z,sampler.labels,sampler.g,sampler.p);posterior_mean=(sampler.p.mean_precision*sampler.g+n*means)/k;K=len(n);linear=linear_values(T,V,spec['domain'],spec['threshold'],spec['actions'][0]);remotegroups=set(sampler.labels[remote]);isremote=np.array([j in remotegroups for j in ids]);countsbody=np.array([np.sum((sampler.labels==j)&~remote) for j in ids]);nr=int(remote.sum())
   co=float(np.mean([np.sum((sampler.labels==j)&~remote)/max(1,(~remote).sum()) for j in sampler.labels[remote]])) if nr else None
   singleton=float(np.mean([np.sum(sampler.labels==j)==1 for j in sampler.labels[remote]])) if nr else None
   weights=n[isremote]/max(1,n[isremote].sum());row=dict(chain=c,index=i,g=sampler.g,clusters=K,remote_observations=nr,remote_body_coclustering_fraction=co,remote_singleton_fraction=singleton,remote_group_expected_weight=float(n[isremote].sum()/(len(spec['data'])+1)) if nr else None,remote_group_realized_weight=float(w[:K][isremote].sum()) if nr else None,remote_group_conditional_model_location=float(weights@posterior_mean[isremote]) if nr else None,remote_group_observed_model_mean=float(weights@means[isremote]) if nr else None,remote_group_actual_location=float(weights@t[isremote]) if nr else None,remote_group_variance=float(weights@v[isremote]) if nr else None,remote_group_assigned_counts=float(n[isremote].sum()) if nr else None,occupied_tail_M2=float(w[:K]@linear[:K,4]),unoccupied_tail_M2=float(w[K:]@linear[K:,4]),remote_group_expected_tail_M2=float(n[isremote]@linear[:K,4][isremote]/(len(spec['data'])+1)) if nr else None,remote_group_realized_tail_M2=float(w[:K][isremote]@linear[:K,4][isremote]) if nr else None,remainder_second_bound=error['second_bound']);rows.append(row)
 for j,Ttrue in enumerate(truth['values']):
  raw=arrays['raw'][:,:,:,j,:];events={}
  for name,index,tolerance in [('M2',1,.1*max(1,abs(Ttrue['M2']))),('tail_mass',3,.005)]:
   grouped=(np.abs(raw[:,:,:,index]-Ttrue[name])<=tolerance).mean(axis=2);chainmeans=grouped.mean(axis=1);constant=np.unique(grouped).size<2;events[name]=dict(posterior_neighborhood_probability=float(grouped.mean()),four_chain_mean_SE=None if constant else float(chainmeans.std(ddof=1)/2),MC_precision='UNRESOLVED constant' if constant else 'Descriptive four-chain variation only',tolerance=tolerance,scope='Post-fit truth-neighborhood descriptive MC summary; not extra independent datasets or qualified calibration')
  margins.append(dict(action=j,neighborhoods=events))
 summaries={}
 for key in rows[0]:
  if key in ['chain','index']:continue
  values=[r[key] for r in rows if r[key] is not None];summaries[key]=dict(mean=float(np.mean(values)),quantiles=np.quantile(values,[.05,.5,.95]).tolist()) if values else dict(status='NOT APPLICABLE: no observed remote label')
 result=dict(status='PASS',replayed_designated_states=len(rows),stride=16,first_population_bitwise_replay=True,summary=summaries,truth_neighborhoods=margins,rows=rows,scope='Labels enter only post-fit scoring, or explicitly paired oracle information. Singleton conditional location retention=.8 only for singleton. Allocation associations are not causal; oracle supplies different information. Ordinary remainder retained, never renormalized.');write(path,result);return result
