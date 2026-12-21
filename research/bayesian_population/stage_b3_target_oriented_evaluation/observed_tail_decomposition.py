"""Requested post-fit observed-threshold groups, same frozen replay implementation."""
import math,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
import numpy as np
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import configuration,read,write,sha,accounting
from research.bayesian_population.stage_b3_target_oriented_evaluation.study import load_fit
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import population,full_targets
from research.bayesian_population.engines import generator
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.posterior import Sampler,parameters
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.study import identity_seed
from research.bayesian_population.stage_b2_posterior_tail_diagnosis.functionals import linear_values
def decompose(spec,arrays=None,cfg=None):
 cfg=configuration() if cfg is None else cfg;path=OUT/'fits'/spec['id']/'beyond-threshold-decomposition.json'
 if path.exists():return read(path)
 arrays=load_fit(spec) if arrays is None else arrays;origin=spec.get('paired_id',spec['id']);truth=read(OUT/'datasets'/origin/'truth.json');beyond_threshold=np.asarray(spec['data'])>spec['threshold'];rows=[];margins=[]
 for c in range(4):
  sampler=Sampler(spec['data'],spec['domain'],cfg['master_seed']+identity_seed(spec['id']),c,fixed_labels=spec.get('oracle_labels'));seed=cfg['master_seed']+identity_seed(spec['id']+'emission')+c
  for i in range(0,arrays['raw'].shape[1],16):
   sampler.labels=arrays['labels'][c,i].astype(int);sampler.g=float(arrays['state'][c,i,0]);sampler.iteration=int(arrays['state'][c,i,2]);rng=generator(seed,sampler.iteration,801);n,t,v=sampler.atoms(rng);w,T,V,error=population(n,t,v,sampler.g,sampler.p,sampler.domain,generator(seed,sampler.iteration,802,0),cfg['numerical']);replay=full_targets(w,T,V,sampler.domain,spec['threshold'],spec['actions'],error)
   assert np.array_equal(replay,arrays['raw'][c,i,0])
   ids,n,means,k,a,b=parameters(sampler.z,sampler.labels,sampler.g,sampler.p);posterior_mean=(sampler.p.mean_precision*sampler.g+n*means)/k;K=len(n);linear=linear_values(T,V,spec['domain'],spec['threshold'],spec['actions'][0]);beyond_thresholdgroups=set(sampler.labels[beyond_threshold]);isbeyond_threshold=np.array([j in beyond_thresholdgroups for j in ids]);countsbody=np.array([np.sum((sampler.labels==j)&~beyond_threshold) for j in ids]);nr=int(beyond_threshold.sum())
   co=float(np.mean([np.sum((sampler.labels==j)&~beyond_threshold)/max(1,(~beyond_threshold).sum()) for j in sampler.labels[beyond_threshold]])) if nr else None
   singleton=float(np.mean([np.sum(sampler.labels==j)==1 for j in sampler.labels[beyond_threshold]])) if nr else None
   weights=n[isbeyond_threshold]/max(1,n[isbeyond_threshold].sum());row=dict(chain=c,index=i,g=sampler.g,clusters=K,beyond_threshold_observations=nr,beyond_threshold_body_coclustering_fraction=co,beyond_threshold_singleton_fraction=singleton,beyond_threshold_group_expected_weight=float(n[isbeyond_threshold].sum()/(len(spec['data'])+1)) if nr else None,beyond_threshold_group_realized_weight=float(w[:K][isbeyond_threshold].sum()) if nr else None,beyond_threshold_group_conditional_model_location=float(weights@posterior_mean[isbeyond_threshold]) if nr else None,beyond_threshold_group_observed_model_mean=float(weights@means[isbeyond_threshold]) if nr else None,beyond_threshold_group_actual_location=float(weights@t[isbeyond_threshold]) if nr else None,beyond_threshold_group_variance=float(weights@v[isbeyond_threshold]) if nr else None,beyond_threshold_group_assigned_counts=float(n[isbeyond_threshold].sum()) if nr else None,occupied_tail_M2=float(w[:K]@linear[:K,4]),unoccupied_tail_M2=float(w[K:]@linear[K:,4]),beyond_threshold_group_expected_tail_M2=float(n[isbeyond_threshold]@linear[:K,4][isbeyond_threshold]/(len(spec['data'])+1)) if nr else None,beyond_threshold_group_realized_tail_M2=float(w[:K][isbeyond_threshold]@linear[:K,4][isbeyond_threshold]) if nr else None,remainder_second_bound=error['second_bound']);rows.append(row)
 for j,Ttrue in enumerate(truth['values']):
  raw=arrays['raw'][:,:,:,j,:];events={}
  for name,index,tolerance in [('M2',1,.1*max(1,abs(Ttrue['M2']))),('tail_mass',3,.005)]:
   grouped=(np.abs(raw[:,:,:,index]-Ttrue[name])<=tolerance).mean(axis=2);chainmeans=grouped.mean(axis=1);constant=np.unique(grouped).size<2;events[name]=dict(posterior_neighborhood_probability=float(grouped.mean()),four_chain_mean_SE=None if constant else float(chainmeans.std(ddof=1)/2),MC_precision='UNRESOLVED constant' if constant else 'Descriptive four-chain variation only',tolerance=tolerance,scope='Post-fit truth-neighborhood descriptive MC summary; not extra independent datasets or qualified calibration')
  margins.append(dict(action=j,neighborhoods=events))
 summaries={}
 for key in rows[0]:
  if key in ['chain','index']:continue
  values=[r[key] for r in rows if r[key] is not None];summaries[key]=dict(mean=float(np.mean(values)),quantiles=np.quantile(values,[.05,.5,.95]).tolist()) if values else dict(status='NOT APPLICABLE: no observed beyond_threshold label')
 result=dict(status='PASS',replayed_designated_states=len(rows),stride=16,first_population_bitwise_replay=True,summary=summaries,truth_neighborhoods=margins,rows=rows,scope='Observed physical-threshold membership is post-fit scoring; distinct from latent remote component membership. Singleton conditional location retention=.8 only for singleton. Allocation associations are not causal; oracle supplies different information. Ordinary remainder retained, never renormalized.');write(path,result);return result

if __name__=='__main__':
 assert (OUT/'EXECUTION_COMPLETE.json').exists()
 with accounting('B3-observed-threshold-versus-remote-decomposition-replay'):
  records=[];sums=0
  for p in sorted((OUT/'fits').glob('B3-M-*/identity.json')):
   if '-sensitivity' in p.parent.name or not p.with_name('result.json').exists():continue
   spec=read(p)['spec'];arrays=load_fit(spec);original=read(p.with_name('decomposition.json'));augmented=decompose(spec,arrays);assert augmented['first_population_bitwise_replay']
   for row in original['rows']:
    expected=arrays['raw'][row['chain'],row['index'],0,0,5];np.testing.assert_allclose(row['occupied_tail_M2']+row['unoccupied_tail_M2'],expected,rtol=2e-12,atol=2e-12);sums+=1
   records.append(dict(id=spec['id'],observed_beyond_threshold=int(np.sum(np.asarray(spec['data'])>spec['threshold'])),observed_remote_labels=int(np.sum(np.asarray(read(OUT/'datasets'/spec.get('paired_id',spec['id'])/'truth.json')['labels'])==1)),summary=augmented['summary'],path=str(p.with_name('beyond-threshold-decomposition.json')),SHA256=sha(p.with_name('beyond-threshold-decomposition.json')),scope='Observed threshold and component membership are different classifications; no causal claim or extra independent population.'))
  write('OBSERVED_TAIL_DECOMPOSITION.json',dict(status='PASS',cases=records,exact_partition_sum_checks=sums,all_first_population_replays=True));print('Observed-threshold group replay and occupied/residual sums PASS',flush=True)
