"""Independent estimator, grouping, RNG, rank, numerical and gate fixtures."""
import copy,io,json,math,time,unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm,lognorm,kstest
from .common import OUT,configuration,write,sha
from .emissions import emit,conditional_rb,population,full_targets,score,LINEAR,FULL,enclosures
from .engineering import NUMERICAL
from .calibration import own_model,ks_bounds,jittered_rank
from .science import require
from .study import validate_spec,pack_chunk,load_chain,chain
from ..engines import generator
from ..stage_b2_posterior_tail_diagnosis.posterior import Sampler,parameters
from ..stage_b2_posterior_tail_diagnosis.functionals import base_linear
from ..stage_b2_posterior_tail_diagnosis.calibration import interval_rank
from ..stage_b2_posterior_tail_diagnosis.fixtures import truth_linear

def toy_sampler(domain='real'):
 z=np.array([-.3,0.,.2,1.4]);s=Sampler(z if domain=='real' else np.exp(z),domain,47091,0);s.labels=np.array([0,0,0,1]);s.g=.2;s.iteration=15;return s
def parallel_emission(index):
 s=toy_sampler('positive');r=emit(s,870019+index,math.exp(1),[[math.exp(-1.6),math.exp(1.6)]],4,NUMERICAL,True)
 return r['raw'],r['RB'],r['errors']
class Tests(unittest.TestCase):
 def test_conditional_theta_RB_independent_density(self):
  for domain in ['real','positive']:
   s=toy_sampler(domain);n,t,v=s.atoms(generator(41));threshold=1. if domain=='real' else math.exp(.5);action=[-.8,1.2] if domain=='real' else [math.exp(-.8),math.exp(1.2)];rb,_=conditional_rb(s,n,t,v,threshold,[action]);ids,n,means,k,a,b=parameters(s.z,s.labels,s.g,s.p);M=(s.p.mean_precision*s.g+n*means)/k;var=v*(1+1/k);ref=[]
   for j in range(len(n)):
    dist=norm(M[j],math.sqrt(var[j])) if domain=='real' else lognorm(math.sqrt(var[j]),scale=math.exp(M[j]));lo=-math.inf if domain=='real' else 0.
    ref.append([quad(lambda y:y**r*dist.pdf(y),L,U,epsabs=1e-9,epsrel=1e-9,limit=200)[0] for r,L,U in [(1,lo,math.inf),(2,lo,math.inf),(0,threshold,math.inf),(1,threshold,math.inf),(2,threshold,math.inf),(0,*action),(1,*action)]])
   occupied=(rb[0]*(n.sum()+s.p.alpha)-s.p.alpha*base_linear(s.g,s.p,domain,threshold,action))/n.sum();expected=n@np.asarray(ref)/n.sum();np.testing.assert_allclose(occupied,expected,rtol=1e-8,atol=1e-9)
 def test_theta_integration_matches_conditional_simulation(self):
  s=toy_sampler('positive');n,t,v=s.atoms(generator(42));rb,_=conditional_rb(s,n,t,v,math.exp(.5),[[.3,3.]]);ids,n,M,k,a,b=parameters(s.z,s.labels,s.g,s.p);mean=(s.p.mean_precision*s.g+n*M)/k;rng=generator(43);theta=mean+np.sqrt(v/k)*rng.normal(size=(20000,len(n)));x=np.exp(theta+v/2)@n/(n.sum()+1);base=base_linear(s.g,s.p,'positive',math.exp(.5),[.3,3.])[0]/(n.sum()+1);self.assertLess(abs(x.mean()+base-rb[0,0]),6*x.std()/math.sqrt(len(x)))
 def test_stationary_nested_variance_correlated_heteroskedastic(self):
  rng=generator(44);B,N,rho=12000,32,.7;S=np.empty((B,N));S[:,0]=rng.normal(size=B)
  for i in range(1,N):S[:,i]=rho*S[:,i-1]+math.sqrt(1-rho*rho)*rng.normal(size=B)
  A=(N+2*sum((N-k)*rho**k for k in range(1,N)))/N**2
  for m in [1,4]:
   Z=S+(np.sqrt(.3+.2*S*S)[:,:,None]*rng.normal(size=(B,N,m))).mean(axis=2);actual=Z.mean(axis=1).var(ddof=1);expected=A+.5/(N*m);self.assertLess(abs(actual-expected),.05*expected)
 def test_stationary_nested_variance_constant_conditional_mean(self):
  rng=generator(45);a=rng.normal(size=(16000,24,4))*3;self.assertLess(abs(a.mean(axis=(1,2)).var()-9/96),.006)
 def test_false_flattening_understates_group_variance(self):
  rng=generator(46);s=rng.normal(size=(4000,32,1));a=s+rng.normal(size=(4000,32,4))*.1;actual=a.mean(axis=(1,2)).var();iid=a.var()/128;self.assertGreater(actual,3.5*iid)
 def test_nonlinear_indicator_of_group_average_is_wrong(self):
  a=np.array([-2.,2.]);self.assertEqual(np.mean(a>=1),.5);self.assertEqual(float(a.mean()>=1),0.);self.assertFalse(np.array_equal(a,[a.mean(),a.mean()]))
 def test_output_schedule_preserves_outer_rng(self):
  a=toy_sampler();b=toy_sampler();emit(a,56,1.,[[-1.,2.]],1,NUMERICAL);emit(b,56,1.,[[-1.,2.]],4,NUMERICAL);a.step();b.step();self.assertEqual(a.state(),b.state())
 def test_designated_population_invariant_under_inner_count(self):
  a=toy_sampler();x=emit(a,57,1.,[[-1.,2.]],1,NUMERICAL);y=emit(a,57,1.,[[-1.,2.]],4,NUMERICAL);np.testing.assert_array_equal(x['raw'][0],y['raw'][0]);np.testing.assert_array_equal(x['RB'],y['RB']);self.assertFalse(np.array_equal(y['raw'][0],y['raw'][1]))
 def test_independent_inner_streams(self):
  s=toy_sampler();x=emit(s,58,1.,[[-1.,2.]],4,NUMERICAL)['raw'];self.assertEqual(len({r.tobytes() for r in x}),4)
 def test_checkpoint_continuation_exact(self):
  from . import study
  c=copy.deepcopy(configuration());c['sampler'].update(warmup=4,stride=2,chunk_states=2);spec=dict(id='TEST-CHECKPOINT-'+str(time.time_ns()),domain='real',phase='qualification',kind='software',n=4,data=[-.3,0.,.2,1.4],threshold=1.,actions=[[-1.,2.]],with_score=True)
  root=OUT/'tests'/spec['id'];root.mkdir(parents=True)
  with patch.object(study,'OUT',root/'resumed'):chain(spec,0,4,c);a=chain(spec,0,8,c)
  with patch.object(study,'OUT',root/'full'):b=chain(spec,0,8,c)
  for k in a:np.testing.assert_array_equal(a[k],b[k])
 def test_chunk_orphan_exact_recovery_and_mismatch(self):
  from . import study
  root=OUT/'tests'/('orphan-'+str(time.time_ns()));root.mkdir(parents=True);arrays=dict(raw=[[1.,2.]],labels=[[0,1]]);state=dict(iteration=2)
  with patch.object(study,'write',side_effect=KeyboardInterrupt):
   with self.assertRaises(KeyboardInterrupt):pack_chunk(root,arrays,state)
  with self.assertRaises(ValueError):pack_chunk(root,dict(raw=[[2.,2.]],labels=[[0,1]]),state)
  pack_chunk(root,arrays,state);self.assertTrue(root.joinpath('chunk-2.json').exists())
 def test_ordinary_fit_truth_and_oracle_guard(self):
  base=dict(id='software',domain='real',phase='mechanism',data=[0.,1.],n=2)
  for key in ['truth','labels','true_weights','true_labels']:
   with self.assertRaises(ValueError):validate_spec(dict(base,**{key:[]}))
  with self.assertRaises(ValueError):validate_spec(dict(base,oracle_labels=[0,1]))
  validate_spec(dict(base,oracle=True,oracle_labels=[0,1]))
 def test_missing_chain_rejected(self):
  from ..stage_b2_posterior_tail_diagnosis.study import assess
  with self.assertRaises(ValueError):assess(np.ones((3,5,1)),['x'],OUT/'tests'/('missing-chain-'+str(time.time_ns())))
 def test_phase_dependencies_fail_closed(self):
  for gates in [{},{'R0':'PASS','R1':'PASS'},{'R0':'PASS','R1':'PASS','R2':'UNRESOLVED'}]:
   with self.assertRaises(RuntimeError):require(gates,'SBC')
  with self.assertRaises(RuntimeError):require(dict(R0='PASS',R1='PASS',R2='PASS'),'mechanism')
  with self.assertRaises(ValueError):require(dict(R0='PASS',R1='PASS',R2='PASS',R3='PASS'),'unknown')
 def test_randomized_discrete_rank_reference(self):
  rng=generator(59);u=jittered_rank(rng.integers(0,33,20000),32,rng);self.assertLess(abs(u.mean()-.5),.01);self.assertLess(abs(u.var()-1/12),.003);self.assertGreater(kstest(u,'uniform').pvalue,.001)
 def test_rank_interval_ties(self):
  r=interval_rank([1,1],np.array([[1,1],[1,1],[0,0],[2,2]]),generator(60));self.assertTrue(1<=r[0]<=3);self.assertEqual(r[0],r[1]);self.assertEqual(interval_rank([.9,1.1],np.array([[0.,.1],[.95,1.05],[2.,3.]]),generator(61)),[1,2])
 def test_KS_interval_extrema_independent_exhaustive(self):
  import itertools
  a=np.array([[.05,.25],[.2,.8],[.6,.9]]);values=[kstest(p,'uniform').statistic for p in itertools.product(*a)];r=ks_bounds(a);self.assertAlmostEqual(max(values),r['D_upper']);self.assertLessEqual(r['D_lower'],min(values)+1e-12)
 def test_CRPtruth_fresh_and_replay(self):
  c=copy.deepcopy(configuration());c['SBC']['n']=5
  for domain in ['real','positive']:
   a,t,_,_=own_model(domain,800001,c);b,u,_,_=own_model(domain,800001,c);np.testing.assert_array_equal(a,b);self.assertEqual(t,u);self.assertEqual(sum(t['counts']),5);self.assertEqual(len(t['labels']),5);self.assertGreater(t['residual'],0)
 def test_truth_exact_moments_and_threshold_not_membership(self):
  c=configuration()
  for domain in ['real','positive']:
   a=c['mechanisms']['actions'][domain];M=a['mixture_main'];self.assertAlmostEqual(M['M2'],1.3525 if domain=='real' else .99*math.exp(2)+.01*math.exp(5.5));self.assertNotAlmostEqual(M['tail_mass'],.01,places=6)
 def test_informative_actions_precede_data(self):
  for domain,a in configuration()['mechanisms']['actions'].items():self.assertTrue(a['body_informative']['q']);self.assertFalse(a['mixture_informative']['q']);self.assertGreater(a['margin'],.001)
 def test_new_residual_family_ceiling(self):
  c=configuration();maxpop=(8+64+38)*4*3072*4+64;self.assertGreater(c['numerical']['output_ceiling'],maxpop+100000);self.assertEqual(c['numerical']['family_risk'],.001)
 def test_population_remainder_not_normalized_away(self):
  s=toy_sampler();n,t,v=s.atoms(generator(62));w,T,V,e=population(n,t,v,s.g,s.p,s.domain,generator(63),NUMERICAL);self.assertGreater(e['residual'],0);self.assertLessEqual(abs(w.sum()+e['residual']-1),1e-14);self.assertLessEqual(e['second_bound'],1e-7)
 def test_score_independent_single_normal(self):
  z=np.array([-.5,0.,1.]);value,error=score(np.array([1.]),np.array([.2]),np.array([.3]),z);expected=np.log(norm.cdf((z+.1-.2)/math.sqrt(.3))-norm.cdf((z-.1-.2)/math.sqrt(.3))).mean();self.assertAlmostEqual(value,expected);self.assertGreater(error,0)
 def test_same_joint_population_event(self):
  row=full_targets(np.array([1.]),np.array([0.]),np.array([1.]),'real',2.,[[-2.,2.]],dict(residual=0.,abs_first_bound=0.,second_bound=0.))[0];self.assertAlmostEqual(row[0],0);self.assertAlmostEqual(row[2],1);self.assertEqual(row[10],1);self.assertEqual(row[11],1)
 def test_declared_enclosures_include_working_margins(self):
  row=np.array([0.,1.,1.,.1,.2,.3,.95,0.,0.,.3,1.,1.,-2.]);b=enclosures(row,[1e-20,1e-10,1e-10,128,1e-8]);self.assertLess(b['M2'][0],1);self.assertGreater(b['M2'][1],1);self.assertLess(b['score'][0],-2);self.assertGreater(b['score'][1],-2)
 def test_atomic_scalar_and_invalid_outputs(self):
  path=OUT/'tests'/('atomic-'+str(time.time_ns())+'.json');write(path,dict(x=np.int64(2),y=np.bool_(True)));self.assertEqual(json.loads(path.read_text()),dict(x=2,y=True))
  with self.assertRaises(FileExistsError):write(path,{})
  bad=path.with_name(path.name+'-bad')
  with self.assertRaises(TypeError):write(bad,dict(x=object()))
  self.assertFalse(bad.exists())
 def test_B2R_budget_independent_and_exhausted(self):
  from . import common
  self.assertEqual(configuration()['budget']['total_CPU_seconds'],64*3600)
  with patch.object(common,'ledger',return_value=[dict(CPU_seconds=230400)]):
   with self.assertRaises(RuntimeError):common.guards()
 def test_constant_CDF_and_event_never_pass(self):
  from . import diagnostics as d
  cfg=configuration();raw=np.ones((4,32,4,1,len(FULL)));rb=np.ones((4,32,1,7));state=np.ones((4,32,3));arrays=dict(raw=raw,RB=rb,state=state)
  def fake(values,names,path):return dict(method='software fixture',variables=[dict(variable=n,mean=float(values[:,:,i].mean()),sd=0.,rhat=1.,ess_bulk=10000.,ess_tail=10000.,mcse_mean=0.) for i,n in enumerate(names)])
  with patch.object(d,'assess',fake):r=d.diagnostics(arrays,dict(phase='SBC',with_score=True),cfg,OUT/'tests'/'constant-not-written')
  self.assertEqual(r['status'],'UNRESOLVED');self.assertTrue(all(e['status']=='UNRESOLVED' for e in r['events']))
 def test_distribution_uses_genuine_draws_not_RB(self):
  from . import diagnostics as d
  rng=generator(64);raw=rng.normal(size=(4,64,4,1,len(FULL)));raw[:,:,:,:,10:12]=0;rb=np.full((4,64,1,7),100.);state=rng.normal(size=(4,64,3));seen={}
  def fake(values,names,path):
   seen.update({n:values[:,:,i] for i,n in enumerate(names)});return dict(method='software fixture',variables=[dict(variable=n,mean=float(values[:,:,i].mean()),sd=1.,rhat=1.,ess_bulk=1000.,ess_tail=1000.,mcse_mean=.001) for i,n in enumerate(names)])
  with patch.object(d,'assess',fake):r=d.diagnostics(dict(raw=raw,RB=rb,state=state),dict(phase='SBC',with_score=True),configuration(),OUT/'tests'/'draw-not-written')
  np.testing.assert_array_equal(seen['draw0_mu'],raw[:,:,0,0,0]);location=np.quantile(raw[:,:,:,0,0],.5);np.testing.assert_array_equal(seen['CDF0_mu_0.5'],(raw[:,:,:,0,0]<=location).mean(axis=2));self.assertTrue(all(not x['required'] for x in r['rows'] if x['kind']=='expectation'))
 def test_stale_test_evidence_cannot_open_R1(self):
  from . import pipeline
  with patch.object(pipeline,'tests_receipt',return_value=dict(status='PASS',config_SHA256='stale',source_files={})):self.assertNotEqual(pipeline.gate_status()['R1'],'PASS')
 def test_missing_qualification_cannot_open_science(self):
  from . import pipeline
  with patch.object(pipeline,'OUT',OUT/'tests'/'nonexistent-gate-fixture'):self.assertNotEqual(pipeline.gate_status()['R2'],'PASS')
 def test_reused_worker_PID_not_signalled_or_duplicated(self):
  import os
  from .study import AttachedWorker
  worker=AttachedWorker(os.getpid(),OUT/'jobs'/'software'/'never-launch')
  with self.assertRaises(RuntimeError):worker.poll()
 def test_completed_execute_never_launches_or_rewrites_marker(self):
  from . import pipeline
  import contextlib
  dest=OUT/'tests'/('completed-readback-'+str(time.time_ns()));dest.mkdir(parents=True);p=dest/'EXECUTION_COMPLETE.json';write(p,dict(status='COMPLETE',source_commit='software-fixture',gates=dict(R2='UNRESOLVED')));before=sha(p)
  with patch.object(pipeline,'OUT',dest),patch.object(pipeline,'execute',side_effect=AssertionError('Must not execute completed stage')),patch.object(pipeline,'gate_status',return_value=dict(R2='UNRESOLVED')),patch('sys.argv',['pipeline','execute']),contextlib.redirect_stdout(io.StringIO()):pipeline.main()
  self.assertEqual(sha(p),before);self.assertFalse((dest/'supervisor.lock').exists())
 def test_new_emissions_serial_process_parallel_exact(self):
  import multiprocessing
  serial=[parallel_emission(i) for i in [0,1]]
  with multiprocessing.get_context('fork').Pool(2) as pool:parallel=pool.map(parallel_emission,[0,1])
  for a,b in zip(serial,parallel):
   for x,y in zip(a,b):np.testing.assert_array_equal(x,y)
