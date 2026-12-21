"""Independent mathematical, numerical and execution regression fixtures."""
import copy,itertools,math,tempfile,unittest
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln,logsumexp
from scipy.stats import norm,lognorm
from .posterior import Sampler,variance_draw,log_marginal,parameters,partition_log_target
from .functionals import partial,base_linear,base_quadrature,linear_values,RB,posterior_moment_covariance,full_population,event_enclosure,evaluate
from .oracles import independent_cluster,physical_cluster,partitions,canonical,partition_reference
from .fixtures import fixture,coordinates,mechanism,truth_linear
from .calibration import own_model,interval_rank,require_phase
from .common import CONFIG,safe
from ..dpm_target_qualification.model import design_a,log_cluster,mixture_loglikelihood
from ..engines import generator,collapsed_global_posterior

def parallel_state(index):
 s=Sampler([-.4,-.1,.2,1.],'real',90041,index)
 for _ in range(5):s.step()
 return s.state()

class Tests(unittest.TestCase):
 def test_frozen_model(self):
  for domain,sd,cap in [('real',2,4),('positive',1,.25)]:
   p=design_a(domain);self.assertEqual((p.global_sd,p.variance_max,p.variance_min,p.mean_precision),(sd,cap,0,.25))
 def test_cluster_independent_mpmath(self):
  for domain in ['real','positive']:
   p=design_a(domain)
   for z,g in [([],0),([1.2],.3),([-.4,.2,.5],-1),([0.,0.,0.],0),([2.,2.000001],-3),([30.,30.],-20)]:
    self.assertAlmostEqual(log_cluster(z,g,p),independent_cluster(z,g,p),delta=1e-8*max(1,abs(independent_cluster(z,g,p))))
 def test_cluster_physical_density_integral(self):
  for domain in ['real','positive']:
   for z in [[.2],[-.5,.1,.6],[1.,1.,1.]]:
    p=design_a(domain);self.assertAlmostEqual(math.exp(log_cluster(z,.3,p)),physical_cluster(z,.3,p),delta=1e-9)
 def test_marginal_centered_vector_equivalence(self):
  for domain in ['real','positive']:
   p=design_a(domain)
   for z in [[],[10.],[10.,10.000001],[.1,.5,4.]]:
    n=len(z);m=np.mean(z) if n else 0;S=np.sum((np.asarray(z)-m)**2)
    self.assertAlmostEqual(float(log_marginal(n,m,S,.4,p)),log_cluster(z,.4,p),delta=1e-9)
 def test_old_typographical_exponent_is_wrong(self):
  p=design_a('real');z=[.3,.6,1.2];correct=log_cluster(z,0,p);b=p.variance_scale+.5*(np.var(z)*3+p.mean_precision*3/(p.mean_precision+3)*np.mean(z)**2)
  wrong=correct+(len(z)/2)*math.log(b);self.assertGreater(abs(wrong-correct),.1)
 def test_restricted_IG_moments_and_support(self):
  import mpmath as mp
  p=design_a('positive');a,b=4.,.5;N=12000;v=variance_draw(generator(782),np.full(N,a),np.full(N,b),p)
  exact=float(b*mp.gammainc(a-1,b/p.variance_max,mp.inf)/mp.gammainc(a,b/p.variance_max,mp.inf))
  self.assertTrue(((v>0)&(v<=p.variance_max)).all());self.assertLess(abs(v.mean()-exact),5*v.std()/math.sqrt(N))
 def test_extreme_restricted_inverse(self):
  from ..minimax_followup.gamma import log_mass
  p=design_a('positive');v=variance_draw(generator(732),np.array([3.,53.]),np.array([250.,500.]),p)
  self.assertTrue(np.isfinite(v).all());self.assertTrue((v<=p.variance_max).all())
  for a,b,x in zip([3.,53.],[250.,500.],v):self.assertTrue(math.isfinite(log_mass(a,b/x,math.inf)))
 def test_conditional_global_independent_precision(self):
  p=design_a('real');n=np.array([1.,4.]);means=np.array([3.,-.2]);v=np.array([.1,.3]);m,V=collapsed_global_posterior(n,n*means,v,p)
  precision=1/4+sum(1/(vv*(1/p.mean_precision+1/nn)) for nn,vv in zip(n,v));self.assertAlmostEqual(V,1/precision);self.assertAlmostEqual(m,V*sum(mm/(vv*(1/p.mean_precision+1/nn)) for mm,nn,vv in zip(means,n,v)))
 def test_collapsed_uncollapsed_density_ratio(self):
  p=design_a('real');z=np.array([-.3,.7,2.]);g=.4;k,m,a,b=__import__('research.bayesian_population.dpm_target_qualification.model',fromlist=['cluster_posterior']).cluster_posterior(z,g,p)
  # Density in v with theta integrated has shape a0+n/2, while fixed theta
  # adds the normal-prior half power: a0+(n+1)/2.
  theta=.2;v1,v2=.2,.4
  raw=lambda v:sum(norm.logpdf(z,theta,math.sqrt(v)))+norm.logpdf(theta,g,math.sqrt(v/p.mean_precision))-(p.variance_shape+1)*math.log(v)-p.variance_scale/v
  aa=p.variance_shape+(len(z)+1)/2;bb=p.variance_scale+.5*(np.sum((z-theta)**2)+p.mean_precision*(theta-g)**2)
  self.assertAlmostEqual(raw(v1)-raw(v2),-(aa+1)*math.log(v1/v2)-bb*(1/v1-1/v2))
 def test_partition_bell_counts(self):
  self.assertEqual([len(list(partitions(n))) for n in range(1,8)],[1,2,5,15,52,203,877])
 def test_allocation_heatbath_invariance(self):
  z=np.array([-.5,.1,.7,2.]);parts=list(partitions(4))
  for domain in ['real','positive']:
   p=design_a(domain);g=.3;lp=np.array([partition_log_target(z,L,g,p) for L in parts]);pi=np.exp(lp-logsumexp(lp));P=np.zeros((15,15));index={x:i for i,x in enumerate(parts)}
   for a,L in enumerate(parts):
    for i in range(4):
     rest=[L[j] for j in range(4) if j!=i];groups=sorted(set(rest));options=[];weights=[]
     for group in groups+[max(groups)+1]:
      new=list(L);new[i]=group;new=canonical(new)
      options.append(index[new]);weights.append(partition_log_target(z,new,g,p))
     probs=np.exp(np.array(weights)-logsumexp(weights))
     for idx,q in zip(options,probs):P[a,idx]+=q/4
   self.assertLess(np.max(abs(pi@P-pi)),1e-12)
 def test_constant_data_large_offset_scatter(self):
  s=Sampler(np.array([1e8,1e8+1e-4,1e8-1e-4]),'real',52,0,p=design_a('real').transformed(1e8,1.))
  for _ in range(3):s.step()
  self.assertTrue(math.isfinite(s.g))
 def test_kernel_partial_moments_independent_quadrature(self):
  for domain in ['real','positive']:
   dist=norm(.3,.7) if domain=='real' else lognorm(s=.7,scale=math.exp(.3));L,U=(-1.,2.) if domain=='real' else (.2,4.)
   for r in range(3):
    expected=quad(lambda y:y**r*dist.pdf(y),L,U,epsabs=1e-12)[0];self.assertAlmostEqual(float(partial(.3,.49,domain,L,U,r)),expected,delta=1e-10)
 def test_stable_tail_and_zero_content(self):
  p=partial(0.,1.,'real',12.,12.01);self.assertGreater(float(p),0);self.assertEqual(float(partial(0.,1.,'positive',-2.,-1.)),0.)
 def test_base_quadrature_independent_moments(self):
  import mpmath as mp
  for domain in ['real','positive']:
   p=design_a(domain);v,w=base_quadrature(p);self.assertAlmostEqual(w.sum(),1.)
   exact=float(p.variance_scale*mp.gammainc(2,p.variance_scale/p.variance_max,mp.inf)/mp.gammainc(3,p.variance_scale/p.variance_max,mp.inf))
   self.assertAlmostEqual(float(w@v),exact,delta=1e-10)
   h=base_linear(.4,p,domain,2.,(-1.,2.) if domain=='real' else (.1,4.))
   if domain=='real':self.assertAlmostEqual(h[1],.16+5*exact,delta=1e-9)
   else:
    expected=mp.exp(.8)*mp.quad(lambda v:mp.exp(10*v)*v**(-4)*mp.exp(-.25/v),[0,.01,.03,.1,.2,.25])/mp.quad(lambda v:v**(-4)*mp.exp(-.25/v),[0,.01,.03,.1,.2,.25]);self.assertAlmostEqual(h[1],float(expected),delta=1e-8)
 def test_posterior_linear_mean_and_covariance(self):
  for domain in ['real','positive']:
   p=design_a(domain);n=np.array([2.,3.]);t=np.array([-.2,.7]);v=np.array([.1,.2]);m,C=posterior_moment_covariance(n,t,v,.2,p,domain);rb=RB(n,t,v,.2,p,domain,2.,(-1.,2.) if domain=='real' else (.1,4.))
   np.testing.assert_allclose(m,rb[:2],rtol=1e-11);self.assertTrue((np.linalg.eigvalsh(C)>0).all())
 def test_DP_covariance_finite_base_oracle(self):
  rng=generator(7829);weights=rng.dirichlet([2.,3.,.3,.7],size=24000);atoms=np.array([1.,3.,-2.,5.]);draws=weights@atoms;H=np.array([2.,3.,.3,.7])/6;variance=(H@(atoms*atoms)-(H@atoms)**2)/7
  self.assertLess(abs(draws.var()-variance),.035*variance)
 def test_full_population_residual_bound(self):
  p=design_a('positive');w,t,v,e=full_population(np.array([3.,2.]),np.array([0.,1.]),np.array([.1,.2]),.3,p,'positive',generator(851))
  self.assertAlmostEqual(w.sum()+e['residual'],1.,delta=1e-12);self.assertLess(e['abs_first_bound'],1e-7);self.assertLess(e['second_bound'],1e-7)
 def test_ambiguous_event_is_not_success(self):
  e=dict(residual=.02,abs_first_bound=.03,second_bound=.2);r=event_enclosure([0.,1.,.1,.1,.2,.89,0.],e);self.assertFalse(r['lower']);self.assertTrue(r['upper'])
 def test_zero_content_refuses_retained_mean(self):
  r=event_enclosure([0,1,0,0,0,0,0],dict(residual=0,abs_first_bound=0,second_bound=0));self.assertFalse(r['lower']);self.assertIsNone(r['displacement'][0])
 def test_replay_and_emission_independence(self):
  y=np.array([-.5,0,.2,2.]);a=Sampler(y,'real',54,0)
  for _ in range(4):a.step()
  state=copy.deepcopy(a.state());evaluate(a,785,2.,(-1.6,1.6));self.assertEqual(a.state(),state)
  b=Sampler(y,'real',54,0);b.restore(state)
  for _ in range(5):a.step();b.step()
  self.assertEqual(a.state(),b.state())
 def test_affine_likelihood_jacobian(self):
  for domain in ['real','positive']:
   p=design_a(domain);y=np.array([.3,.7,1.2]);weights=[.4,.6];theta=[-.2,.6];v=[.1,.2];base=mixture_loglikelihood(y,weights,theta,v,domain,p);shift=-3.;scale=7.;q=p.transformed(shift,scale)
   self.assertAlmostEqual(mixture_loglikelihood(shift+scale*y,weights,theta,v,domain,q),base-len(y)*math.log(scale),delta=1e-10)
 def test_invalid_state_and_data(self):
  with self.assertRaises(ValueError):Sampler([0,1],'positive',5,0)
  s=Sampler([0,1],'real',5,0);bad=s.state();bad['labels']=[-1,2]
  with self.assertRaises(ValueError):s.restore(bad)
  with self.assertRaises(ValueError):log_marginal(2,0,-1,0,design_a('real'))
 def test_scope_guard(self):
  with self.assertRaises(ValueError):safe('/home/forbidden-output')
 def test_own_model_CRPlaw_replay_and_truth(self):
  for d in ['real','positive']:
   a,t=own_model(d,90001,n=5);b,u=own_model(d,90001,n=5);np.testing.assert_array_equal(a,b);self.assertEqual(t,u);self.assertEqual(sum(t['counts']),5);self.assertAlmostEqual(sum(t['weights'])+t['residual'],1.,delta=1e-12)
 def test_rank_ties_and_ambiguity(self):
  rng=generator(56);self.assertEqual(interval_rank([2,2],[[1,1],[3,3]],rng),[1,1]);self.assertEqual(interval_rank([1,3],[[0,2],[2,4]],rng),[0,2]);r=interval_rank([2,2],[[2,2],[2,2]],rng);self.assertEqual(r[0],r[1]);self.assertIn(r[0],[0,1,2])
 def test_later_phase_fail_closed(self):
  with self.assertRaises(RuntimeError):require_phase(dict(G0='PASS',G1='PASS',G2='UNRESOLVED'),'SBC')
  with self.assertRaises(RuntimeError):require_phase(dict(G0='PASS',G1='PASS',G2='PASS',G3='UNRESOLVED'),'mechanism')
 def test_mechanism_count_truth_and_seed(self):
  for domain in ['real','positive']:
   spec=dict(domain=domain,cell='tail3',replicate=901);y,law=mechanism(spec);z=np.log(y) if domain=='positive' else y;self.assertEqual(sum(law['labels']),3);self.assertEqual(len(y),100);a,b=coordinates(domain,True);truth=truth_linear(law,domain,a,b);self.assertTrue(truth['M2']>truth['mu']**2)
 def test_oracle_fixed_partition(self):
  s=Sampler([-.3,0,2.],'real',7,0,fixed_labels=[0,0,1]);labels=s.labels.copy()
  for _ in range(5):s.step()
  np.testing.assert_array_equal(s.labels,labels)
 def test_serial_parallel_state_identity(self):
  from concurrent.futures import ProcessPoolExecutor
  expected=[parallel_state(i) for i in range(2)]
  with ProcessPoolExecutor(max_workers=2) as pool:actual=list(pool.map(parallel_state,range(2)))
  self.assertEqual(expected,actual)
 def test_checkpoint_chunks_resume_exact(self):
  from . import study
  from .common import OUT
  from unittest.mock import patch
  root=OUT/'tests'/('resume-software-'+str(__import__('time').time_ns()));root.mkdir(parents=True)
  spec=dict(id='software-checkpoint',domain='real',kind='tiny-exact',n=4)
  with patch.object(study,'OUT',root/'resumed'):
   study.chain(spec,0,4);a,l=study.chain(spec,0,8)
  with patch.object(study,'OUT',root/'uninterrupted'):b,k=study.chain(spec,0,8)
  np.testing.assert_array_equal(a,b);np.testing.assert_array_equal(l,k)
 def test_constant_q_fail_closed(self):
  from .study import classify,NAMES
  values=np.ones((4,16,len(NAMES)));rows=[dict(variable=name,rhat=1.,ess_bulk=1000.,ess_tail=1000.,mcse_mean=.00001) for name in NAMES]
  result=classify(values,dict(variables=rows))
  self.assertTrue(all(r['status']=='UNRESOLVED' for r in result['targets'] if r['target'].startswith('q_')))
 def test_binary_tail_ESS_type_error_independent_R(self):
  from .study import assess,classify,NAMES
  from .common import OUT
  rng=generator(4729);a=rng.normal(size=(4,1024,len(NAMES)));q=rng.binomial(1,.5,size=(4,1024));a[:,:,8]=q;a[:,:,9]=q
  dest=OUT/'tests'/('binary-diagnostic-'+str(__import__('time').time_ns()));r=assess(a,NAMES,dest)
  row=next(x for x in r['variables'] if x['variable']=='q_lower')
  self.assertIsNone(row['ess_tail']);self.assertGreater(row['ess_bulk'],400)
  # The registered .005 MCSE is deliberately not met by this modest synthetic
  # size; amended code must retain UNRESOLVED for actual precision, not tail NA.
  decision=next(x for x in classify(a,r)['targets'] if x['target']=='q_lower')
  self.assertEqual(decision['status'],'UNRESOLVED');self.assertGreater(decision['mcse_mean'],.005)
 def test_rank_fault_injection_sensitivity(self):
  from scipy.stats import kstest
  good=(np.arange(64)+.5)/64;bad=np.minimum(.99,good*.1)
  self.assertGreater(kstest(good,'uniform').pvalue,.5);self.assertLess(kstest(bad,'uniform').pvalue,.05/16)
 def test_exhausted_CPU_guard(self):
  from . import common
  from unittest.mock import patch
  with patch.object(common,'ledger',return_value=[dict(CPU_seconds=57600)]):
   with self.assertRaises(RuntimeError):common.guards()
 def test_full_population_linear_variance_MC_oracle(self):
  p=design_a('positive');n=np.array([2.,3.]);theta=np.array([-.2,.7]);v=np.array([.1,.2]);g=.2;mean,C=posterior_moment_covariance(n,theta,v,g,p,'positive');draws=[];rng=generator(840192)
  for _ in range(2048):
   w,t,vv,e=full_population(n,theta,v,g,p,'positive',rng);draws.append(float(w@np.exp(t+vv/2)))
  draws=np.array(draws);self.assertLess(abs(draws.mean()-mean[0]),5*math.sqrt(C[0,0]/len(draws)));self.assertLess(abs(draws.var()-C[0,0]),.2*C[0,0])
