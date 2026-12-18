"""Independent deterministic/fixed-seed software fixtures; not prior study banks."""
import json,math,os,sys,time,unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln
from scipy.stats import norm,lognorm,invgamma,binom,beta
from . import common as C
from .prior import *
from .population import Prefix,prefix_raw,residual_bounds,quantile_sandwich,tail_queries
from .functionals import window,evaluate,global_cell_lower,paired_price,reject_certificate
from .summaries import event_interval,quantile_interval,mean_interval,missing_events
from ..distributions import MixtureDraw
from ..dpm_target_qualification.moments import raw_interval,mixture_moments

def fixture_snapshot(i):
 p=Prefix('real','analytical-A','fixed-software-fixture',int(i),fixture=True).extend(8)
 return dict(g=p.g,w=p.w,theta=p.theta,v=p.v,logr=p.log_residual)

class Inputs(unittest.TestCase):
 def test_unregistered_prior_domain(self):
  for x,y in [('tuned','real'),('fixed','fake')]:
   with self.assertRaises(ValueError):specification(x,y)
 def test_invalid_parameters(self):
  for kwargs in [dict(alpha=0),dict(anchor=0),dict(global_sd=-1),dict(variance_min=.3),dict(variance_scale=-1)]:
   with self.assertRaises(ValueError):AnalyticalPrior(**kwargs)
 def test_bad_inverse_inputs(self):
  for u in [0,1,-.1,float('nan')]:
   with self.assertRaises(ValueError):variance_inverse(u,3,.25,design_a('real'))
 def test_malformed_mixture(self):
  for w,v in [([.5],[1]),([1],[0]),([-1],[1])]:
   with self.assertRaises(ValueError):MixtureDraw(w,[0],v)
 def test_old_and_symlink_output_refused(self):
  with self.assertRaises(C.ScopeDenied):C.safe_root(C.DATA/'dpm_target_qualification_v1')
  with self.assertRaises(C.ScopeDenied):C.safe_path('/etc/model.json')
 def test_scale_support_and_order_refused(self):
  for kwargs in [dict(anchor=0),dict(order=5),dict(lower=2,upper=1)]:
   x=dict(lower=0,upper=1,m=0,v=1);x.update(kwargs)
   with self.assertRaises(ValueError):raw_interval(**x)

class InverseGamma(unittest.TestCase):
 def test_eighth_moment_endpoint_layer_independent(self):
  from ..dpm_target_qualification.model import log_positive_predictive_moment
  for name in NAMES:
   p=specification(name,'positive');expected=math.exp(log_positive_predictive_moment(8,p))
   self.assertLess(abs(predictive(p,'positive',8)/expected-1),1e-8)
 def test_normalization_independent_density(self):
  for domain in ['real','positive']:
   for name in NAMES:
    p=specification(name,domain);normz=math.exp(log_mass(3,.25/p.variance_max,math.inf if p.variance_min==0 else .25/p.variance_min))
    z=quad(lambda v:invgamma.pdf(v,3,scale=.25),p.variance_min,p.variance_max,epsabs=1e-12)[0]
    self.assertAlmostEqual(normz,z,places=11)
 def test_inverse_independent_cdf(self):
  for domain in ['real','positive']:
   for name in NAMES:
    p=specification(name,domain);fl=invgamma.cdf(p.variance_min,3,scale=.25);fh=invgamma.cdf(p.variance_max,3,scale=.25)
    vals=[variance_inverse(u,3,.25,p) for u in [.01,.5,.99]]
    self.assertTrue(vals[0]<vals[1]<vals[2])
    for u,v in zip([.01,.5,.99],vals):self.assertAlmostEqual((invgamma.cdf(v,3,scale=.25)-fl)/(fh-fl),u,places=10)
 def test_extreme_cdf_explicit(self):
  p=replace(design_a('positive'),variance_min=.24999999999)
  try:
   v=variance_inverse(.5,3,100.,p)
   self.assertLessEqual(abs(variance_cdf(v,3,100.,p)-.5),2e-12)
  except ArithmeticError:pass # Legitimate binary64 unresolved, never silently passed accuracy.
 def test_prior_moments_independent_v_integral(self):
  from ..priors import predictive_moment
  for domain in ['real','positive']:
   for name in NAMES:
    p=specification(name,domain)
    for k in [1,2,4]:
     expected=predictive_moment(p,domain,k)
     self.assertLessEqual(abs(predictive(p,domain,k)-expected),1e-8*max(1,abs(expected)))
 def test_positive_fourth_high_precision(self):
  mp.mp.dps=55;p=design_a('positive');a=mp.mpf(3);b=mp.mpf('.25')
  kernel=lambda v:v**(-a-1)*mp.exp(-b/v)
  denominator=mp.quad(kernel,[0,mp.mpf('.03'),mp.mpf('.1'),mp.mpf('.25')])
  numerator=mp.quad(lambda v:kernel(v)*mp.exp(40*v),[0,mp.mpf('.03'),mp.mpf('.1'),mp.mpf('.25')])
  expected=float(mp.exp(8)*numerator/denominator)
  self.assertLess(abs(predictive(p,'positive',4)/expected-1),1e-9)

class Kernels(unittest.TestCase):
 def test_partial_moments_direct_density(self):
  for domain in ['real','positive']:
   density=norm(.3,.6).pdf if domain=='real' else lognorm(.6,scale=math.exp(.3)).pdf
   for k in [0,1,2,4]:
    lo=-1 if domain=='real' else .1;hi=2
    expected=quad(lambda y:y**k*density(y),lo,hi,epsabs=1e-11)[0]
    self.assertAlmostEqual(raw_interval(lo,hi,.3,.36,k,domain),expected,places=9)
 def test_signed_absolute_left_tail(self):
  first=raw_interval(-math.inf,-2,0,1,1,'real');absfirst=quad(lambda x:abs(x)*norm.pdf(x),-math.inf,-2)[0]
  self.assertLess(first,0);self.assertAlmostEqual(-first,absfirst,places=12)
 def test_support_boundary_and_offset(self):
  for k in [0,1,2]:self.assertEqual(raw_interval(-5,3,0,.2,k,'positive',3,2),0)
  self.assertAlmostEqual(raw_interval(3,math.inf,0,.2,1,'positive',3,2),3+2*math.exp(.1),places=12)
 def test_affine_and_reflection(self):
  d=MixtureDraw([.3,.7],[-.5,1.2],[.2,.4]);f=MixtureDraw([.3,.7],[-.5,1.2],[.2,.4],offset=4,scale=3)
  self.assertAlmostEqual(f.mu,4+3*d.mu);self.assertAlmostEqual(f.sigma,3*d.sigma)
  reflected=MixtureDraw([.3,.7],[.5,-1.2],[.2,.4])
  for q in [.1,.5,.9]:self.assertAlmostEqual(float(reflected.quantile(q)),-float(d.quantile(1-q)),places=10)
 def test_component_permutation(self):
  a=MixtureDraw([.2,.8],[0,2],[.1,.2]);b=MixtureDraw([.8,.2],[2,0],[.2,.1])
  self.assertTrue(np.allclose(a.quantile([.1,.5,.9]),b.quantile([.1,.5,.9]),atol=1e-11))
 def test_stable_variance_near_cancellation(self):
  r=mixture_moments([.5,.5],[1e8,1e8+1],[.25,.25]);self.assertEqual(r['variance'],.5)

class Hierarchy(unittest.TestCase):
 def test_exact_reference_parameters(self):
  p=specification('fixed','positive');self.assertEqual((p.global_sd,p.mean_precision,p.variance_min,p.variance_max),(0,2,.0009,1))
  a=specification('analytical-A','positive');self.assertEqual((a.global_sd,a.mean_precision,a.variance_min,a.variance_max),(1,.25,0,.25))
 def test_shared_global_not_independent_atoms(self):
  p=design_a('real');ev=gamma_expectation(p,power=1)[0]
  expected=p.global_sd**2+ev/(p.mean_precision*(p.alpha+1))
  wrong=(p.global_sd**2+ev/p.mean_precision)/(p.alpha+1)
  self.assertAlmostEqual(population_identities(p,'real')['Var_population_mean'],expected)
  self.assertNotAlmostEqual(expected,wrong)
 def test_population_variance_predictive_distinction(self):
  for d in ['real','positive']:
   p=design_a(d);r=population_identities(p,d)
   self.assertGreater(r['E_population_variance'],0)
   self.assertAlmostEqual(r['marginal_predictive_variance'],r['E_population_variance']+r['Var_population_mean'],places=9)
 def test_dp_beta_partition_moments(self):
  alpha=1.;q=.5
  self.assertEqual(beta.mean(alpha*q,alpha*(1-q)),q)
  self.assertEqual(beta.var(alpha*q,alpha*(1-q)),q*(1-q)/(alpha+1))
 def test_conditional_center_and_scatter(self):
  a=cluster_diagnostic([4],0,design_a('positive'),'positive');b=cluster_diagnostic([4],0,specification('fixed','positive'),'positive')
  self.assertEqual(a['global_center_weight'],.2);self.assertAlmostEqual(b['global_center_weight'],2/3)
  p=design_a('real');r=cluster_diagnostic([3,5],0,p,'real');s=cluster_diagnostic([4,4],0,p,'real')
  self.assertEqual(r['center'],s['center']);self.assertGreater(r['rate'],s['rate'])
 def test_cluster_prior_empty_and_conditional_oracle(self):
  from ..dpm_target_qualification.model import physical_positive_moment
  p=design_a('positive')
  for n in [0,1,2,10]:
   x=[2.]*n;r=cluster_diagnostic(x,.3,p,'positive')
   for k in [1,2,4]:self.assertLess(abs(r['predictive_raw_moments'][str(k)]/physical_positive_moment(k,p,.3,x)-1),1e-8)

class Residual(unittest.TestCase):
 def test_same_prefix_refinement_identity(self):
  a=Prefix('positive','analytical-A','software',0,fixture=True).extend(8);a.extend(32)
  b=Prefix('positive','analytical-A','software',0,fixture=True).extend(32)
  self.assertEqual((a.w,a.theta,a.v,a.log_residual),(b.w,b.theta,b.v,b.log_residual))
 def test_saved_state_resume_and_corruption(self):
  name=C.safe_path('tests/checkpoint-'+str(time.time_ns()))
  a=Prefix('real','original','software',3,fixture=True).extend(8);path=a.checkpoint(name)
  b=Prefix.restore(path,fixture=True);a.extend(16);b.extend(16);self.assertEqual(a.theta,b.theta);self.assertEqual(a.w,b.w)
  r=json.loads(path.read_text());r['array_sha256']='bad';bad=path.with_name(path.stem+'-corrupt.json');C.write(bad,r)
  with self.assertRaises(ValueError):Prefix.restore(bad,fixture=True)
 def test_residual_retained_not_last_closed(self):
  p=Prefix('real','fixed','software',1,fixture=True).extend(4)
  self.assertGreater(p.residual,0);self.assertLess(math.fsum(p.w),1);self.assertAlmostEqual(math.fsum(p.w)+p.residual,1)
 def test_true_suffix_quantile_sandwich(self):
  a=MixtureDraw([1],[0],[1]);f=MixtureDraw([.9,.1],[0,10],[1,1])
  for q in [.2,.5,.8]:
   lo,hi=quantile_sandwich(a,.1,q);true=float(f.quantile(q));self.assertLessEqual(lo,true);self.assertGreaterEqual(hi,true)
 def test_markov_budget_and_stable_w2_algebra(self):
  p=Prefix('real','analytical-A','software',4,fixture=True).extend(32);r=residual_bounds(p,0)
  total=sum(C.CONFIG['residual_risk_per_population']*2**(-j-1)/(1-2**-6) for j in range(6))
  self.assertAlmostEqual(total,.0001)
  self.assertGreater(r['omitted_abs_moments_upper']['2'],0)
  self.assertAlmostEqual(r['w2_squared_upper'],2*p.residual*prefix_raw(p)['raw']['2']+2*r['omitted_abs_moments_upper']['2'])

class Functionals(unittest.TestCase):
 def test_normal_global_reference(self):
  d=MixtureDraw([1],[0],[1]);r=evaluate(d,dict(residual_mass=0,w2_squared_upper=0),grids=[17,33])
  w=2*norm.ppf(.95);self.assertAlmostEqual(r['constrained_width'],w,places=8)
  self.assertLessEqual(r['constrained_bounds'][0],w);self.assertGreaterEqual(r['constrained_bounds'][1]+1e-12,w)
  self.assertFalse(r['formal_certification'])
 def test_lognormal_active_and_affine(self):
  a=MixtureDraw([1],[0],[.5],'positive');b=MixtureDraw([1],[0],[.5],'positive',offset=4,scale=3)
  for d in [a,b]:
   r=evaluate(d,dict(residual_mass=0,w2_squared_upper=0),grids=[17]);self.assertGreater(r['paired_price'],0);self.assertLessEqual(abs(r['representative_constrained']['d']),.1000000001)
  x=window(a,.03,.9);y=window(b,.03,.9);self.assertAlmostEqual(y['width'],3*x['width']);self.assertAlmostEqual(y['d'],x['d'])
 def test_multimodal_cell_lower_not_unimodal(self):
  d=MixtureDraw([.5,.5],[-3,3],[.1,.1]);a,b=.01,.04
  lb=global_cell_lower(float(d.quantile(a+.9)),float(d.quantile(b)))
  for u in np.linspace(a,b,12):self.assertLessEqual(lb,window(d,float(u),.9)['width']+1e-12)
 def test_price_pairing_and_invalid_certificate(self):
  self.assertEqual(paired_price([2,3],[1,2]),[0,2])
  with self.assertRaises(ArithmeticError):paired_price([1,1],[2,2])
  with self.assertRaises(ValueError):reject_certificate()
 def test_zero_allowance_and_invalid_quantiles_refused(self):
  with self.assertRaises(ValueError):evaluate(MixtureDraw([1],[0],[1]),dict(residual_mass=0,w2_squared_upper=0),eta=0)
  with self.assertRaises(ValueError):quantile_sandwich(MixtureDraw([1],[0],[1]),1,.5)

class SummaryAndOperations(unittest.TestCase):
 def test_changed_source_gate_refused(self):
  p=C.safe_path('tests/source-gate-'+str(time.time_ns())+'.json')
  C.write(p,dict(status='PASS',source_files={'prior.py':'corrupt'}))
  with patch.object(C,'safe_path',return_value=p):
   with self.assertRaises(C.ScopeDenied):C.require_g1()
 def test_cli_refuses_out_of_scope_commands(self):
  from .cli import main
  import contextlib,io
  for command in ['posterior','fit','mcmc','sbc','mechanism-fit','confirmation']:
   with contextlib.redirect_stderr(io.StringIO()):
    with self.assertRaises(SystemExit) as caught:main([command])
   self.assertNotEqual(caught.exception.code,0)
 def test_subset_ids_predeclared_and_deterministic(self):
  from .study import functional_ids
  a=functional_ids('real','fixed',0)
  self.assertEqual(len(a),64);self.assertEqual(a,functional_ids('real','fixed',0));self.assertNotEqual(a,functional_ids('real','fixed',1))
 def test_nonfinite_remains_unresolved(self):
  from .study import serialize
  x=serialize(dict(width=math.inf));self.assertEqual(x['width']['status'],'UNRESOLVED')
 def test_zero_hits_not_zero_uncertainty(self):
  r=event_interval([0]*512,[0]*512);self.assertGreater(r['upper'],0)
 def test_missing_in_denominator(self):
  r=missing_events(10);self.assertEqual((r['N_outer'],r['ambiguous'],r['lower'],r['upper']),(10,10,0,1))
 def test_quantile_exact_binomial_ranks(self):
  x=np.linspace(0,1,100);r=quantile_interval(x,x,.5,exception=0)
  a,b=r['ranks'];self.assertLessEqual(binom.cdf(a-1,100,.5),.025);self.assertLessEqual(binom.sf(b-1,100,.5),.025)
 def test_insufficient_precision_unresolved(self):
  r=quantile_interval([0,100],[0,100],.95);self.assertEqual(r['status'],'UNRESOLVED')
 def test_heavy_tail_top_share_and_chebyshev(self):
  r=mean_interval([1]*99+[1000],1e6);self.assertGreater(r['top_1_percent_share'],.9);self.assertGreater(r['upper'],100)
 def test_no_rare_sample_expectation_not_plugin(self):
  p=np.array([0.,.5]);self.assertGreater(float(np.mean((1-p)**100)),float((1-p.mean())**100))
 def test_independent_seed_namespaces(self):
  a=C.seed_words('real','fixed',0,1,'stick');b=C.seed_words('real','fixed',1,1,'stick');self.assertNotEqual(a,b)
 def test_serial_single_worker_pool_identity(self):
  a=[fixture_snapshot(j) for j in range(2)]
  with ProcessPoolExecutor(max_workers=1) as pool:b=list(pool.map(fixture_snapshot,range(2)))
  self.assertEqual(a,b)
 def test_missing_allocation_and_reserve_refusal(self):
  with patch.object(C,'safe_path',return_value=C.OUT/'nonexistent-allocation-fixture.json'):
   with self.assertRaises(C.ScopeDenied):C.require_allocation()
  with patch.object(C,'ledger',return_value=[dict(CPU_seconds=28800)]):
   with self.assertRaises(C.ScopeDenied):C.require_allocation()
 def test_manifest_duplicate_and_scope(self):
  path=C.safe_path('tests/exclusive-'+str(time.time_ns())+'.json');C.write(path,dict(status='fixture'))
  with self.assertRaises(FileExistsError):C.write(path,{})
  with patch.object(C,'safe_path',return_value=C.OUT/'nonexistent-G1-fixture.json'):
   with self.assertRaises(C.ScopeDenied):C.require_g1()

if __name__=='__main__':unittest.main()
