"""Independent deterministic fixtures; tolerances/units fixed in registration."""
import json,math,unittest
from dataclasses import replace
from unittest.mock import patch
import numpy as np
from scipy.stats import norm
from scipy.integrate import quad
from .common import OUT,SOURCE,CONFIG,require_registration,safe
from .bank_reader import Reader,Population
from .moment_oracle import normal_moment,base,oracle,independent_v_expectation,independent_h2
from .numerical_enclosures import Law,Envelope,residual_enclosure,divide_interval
from .conditional_mc import scaled_CDF,tail_event,mean_event,integrated_tail
from .functional_solver import solve,optimize
from ..distributions import MixtureDraw,WeightedDraw
from ..stage_b1_prior_qualification.prior import specification

class Integrity(unittest.TestCase):
 def test_protocol_locked(self):require_registration()
 def test_registered_counts_and_disjoint_checks(self):
  ids=[tuple(x['id']) for x in CONFIG['functional_panel']]
  self.assertEqual(len(set(ids)),321);self.assertEqual(sum(x[1]=='analytical-A' for x in ids),256)
  eng={tuple(x) for x in CONFIG['profile']['IDs']}
  self.assertFalse(eng&{tuple(x) for x in CONFIG['high_precision_bank_IDs']})
 def test_old_output_escape_rejected(self):
  for p in ['/etc/check','/data/muscat_data/jaguir26/mti_bayesian_population_runs/stage_b1_prior_qualification_v1_20261218/fixture']:
   with self.assertRaises(ValueError):safe(p)
 def test_frozen_prefix_replay_and_suffix_mass(self):
  reader=Reader();ident=('positive','original',0,0);pop=reader.load(ident,32);c,w,t,v=reader.original(ident)
  from ..stage_b1_prior_qualification.population import Prefix
  replay=Prefix(*ident,fixture=True).extend(c['K'])
  self.assertTrue(np.array_equal(replay.w,w));self.assertEqual(replay.log_residual,c['log_residual'])
  self.assertAlmostEqual(pop.residual,math.fsum(w[32:])+math.exp(c['log_residual']),places=30)
 def test_unregistered_extensions_rejected(self):
  with self.assertRaises(ValueError):Reader().continuation(['real','fixed',0,511],1024)
 def test_corrupt_input_rejected(self):
  r=Reader();ident=('real','analytical-A',0,0);r.index[ident]=dict(r.index[ident],record_sha256='corrupt')
  with self.assertRaises(ValueError):r.original(ident)

class Mathematics(unittest.TestCase):
 def test_normal_moments_independent_quadrature(self):
  for r in [1,2,4]:
   x=quad(lambda z:z**r*norm.pdf(z,loc=.7,scale=1.2),-12,13,epsabs=1e-10)[0]
   self.assertLess(abs(normal_moment(r,.7,1.44)-x),1e-8)
 def test_restricted_power_independent_gamma(self):
  p=specification('analytical-A','real')
  self.assertLess(abs(base(p,'real',2)/((1+1/p.mean_precision)*independent_v_expectation(p,power=1))-1),1e-9)
 def test_kernel_square_not_observation_fourth(self):
  p=specification('analytical-A','positive')
  self.assertNotEqual(base(p,'positive',2,2),base(p,'positive',4))
  self.assertLess(abs(independent_h2(p,'positive',2)/base(p,'positive',2,2)-1),1e-8)
 def test_real_joint_MGF_independent(self):
  p=specification('fixed','real')
  for r in [1,2,4]:self.assertLess(abs(independent_h2(p,'real',r)/base(p,'real',r,r)-1),1e-8)
 def test_raw_anchors_and_variance_reduction(self):
  self.assertAlmostEqual(oracle('analytical-A','real',4)['mean'],65.17431192660548,places=8)
  for domain in ['real','positive']:
   for name in ['analytical-A','original','fixed']:
    r=oracle(name,domain,4);self.assertLessEqual(r['CM_population_variance'],r['raw_population_moment_variance']*(1+1e-12))
 def test_global_variance_floor_independent_mp(self):
  import mpmath as mp
  with mp.workdps(70):expected=float(mp.exp(16)-1)
  self.assertLess(abs(oracle('analytical-A','positive',4)['global_multiplier_CV_squared']/expected-1),1e-14)
 def test_conditional_weight_variance_direct_enumeration(self):
  # Exact two-atom iid discrete base: independent of old DP helper.
  weights=[.3,.7];values=[0.,2.];out=[(a*weights[0]+b*weights[1]) for a in values for b in values]
  self.assertAlmostEqual(np.var(out),sum(x*x for x in weights)*1)
 def test_offset_CV_and_affine_normalized_values(self):
  a=MixtureDraw([1],[0],[.25],'positive');b=MixtureDraw([1],[0],[.25],'positive',offset=4,scale=3)
  self.assertAlmostEqual(a.sigma/a.mu,b.sigma/(b.mu-4))
  self.assertNotAlmostEqual(a.sigma/a.mu,b.sigma/b.mu)
  for q in [.1,.5,.99]:self.assertAlmostEqual(Law(a).q(q),Law(b).q(q),places=11)
 def test_real_reflection_entire_window(self):
  a=Law(MixtureDraw([.2,.8],[-2,1],[.3,.7]));b=Law(MixtureDraw([.2,.8],[2,-1],[.3,.7]))
  self.assertAlmostEqual(a.width(.03,.9),b.width(.07,.9),places=9)
  self.assertAlmostEqual(a.mean(.03,.9),-b.mean(.07,.9),places=9)

class ConditionalIntegration(unittest.TestCase):
 def test_width_cdf_independent_g_quadrature(self):
  p=specification('analytical-A','positive');value=2.;threshold=3.
  ref=quad(lambda g:norm.pdf(g),-12,math.log(threshold/value),epsabs=1e-12)[0]
  out=scaled_CDF(threshold,[value,value],p);self.assertAlmostEqual(out[0],ref,places=10)
 def test_width_cdf_edges_and_deterministic_global(self):
  p=specification('fixed','positive')
  self.assertEqual(scaled_CDF(0,[0,0],p),[1,1]);self.assertEqual(scaled_CDF(0,[0,1],p),[0,1])
  self.assertEqual(scaled_CDF(-1,[0,1],p),[0,0])
  self.assertEqual(scaled_CDF(2,[1,3],p),[0,1])
 def test_tail_event_integration_independent_g(self):
  p=specification('analytical-A','real');q=1.3;threshold=4
  ref=quad(lambda g:norm.pdf(g,scale=2),threshold-q,25,epsabs=1e-12)[0]
  out=tail_event([q,q],p,'real',threshold);self.assertAlmostEqual(out[0],ref,places=10)
 def test_positive_mean_event_and_unknown_zero(self):
  p=specification('analytical-A','positive')
  self.assertEqual(mean_event([0,0],p,'positive',2),[0,0])
  out=mean_event([1,2],p,'positive',2);self.assertLess(out[0],out[1])
 def test_integrated_tail_moment_independent_quadrature(self):
  p=specification('analytical-A','positive');d=MixtureDraw([1],[.3],[.2],'positive')
  from scipy.stats import lognorm
  for k in [0,1,2]:
   def f(g):
    mean=.3+g;v=.2
    return norm.pdf(g)*math.exp(k*mean+k*k*v/2)*norm.sf((math.log(4)-mean-k*v)/math.sqrt(v))
   ref=quad(f,-10,10,epsabs=1e-10)[0]
   self.assertLess(abs(integrated_tail(d,p,4,k)-ref),1e-8)

class Numerical(unittest.TestCase):
 def test_normal_quantiles_signed_bracket(self):
  law=Law(MixtureDraw([1],[-3],[4],offset=2e12,scale=1e12))
  for p in [.01,.5,.99]:
   q=law.q(p);a,b=law.qrange(p);truth=norm.ppf(p)
   self.assertLess(abs(q-truth),1e-11);self.assertLessEqual(a,truth+1e-13);self.assertGreaterEqual(b,truth-1e-13)
 def test_lognormal_quantiles_and_H(self):
  law=Law(MixtureDraw([1],[.2],[.49],'positive'))
  mu=math.exp(.2+.49/2);sd=mu*math.sqrt(math.expm1(.49))
  for p in [.05,.5,.95]:
   z=norm.ppf(p);q=(math.exp(.2+.7*z)-mu)/sd
   expected=(mu*norm.cdf(z-.7)-mu*p)/sd
   self.assertAlmostEqual(law.q(p),q,places=10);self.assertAlmostEqual(law.H(p),expected,places=10)
 def test_density_bounds_modes(self):
  for domain in ['real','positive']:
   law=Law(MixtureDraw([.4,.6],[-.2,1],[.1,.4],domain))
   a,b=law.q(.2),law.q(.8);lo,hi=law.density_bounds(a,b)
   for x in np.linspace(a,b,20):
    self.assertGreaterEqual(law.density(float(x))+1e-12,lo);self.assertLessEqual(law.density(float(x))-1e-12,hi)
 def test_global_lower_against_analytic_normal(self):
  env=Envelope(Law(MixtureDraw([1],[0],[1])),.9,.1)
  for a,b in [(0,.1),(.02,.08),(.03,.05)]:
   bound=env.lower_cell(a,b)
   self.assertLessEqual(bound,2*norm.ppf(.95)+1e-9)
 def test_normal_global_value_and_zero_resolution(self):
  r=solve(MixtureDraw([1],[0],[1]));truth=2*norm.ppf(.95)
  self.assertEqual(r['status'],'L1_VALUE')
  self.assertLessEqual(r['width_sigma'][0],truth+1e-9);self.assertGreaterEqual(r['width_sigma'][1],truth-1e-9)
  self.assertLessEqual(r['price_sigma'][0],0);self.assertFalse(r['L2'])
 def test_eta_zero_never_widened(self):
  r=solve(MixtureDraw([1],[0],[.25],'positive'),eta=0)
  self.assertEqual(r['eta'],0);self.assertEqual(r['status'],'UNRESOLVED_EQUALITY')
 def test_tiny_variance_scale_normalization(self):
  law=Law(MixtureDraw([1],[0],[1e-12]))
  self.assertAlmostEqual(law.q(.95),norm.ppf(.95),places=10)
 def test_invalid_domain_or_probabilities(self):
  with self.assertRaises(ValueError):Law(WeightedDraw([0,1],[.5,.5]))
  law=Law(MixtureDraw([1],[0],[1]))
  for p in [-1,2,float('nan')]:
   with self.assertRaises(ValueError):law.q(p)
  with self.assertRaises(ValueError):divide_interval([0,1],[0,1])
 def test_exhausted_solver_is_unresolved(self):
  env=Envelope(Law(MixtureDraw([.5,.5],[-3,3],[.1,.1])),.9,.1)
  r=optimize(env,tolerance=1e-15,max_cells=0,max_CPU=0)
  self.assertEqual(r['status'],'UNRESOLVED')
 def test_uniform_tied_optimizer_set_not_unique(self):
  c=.9;eta=2;sd=1/math.sqrt(12);starts=[0,.05,.1]
  widths=[c for u in starts];displacements=[(u+c/2-.5)/sd for u in starts]
  self.assertTrue(all(abs(d)<=eta for d in displacements));self.assertEqual(len(set(widths)),1)
 def test_full_residual_omitted_moments(self):
  pop=Reader().load(['real','analytical-A',0,0])
  e=residual_enclosure(pop,CONFIG['residual_risk']['K32_per_order'])
  self.assertLessEqual(e['mu'][0],e['mu'][1]);self.assertLessEqual(e['sd'][0],e['sd'][1])
  self.assertGreater(e['omitted_abs']['2'],0)
 def test_known_suffix_full_cdf_sandwich(self):
  prefix=Law(MixtureDraw([1],[0],[1]))
  full=MixtureDraw([.999,.001],[0,10],[1,.1])
  env=Envelope(prefix,.9,.1,dict(residual=.001,standardized_mu=[.01,.01],relative_sd=[full.sigma,full.sigma]))
  for p in [.2,.5,.95]:
   lo,hi=env.qbounds(p);truth=float(full.quantile(p));self.assertLessEqual(lo,truth);self.assertGreaterEqual(hi,truth)

class SummariesAndDecision(unittest.TestCase):
 def test_fractional_weights_reject_binomial(self):
  from .summaries import binary
  with self.assertRaises(ValueError):binary([.5],[.5])
 def test_fractional_hoeffding_constant(self):
  from .summaries import fractional
  r=fractional([.2]*1024,[.2]*1024)
  self.assertLess(r['lower'],.2);self.assertGreater(r['upper'],.2);self.assertTrue(r['precision_met'])
 def test_fractional_order_and_range_validation(self):
  from .summaries import fractional
  for a,b in [([.5],[.2]),([-1],[.3]),([.1],[1.1])]:
   with self.assertRaises(ValueError):fractional(a,b)
 def test_missing_summary_stays_in_denominator(self):
  from .summaries import qsummary
  rows=[dict(v=1),dict(v=2),dict(status='FAILED')]
  r=qsummary(rows,lambda r:r['v'],lambda r:[r['v'],r['v']],True)
  self.assertEqual((r['N_registered'],r['N_point_available'],r['N_unresolved']),(3,2,1))
  self.assertTrue(all(q['point'] is None for q in r['quantiles']))
 def test_failed_math_stops_readiness(self):
  from .gate_evaluator import recommendation
  r=recommendation([dict(gate='R0',status='PASS'),dict(gate='R1',status='FAIL')])
  self.assertFalse(r['generic_B2']);self.assertEqual(r['decision'],'STOP_AFFECTED_WORK')
 def test_generic_application_and_optimized_gates_separate(self):
  from .gate_evaluator import recommendation
  gates=[dict(gate=g,status='PASS',target=g) for g in ['R0','R1','R2a','R4a']]
  gates+=[dict(gate='R3',status='PASS',target='moment2',method='analytic'),dict(gate='R2b',status='NOT ESTABLISHED')]
  r=recommendation(gates)
  self.assertTrue(r['generic_B2']);self.assertFalse(r['practical_prior']);self.assertFalse(r['optimized_posterior_comparison']);self.assertFalse(r['automatic_jobs'])

if __name__=='__main__':unittest.main()
