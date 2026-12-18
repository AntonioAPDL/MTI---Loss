"""Independent proof/summary/transport tests added without changing bank code."""
import math,time,unittest
import mpmath as mp
import numpy as np
from scipy.stats import norm
from .analysis import interval_row,mean_check
from .common import SOURCE,CONFIG,sha
from .population import Prefix
from .transport import affine,reflect
from .functionals import window,evaluate
from .prior import design_a,population_identities

class Postprocessing(unittest.TestCase):
 def test_failed_ratio_uses_entire_support_not_clipping(self):
  from .analysis import bounded_ratio
  bounds,point=bounded_ratio(1.0000000000000002,1.,1.0000000000000002)
  self.assertEqual(bounds,[0,1]);self.assertGreater(point,1)
 def test_registered_cdf_budget_quantile_refinement(self):
  from .quantile_review import review_mixture
  from ..distributions import MixtureDraw
  d=MixtureDraw([1],[.3],[.4]);rows,error=review_mixture(d,1e-15,[.01,.5,.99],CONFIG['quantile_CDF_atol'])
  self.assertLess(error,CONFIG['quantile_CDF_atol']/2)
  for q in [.01,.5,.99]:
   truth=.3+math.sqrt(.4)*norm.ppf(q);r=rows[str(q)]
   self.assertLessEqual(r['lower'],truth);self.assertGreaterEqual(r['upper'],truth)
 def test_stopping_constants_independent_zeta(self):
  with mp.workdps(60):
   for K in [4,16,32]:
    B=2*mp.mpf(2)**(-K)+mp.mpf(2)**(1-K)/(K-1)
    D=1+mp.mpf(2)**(1-K)+mp.mpf(2)**(2-K)/(K-2)
    self.assertGreaterEqual(B,mp.zeta(K)-1+mp.mpf(2)**(-K))
    self.assertGreaterEqual(D,mp.zeta(K-1))
 def test_joint_positive_affine_same_population(self):
  p=Prefix('positive','analytical-A','transport-software',0,fixture=True).extend(16)
  a=p.mixture();b=affine(p,4,3)
  self.assertEqual(b.loc.tolist(),p.theta)
  for q in [.01,.5,.99]:self.assertAlmostEqual(float(b.quantile(q)),4+3*float(a.quantile(q)),places=10)
  x,y=window(a,.04,.9),window(b,.04,.9)
  self.assertAlmostEqual(y['width'],3*x['width']);self.assertAlmostEqual(y['d'],x['d'])
 def test_joint_real_reflection_same_population(self):
  p=Prefix('real','analytical-A','transport-software',0,fixture=True).extend(16);r=reflect(p)
  self.assertEqual(r['global_center'],-p.g)
  for q in [.05,.5,.95]:self.assertAlmostEqual(float(r['mixture'].quantile(q)),-float(p.mixture().quantile(1-q)),places=10)
  with self.assertRaises(ValueError):reflect(Prefix('positive','fixed','transport-software',0,fixture=True).extend(8))
 def test_true_tail_variance_inside_independent_enclosure(self):
  r=.001;mu=.01;q2=.999+.1;variance=q2-mu*mu
  prob=norm.sf(2);first=norm.pdf(2);second=2*first+prob
  row=dict(status='REFINED_APPROXIMATION',domain='real',residual=r,prefix_raw=dict(mean=0,variance=1,sd=1,absolute_first=math.sqrt(2/math.pi),raw={'2':1,'4':3},within_variance=1,between_variance=0),residual_bounds=dict(omitted_abs_moments_upper={'1':.01,'2':.1,'4':10},mean_interval=[-.01,.01],second_interval=[.999,1.099],variance_interval=[.9989,1.099],sd_interval=[math.sqrt(.9989),math.sqrt(1.099)]),tail_queries=[dict(name='right_2',probability=prob,signed_first=first,absolute_first=first,raw_second=second,raw_second_share=second,centered_variance_share=second,absolute_first_share=first/math.sqrt(2/math.pi))])
  bounds,_=interval_row(row,'tail:right_2:centered_variance_share')
  truth=(.999*second+.1-2*mu*(.999*first+.01)+mu*mu*(.999*prob+r))/variance
  self.assertLessEqual(bounds[0],truth);self.assertGreaterEqual(bounds[1],truth)
 def test_mean_interval_includes_bias_and_uses_all_rows(self):
  r=dict(status='REFINED_APPROXIMATION',prior='analytical-A',domain='real',residual=0.,prefix_raw=dict(mean=1.,sd=1),residual_bounds=dict(mean_interval=[.99,1.01],omitted_abs_moments_upper={'1':.01,'2':.01,'4':.01}))
  out=mean_check([r]*20,'mean',0,5,.05)
  self.assertEqual(out['N'],20);self.assertGreater(out['bias_upper'],0)
  bad=dict(r,status='FAILED');out=mean_check([r,bad],'mean',0,5,.05);self.assertEqual(out['status'],'UNRESOLVED')
 def test_variance_decomposition_identity_independent(self):
  e=.01;delta=20
  mu=e*delta;second=(1-e)*1+e*(1+delta**2)
  self.assertAlmostEqual(second-mu**2,1+e*(1-e)*delta**2)
 def test_analytic_population_variance_real_not_predictive(self):
  r=population_identities(design_a('real'),'real')
  self.assertAlmostEqual(r['E_population_variance'],.37431192660550394,places=10)
  self.assertGreater(r['marginal_predictive_variance'],10*r['E_population_variance'])

if __name__=='__main__':unittest.main()
