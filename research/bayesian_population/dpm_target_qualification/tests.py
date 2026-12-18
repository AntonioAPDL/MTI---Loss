"""Deterministic independent oracles; these are not scientific validation data."""
import json,math,tempfile,unittest
from pathlib import Path
from fractions import Fraction as F
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import linprog
from scipy.stats import norm,lognorm,multivariate_normal,invgamma
from . import stability as s,residual as r,model as m,moments as t,gates,common
from .counterexamples import uniform_profile,exponential_profile

def deterministic_task(i):
 return str(s.w2_squared([0,i],[1,2],[1,i+2],[2,1]))

class Transport(unittest.TestCase):
 def test_transport_independent_LP(self):
  x=np.array([-2.,0.,3.]);y=np.array([-1.,1.,4.]);a=np.array([.25,.5,.25]);b=np.array([.5,.25,.25])
  A=np.zeros((6,9))
  for i in range(3):A[i,3*i:3*i+3]=1;A[3+i,i::3]=1
  lp=linprog(((x[:,None]-y)**2).ravel(),A_eq=A,b_eq=np.r_[a,b],bounds=(0,None),method='highs')
  self.assertTrue(lp.success);self.assertAlmostEqual(float(s.w2_squared(x,a,y,b)),lp.fun,places=12)
 def test_exact_metamorphic_laws(self):
  args=([0,2,5],[1,2,1],[-1,3],[2,3]);v=s.w2_squared(*args)
  self.assertEqual(v,s.w2_squared([5,0,2],[1,1,2],[3,-1],[3,2]))
  self.assertEqual(v,s.w2_squared([0,-2,-5],[1,2,1],[1,-3],[2,3]))
  self.assertEqual(9*v,s.w2_squared([7,13,22],[1,2,1],[4,16],[2,3]))
  self.assertEqual(s.window_mean([0,10],[1,1],F(1,4),F(1,2)),5)
 def test_projection_and_displacement(self):
  for x,y in [([-2,-1,0,1,3],[-3,0,1,2,4]),([0,0,0,1,10],[0,1,1,2,12])]:
   e=math.sqrt(float(s.w2_squared(x,[1]*5,y,[1]*5)))
   sx,sy=np.std(x),np.std(y);self.assertLessEqual(abs(sx-sy),e)
   for u in [F(0),F(1,10),F(1,5)]:
    c=F(4,5);dx=float(s.window_mean(x,[1]*5,u,c))-np.mean(x);dy=float(s.window_mean(y,[1]*5,u,c))-np.mean(y)
    self.assertLessEqual(abs(dx-dy),math.sqrt(float((1-c)/c))*e+1e-14)
    self.assertLessEqual(abs(dx/sx-dy/sy),s.displacement_bound(e,float(c),sx,sy)+1e-14)
  with self.assertRaises(ValueError):s.displacement_bound(1,.9,0,1)
 def test_conditional_location_and_failures(self):
  self.assertEqual(s.location_bound(.01,.01,.02,1,2,.001)['status'],'UNRESOLVED')
  z=s.location_bound(.01,.01,.02,1,2,1);self.assertAlmostEqual(z['radius'],.01+math.sqrt(.06))
  for args in [([],[],[1],[1]),([0],[0],[1],[1]),([math.inf],[1],[0],[1])]:
   with self.assertRaises(ValueError):s.w2_squared(*args)
 def test_uniform_ties_critical_discontinuity(self):
  base=uniform_profile(0);small=uniform_profile(1e-5)
  self.assertEqual(base['price'],0);self.assertGreater(small['price'],0)
  self.assertAlmostEqual(small['critical_allowance'],math.sqrt(3)*.1,places=5)
  self.assertLess(abs(small['width']-.9),1e-5);self.assertLess(base['selected_free_tilt'],0);self.assertGreater(small['selected_free_tilt'],0)
 def test_TV_is_insufficient(self):
  base=exponential_profile();self.assertGreater(base['price'],.1)
  moment=exponential_profile(1e-5,1/math.sqrt(1e-5));mean=exponential_profile(1e-5,1/1e-5)
  self.assertAlmostEqual(moment['SD'],math.sqrt(2),places=5)
  self.assertGreater(base['price']-moment['price'],.05)
  self.assertEqual(mean['price'],0);self.assertAlmostEqual(mean['mean'],2)

class Moments(unittest.TestCase):
 def test_partial_moments_independent_density(self):
  for domain in ['real','positive']:
   offset=-2.;scale=3.;loc=.2;v=.4
   law=norm(loc,math.sqrt(v)) if domain=='real' else lognorm(math.sqrt(v),scale=math.exp(loc))
   for L,U in [(-math.inf,math.inf),(-1.,4.),(3.,10.),(-5.,-3.)]:
    for k in range(5):
     actual=t.raw_interval(L,U,loc,v,k,domain,offset,scale)
     # Integrate standardized underlying variable, independently of recurrence.
     lo=(L-offset)/scale;hi=(U-offset)/scale
     if domain=='positive':lo=max(0.,lo);hi=max(0.,hi)
     expected=quad(lambda z:(offset+scale*z)**k*law.pdf(z),lo,hi,epsabs=1e-10,epsrel=1e-11,limit=200)[0] if hi>lo else 0.
     self.assertAlmostEqual(actual,expected,delta=2e-9*max(1,abs(expected)))
 def test_tail_mass_high_precision(self):
  with mp.workdps(80):
   expected=float((mp.erfc(mp.mpf(9)/mp.sqrt(2))-mp.erfc(mp.mpf('9.1')/mp.sqrt(2)))/2)
  self.assertAlmostEqual(t.probability(9,9.1)/expected,1,places=12)
 def test_variance_and_physical_units(self):
  for domain in ['real','positive']:
   a=t.mixture_moments([.7,.3],[-.3,1],[.2,.4],domain)
   b=t.mixture_moments([.3,.7],[1,-.3],[.4,.2],domain,-7,3)
   self.assertAlmostEqual(b['mean'],-7+3*a['mean']);self.assertAlmostEqual(b['variance'],9*a['variance'])
   self.assertAlmostEqual(a['variance'],a['within_variance']+a['between_variance'])
 def test_jacobian_and_transport(self):
  for domain,y in [('real',np.array([-.3,.7,2.])),('positive',np.array([.2,1.,5.]))]:
   p=m.design_a(domain);args=([.7,.3],[-.2,1.],[.2,.5],domain)
   a=m.mixture_loglikelihood(y,*args,p);b=m.mixture_loglikelihood(-7+3*y,*args,p.transformed(-7,3))
   self.assertAlmostEqual(b,a-len(y)*math.log(3),places=12)
   q=t.raw_interval(y[0],y[-1],.1,.3,0,domain);z=t.raw_interval(-7+3*y[0],-7+3*y[-1],.1,.3,0,domain,-7,3)
   self.assertAlmostEqual(q,z)
 def test_invalid_queries(self):
  with self.assertRaises(ValueError):t.raw_interval(2,1,0,1)
  with self.assertRaises(ValueError):m.mixture_loglikelihood([0],[1],[0],[1],'positive',m.design_a('positive'))

class Hierarchy(unittest.TestCase):
 def test_enumerated_partition_conditionals_and_balance(self):
  from . import partitions as e
  x=np.array([-.7,-.2,.4,1.1]);p=m.design_a('real');g=.2
  keys,prob=e.target(x,g,p);self.assertEqual(len(keys),15)
  transition=np.zeros((15,15))
  for j,key in enumerate(keys):
   for i in range(4):
    dest,pr=e.conditional(x,key,i,g,p)
    exact=np.array([prob[keys.index(k)] for k in dest]);exact/=exact.sum()
    np.testing.assert_allclose(pr,exact,rtol=2e-13,atol=1e-15)
    for k,value in zip(dest,pr):transition[j,keys.index(k)]+=value/4
  np.testing.assert_allclose(transition.sum(axis=1),1,rtol=0,atol=1e-14)
  np.testing.assert_allclose(prob@transition,prob,rtol=2e-13,atol=1e-15)
  flow=prob[:,None]*transition;np.testing.assert_allclose(flow,flow.T,rtol=3e-13,atol=1e-15)
  # This verifies mathematical random-scan transitions, not mixing of a fitter.
 def test_partition_limits_empty_and_relabeling(self):
  from . import partitions as e
  p=m.design_a('real')
  self.assertEqual(e.partitions(0),[()]);self.assertEqual(e.log_target([],[],0,p),0.)
  self.assertEqual(e.log_target([0,1],[0,0],0,p),e.log_target([0,1],[7,7],0,p))
  with self.assertRaises(ValueError):e.partitions(9)
 def test_restricted_prior_normalization(self):
  for domain in ['real','positive']:
   p=m.design_a(domain);a,b=p.variance_shape,p.variance_scale
   z=math.exp(m.log_z(a,b,p));value=quad(lambda v:invgamma.pdf(v,a,scale=b),0,p.variance_max,epsabs=1e-12)[0]
   self.assertAlmostEqual(value,z,places=12);self.assertEqual(m.log_cluster([],0,p),0)
 def test_cluster_independent_multinormal_quadrature(self):
  x=np.array([-.4,.1,.8]);g=.3;p=m.design_a('real');n=len(x)
  covariance=np.eye(n)+np.ones((n,n))/p.mean_precision
  Z=math.exp(m.log_z(p.variance_shape,p.variance_scale,p))
  independent=quad(lambda v:multivariate_normal.pdf(x,mean=np.full(n,g),cov=v*covariance)*invgamma.pdf(v,p.variance_shape,scale=p.variance_scale)/Z,0,p.variance_max,epsabs=1e-13,epsrel=1e-12)[0]
  self.assertAlmostEqual(math.log(independent),m.log_cluster(x,g,p),places=11)
 def test_positive_moments_independent_mpmath(self):
  p=m.design_a('positive')
  for occupied in [None,[-.4,.2,.7]]:
   for order in [1,2,4]:
    if occupied is None:k=p.mean_precision;loc=p.center;a=p.variance_shape;b=p.variance_scale;extra=order**2*p.global_sd**2/2
    else:k,loc,a,b=m.cluster_posterior(occupied,.3,p);extra=0
    with mp.workdps(60):
     a,b,k,loc=map(mp.mpf,(a,b,k,loc));vmax=mp.mpf(p.variance_max)
     f=lambda v:v**(-a-1)*mp.exp(-b/v)
     den=mp.quad(f,[0,vmax/4,vmax]);num=mp.quad(lambda v:f(v)*mp.exp(order*loc+mp.mpf(order)**2*v*(1+1/k)/2+extra),[0,vmax/4,vmax])
     exact=float(mp.log(num/den))
    actual=m.log_positive_predictive_moment(order,p,None if occupied is None else .3,occupied)
    self.assertAlmostEqual(actual,exact,places=10)
 def test_variance_inverse_CDF_open_lower(self):
  p=m.design_a('positive');a,b=4.5,.8;Z=invgamma.cdf(p.variance_max,a,scale=b)
  for u in [.001,.1,.5,.9,.999]:
   v=m.conditional_variance_quantile(a,b,p,u)
   self.assertGreater(v,0);self.assertLessEqual(v,p.variance_max)
   self.assertAlmostEqual(invgamma.cdf(v,a,scale=b)/Z,u,places=11)
 def test_variance_floor_support_obstructions(self):
  v=.01
  d=t.mixture_moments([.2,.8],[-.1,.2],[v,.2],'positive')
  self.assertGreaterEqual(d['variance']/d['mean']**2,math.expm1(v)-1e-14)
  self.assertGreaterEqual(t.mixture_moments([.2,.8],[-1,1],[v,.2])['variance'],v)
  self.assertEqual(m.design_a('real').variance_min,0)
 def test_predictive_affine_moments(self):
  p=m.design_a('positive');q=p.transformed(2,3)
  self.assertAlmostEqual(m.physical_positive_moment(2,q),4+12*m.physical_positive_moment(1,p)+9*m.physical_positive_moment(2,p))

class Residual(unittest.TestCase):
 def test_exact_enclosures_true_finite_law(self):
  # G has masses .5 at -1 and 1. R is the atom at 10, r=.01.
  rec=r.enclose(dict(mass=(1,1),first=(0,0),mean=(0,0),second=(1,1)),'.01','.1','1')
  mu=F(1,10);second=F(199,100);var=second-mu*mu
  for key,v in [('mass',F(99,100)),('first',F(0)),('mean',mu),('second',second),('variance',var),('retained_mean',F(0)),('raw_displacement',-mu)]:
   self.assertLessEqual(rec[key][0],v);self.assertGreaterEqual(rec[key][1],v)
  actual=s.w2_squared([-1,1],[1,1],[-1,1,10],[F(99,200),F(99,200),F(1,100)])
  self.assertLessEqual(actual,rec['w2_squared_upper']);self.assertLess(rec['mass'][0],1)
 def test_zero_mass_and_boundary_ties(self):
  rec=r.enclose(dict(mass=(0,0),first=(0,0),mean=(0,0),second=(1,1)),'.01','.1','1')
  self.assertIsNone(rec['retained_mean']);self.assertFalse(rec['success_lower']);self.assertFalse(rec['success_upper'])
  rec=r.enclose(dict(mass=('.9','.9'),first=(0,0),mean=(0,0),second=(1,1)),0,0,0)
  self.assertTrue(rec['success_lower']);self.assertTrue(rec['success_upper'])
 def test_invalid_enclosures(self):
  with self.assertRaises(ValueError):r.enclose(dict(mass=(1,0)),0,0,0)
  self.assertEqual(r.square_interval((-2,1)),(0,4))

class Operations(unittest.TestCase):
 def test_scope_gates(self):
  for phase in gates.STOCHASTIC:
   with self.assertRaises(gates.ScopeDenied):gates.require_phase(phase)
  self.assertTrue(gates.require_phase('engineering'))
 def test_hash_status_and_partial_gates(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'gate.json';p.write_text('{"status":"PASS"}');digest=common.sha(p)
   self.assertTrue(gates.require_phase('engineering',[(p,digest)]))
   p.write_text('{"status":"FAIL"}')
   with self.assertRaises(RuntimeError):gates.require_phase('engineering',[(p,common.sha(p))])
   with self.assertRaises(RuntimeError):gates.require_phase('engineering',[(p,digest)])
   p.write_text('{')
   with self.assertRaises(json.JSONDecodeError):gates.require_phase('engineering',[(p,common.sha(p))])
 def test_budget_deduplication_and_atomic_status(self):
  with tempfile.TemporaryDirectory() as d,patch.object(common,'OUT',Path(d)),patch.object(gates,'OUT',Path(d)),patch.object(common,'CAP',5):
   common.charge('a',3)
   with self.assertRaises(RuntimeError):common.charge('a',1)
   with self.assertRaises(RuntimeError):common.charge('b',3)
   common.charge('b',2);state=gates.status(complete=True)
   self.assertTrue(state['complete']);self.assertEqual(state['scientific_datasets'],0)
   self.assertFalse((Path(d)/'STATUS.json.part').exists())
 def test_serial_process_parity(self):
  expected=list(map(deterministic_task,range(8)))
  with ProcessPoolExecutor(max_workers=2) as pool:actual=list(pool.map(deterministic_task,range(8)))
  self.assertEqual(actual,expected)

if __name__=='__main__':unittest.main()
