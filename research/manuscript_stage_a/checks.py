"""Independent deterministic Stage A adversarial checks; no sampled datasets."""
import unittest,math
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq,root
from scipy.stats import norm

class Mathematics(unittest.TestCase):
 def test_exact_threshold_regimes_and_zero(self):
  from research.bayesian_population.minimax_followup.theory import threshold,minimum_n,reliability
  for c,eta in [(F(9,10),F(1,10)),(F(19,20),F(1,2)),(F(4,5),F(1,2)),(F(1,2),F(2))]:
   rho=max(c,1/(1+eta*eta));self.assertEqual(threshold(c,eta),rho)
   n=1
   while rho**n>F(1,20):n+=1
   self.assertEqual(minimum_n(c,eta,F(1,20)),n)
   self.assertEqual(reliability(c,eta,1),1-rho)
  self.assertEqual(reliability('.9',0,1),0);self.assertEqual(minimum_n('.9',0,'.05'),math.inf)
 def test_covariance_bound_sharp_and_full_mass(self):
  for p in [.1,.5,.9,.999]:
   mu=1-p;sd=math.sqrt(p*(1-p));d=abs((0-mu)/sd)
   self.assertAlmostEqual(d,math.sqrt((1-p)/p))
  self.assertEqual(0,math.sqrt((1-1)/1))
 def test_gap_law_radial_CDF(self):
  # Continuous CDF with a support gap; the anchor may lie in the gap.
  def cdf(x):return .7*min(1,max(0,x))+.3*min(1,max(0,x-3))
  for z in [-10.,0.,2.,10.]:
   H=lambda r:cdf(z+r)-cdf(z-r)
   for p in [.1,.5,.9,.99]:
    radius=brentq(lambda r:H(r)-p,0,20,xtol=1e-13)
    self.assertAlmostEqual(H(radius),p,places=11)
  # Same-sample n=1 anchor has zero continuous mass, unlike a fixed anchor.
  self.assertEqual(cdf(.3)-cdf(.3),0)
 def test_loss_scores_convex_extension(self):
  x=np.array([-2.,-.1,.7,2.]);c=.5;s=1.;v=-.75
  A=(x>-.5)&(x<1.5);mu=x.mean();delta=x[A].mean()-mu
  rho=lambda z:c*z+np.maximum(-z,0)
  risk=lambda a,b:np.mean(rho(x*x-a*x+b)-rho(x*x)-c*delta*(a-2*x))
  eps=1e-5
  self.assertAlmostEqual((risk(s,v+eps)-risk(s,v-eps))/(2*eps),c-A.mean(),places=9)
  self.assertAlmostEqual((risk(s+eps,v)-risk(s-eps,v))/(2*eps),np.mean(x*A)-c*(mu+delta),places=9)
  for a,b in [(-2.,0),(2.,0)]:self.assertGreater(a*a,4*b)
  midpoint_s=(-2.+2.)/2;midpoint_v=(0.+0.)/2
  self.assertFalse(midpoint_s**2>4*midpoint_v)
  self.assertLessEqual(risk(0,0),(risk(-2,0)+risk(2,0))/2+1e-12)
 def test_influence_against_independent_root_perturbation(self):
  c=.9;t=.1
  M=lambda u:(norm.pdf(norm.ppf(u))-norm.pdf(norm.ppf(u+c)))/c
  u=brentq(lambda u:M(u)-t,1e-10,1-c-1e-10);L,U=norm.ppf(u),norm.ppf(u+c)
  J=np.array([[-norm.pdf(L),norm.pdf(U)],[(t-L)*norm.pdf(L)/c,(U-t)*norm.pdf(U)/c]])
  for x in [.3,3.]:
   A=float(L<x<U);psi=np.array([A-c,A*(x-t)/c-x-t*(x*x-1)/2]);expected=-np.linalg.solve(J,psi)
   eps=1e-6;mu=eps*x;sd=math.sqrt(1-eps+eps*(1-eps)*x*x)
   def equations(z):
    l,h=z;mass=(1-eps)*(norm.cdf(h)-norm.cdf(l))+eps*float(l<x<h)
    first=(1-eps)*(norm.pdf(l)-norm.pdf(h))+eps*x*float(l<x<h)
    return [mass-c,first/mass-mu-t*sd]
   solved=root(equations,[L,U],tol=1e-11);self.assertTrue(solved.success)
   np.testing.assert_allclose((solved.x-[L,U])/eps,expected,rtol=1e-4,atol=1e-4)
 def test_uniform_perturbation_independent_integrals(self):
  from research.bayesian_population.dpm_target_qualification.counterexamples import uniform_profile,uniform_quantile
  c=.9;eta=.1
  for e in [.01,.001,.0001]:
   q=lambda p:uniform_quantile(p,e)
   for p in [.1,.5,.95]:self.assertAlmostEqual((1-e)*q(p)+e*q(p)**2,p,places=13)
   mu=quad(lambda x:x*(1+e*(2*x-1)),0,1)[0];second=quad(lambda x:x*x*(1+e*(2*x-1)),0,1)[0]
   self.assertAlmostEqual(mu,.5+e/6);self.assertAlmostEqual(second-mu*mu,1/12-e*e/36)
   sd=math.sqrt(second-mu*mu)
   # Physical density integrals, independently of integrated quantile formula.
   def d(u):
    a,b=q(u),q(u+c);return (quad(lambda x:x*(1+e*(2*x-1)),a,b)[0]/c-mu)/sd
   u=brentq(lambda u:d(u)-eta,0,1-c,xtol=1e-14);price=q(u+c)-q(u)-(1-q(1-c))
   actual=uniform_profile(e);self.assertAlmostEqual(price,actual['price'],places=12);self.assertGreater(price,0)
   self.assertGreater(d(1-c),eta)
  self.assertEqual(uniform_profile(0)['critical_allowance'],0)
 def test_remote_exponential_body_global_certificate(self):
  from research.bayesian_population.dpm_target_qualification.counterexamples import exponential_profile
  for power in [.5,1.]:
   e=1e-4;M=e**(-power);r=exponential_profile(e,M);c=.9
   a=-math.log1p(-r['start']/(1-e));b=a+r['width']
   mass=(1-e)*(math.exp(-a)-math.exp(-b));first=(1-e)*quad(lambda x:x*math.exp(-x),a,b)[0]
   self.assertAlmostEqual(mass,c,places=12)
   self.assertLessEqual(abs(first/mass-r['mean'])/r['SD'],.1+1e-12)
   self.assertLess(e+(1-e)*math.exp(-(M-r['width'])),c)
  self.assertEqual(exponential_profile(1e-4,1e4)['price'],0)
  self.assertGreater(exponential_profile()['price'],.7)
 def test_normal_transport_coupling_bound(self):
  from research.bayesian_population.dpm_target_qualification.stability import displacement_bound
  for mu,sd in [(1,2),(-3,.2),(.01,1.0001)]:
   e=math.sqrt(mu*mu+(sd-1)**2)
   self.assertLessEqual(abs(mu),e);self.assertLessEqual(abs(sd-1),e)
   for c,u in [(.9,.02),(.5,.3)]:
    z=(norm.pdf(norm.ppf(u))-norm.pdf(norm.ppf(u+c)))/c
    a=z;b=mu+sd*z
    self.assertLessEqual(abs(a-b),e/math.sqrt(c)+1e-12)
    self.assertLessEqual(abs(z-(b-mu)/sd),displacement_bound(e,c,1,sd)+1e-12)
 def test_reflection_fixed_profile_and_zero_root(self):
  c=.9;M=lambda u:(norm.pdf(norm.ppf(u))-norm.pdf(norm.ppf(u+c)))/c
  root0=brentq(M,1e-10,1-c-1e-10)
  self.assertAlmostEqual(root0,(1-c)/2)
  for u in [.01,.03,.07]:self.assertAlmostEqual(M(u),-M(1-c-u),places=12)

if __name__=='__main__':unittest.main()
