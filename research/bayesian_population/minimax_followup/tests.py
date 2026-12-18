"""Independent oracles for the opt-in minimax and arithmetic extension."""
import json, math, unittest, itertools, time
from fractions import Fraction
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np
import mpmath as mp
from scipy.special import logsumexp
from scipy.integrate import quad
from scipy.stats import norm, invgamma
from . import theory as t, gamma as g, sampler as s
from .common import OUT, OLD, accounting, write_json
RUN=OUT/"validation"/str(time.time_ns());RUN.mkdir(parents=True,exist_ok=True)

def mp_mass(a,l,h):
 a,l,h=mp.mpf(a),mp.mpf(l),mp.mpf(h)
 return (mp.gammainc(a,l,mp.inf)-mp.gammainc(a,h,mp.inf)) if l>=a else (mp.gammainc(a,0,h)-mp.gammainc(a,0,l))
def mp_log(a,l,h):
 with mp.workdps(100):
  a,l,h=mp.mpf(a),mp.mpf(l),mp.mpf(h)
  return float(mp.log(mp_mass(a,l,h)/mp.gamma(a)))
def task(seed):
 c=s.Collapsed(np.array([-.4,.1,.7,1.]),'real',s.prior('fixed','real'),seed,0,True)
 for _ in range(12):c.step()
 return c.state()
class Theory(unittest.TestCase):
 def test_exact_thresholds(self):
  self.assertEqual(t.threshold('.9','.1'),Fraction(100,101));self.assertEqual(t.minimum_n('.9','.1','.05'),302)
  for c,e in [('.95','.5'),('.9','.1'),('.8','.5'),('.5','2')]:
   n=t.minimum_n(c,e,'.05');r=t.threshold(c,e)
   self.assertLessEqual(r**n,Fraction(1,20));self.assertGreater(r**(n-1),Fraction(1,20))
  self.assertEqual(t.minimum_n('.9',0,'.05'),math.inf);self.assertEqual(t.reliability('.9',0,100),0)
  self.assertEqual(t.minimum_n(Fraction(1,2),2,Fraction(1,8)),3)
 def test_anchor_and_atoms(self):
  L,U=t.anchored_interval([-1e308,1e308],-1e308);self.assertLess(L,0);self.assertGreater(U,0)
  self.assertEqual(t.lower_support_interval([2,5],0),(0,5))
  for probs in [[.2,.8],[.1,.2,.7]]:
   H=np.cumsum(probs)
   for rho in [.1,.3,.7,.9]:self.assertLessEqual(sum(p for p,h in zip(probs,H) if h<rho),rho+1e-15)
 def test_finite_moments_independent(self):
  # Compact and strictly positive smooth mixtures; numerical integrals of raw moments.
  from scipy.stats import uniform
  for law in [uniform(0,1),norm(0,1)]:
   e=.02;M=30.;remote=uniform(M,1) if law.dist.name=='uniform' else norm(M,1)
   I=(.1,.9);p=(1-e)*(law.cdf(I[1])-law.cdf(I[0]))+e*(remote.cdf(I[1])-remote.cdf(I[0]))
   density=lambda y:(1-e)*law.pdf(y)+e*remote.pdf(y)
   r=quad(lambda y:y*density(y),*I,epsabs=1e-13)[0]
   mu=(1-e)*law.mean()+e*remote.mean();V=(1-e)*law.var()+e*remote.var();D=remote.mean()-law.mean();sig=math.sqrt(V+e*(1-e)*D*D)
   b=quad(lambda y:y*law.pdf(y),*I)[0]/(law.cdf(I[1])-law.cdf(I[0]))-law.mean()
   self.assertAlmostEqual((r/p-mu)/sig,t.contamination(e,b,V,D),places=12)
 def test_degeneracies_derivative_nonmonotonic(self):
  self.assertEqual(t.separation_set('.1','1','2',0)['kind'],'singleton')
  self.assertEqual(t.separation_set(Fraction(1,2),1,2,1)['kind'],'right_halfline')
  self.assertEqual(t.separation_set(Fraction(1,2),0,2,1)['kind'],'all')
  self.assertTrue(t.separation_set('.1','0','0',0)['exclude_zero_variance_separation'])
  e=.01;b=-.04;V=.99/12+.01/1200;turn=e*V/(e*(1-e)*abs(b))
  vals=[abs(t.contamination(e,b,V,x)) for x in [.5,turn,20]]
  self.assertGreater(vals[1],vals[0]);self.assertGreater(vals[1],vals[2])
  for x in [.5,2.,20.]:
   num=(t.contamination(e,b,V,x+1e-5)-t.contamination(e,b,V,x-1e-5))/2e-5
   self.assertAlmostEqual(num,t.derivative(e,b,V,x),places=9)
 def test_scale_transport(self):
  from ..distributions import MixtureDraw
  d=MixtureDraw([.7,.3],[-.3,1.],[.2,.4],'positive',0,1)
  e=MixtureDraw(d.weights,d.loc,d.variance,'positive',-7,3)
  I=[.2,3.];a=d.closed_interval_stats(*I);b=e.closed_interval_stats(*(-7+3*np.array(I)))
  self.assertAlmostEqual(a['mass'],b['mass']);self.assertAlmostEqual(a['displacement']/d.sigma,b['displacement']/e.sigma)
class Geometry(unittest.TestCase):
 def test_enclosures_and_unresolved_targets(self):
  from .geometry import price_bounds,price_event,active_events,location_radius,probability_enclosure
  self.assertEqual(price_bounds((2,3),(1,2)),(0,2))
  self.assertEqual(price_event((0,1e-14)),'unresolved')
  self.assertEqual(price_event((0,1e-14),True),'zero')
  self.assertEqual(price_event((.1,1)),'positive')
  self.assertEqual(active_events((-.1000000000001,-.0999999999999),.1)['lower'],None)
  self.assertEqual(active_events((-.1000000000001,-.0999999999999),.1,lower_witness=True)['lower'],1)
  self.assertEqual(active_events((-.01,.01),.1)['interior'],1)
  self.assertIsNone(location_radius(.001,1));self.assertIsNone(location_radius(.001,1,outside_separation=.0001))
  self.assertAlmostEqual(location_radius(.001,1,outside_separation=1),math.sqrt(.001))
  self.assertEqual(probability_enclosure([0,1],[1,1]),(.5,1.))
 def test_saved_functional_enclosures(self):
  # Preserve all earlier unqualified outcomes; this is deterministic arithmetic
  # on the saved numerical error bars, not fresh posterior qualification.
  rows=[]
  for p in sorted((OLD/'scientific/cases').glob('*/prediction/DPM/functional/values.npz')):
   with np.load(p) as z:a=z['values'];b=z['price_error_bound']
   ok=np.isfinite(a).all(axis=2)&np.isfinite(b);price=a[:,:,4][ok];bound=b[ok]
   self.assertTrue((price>=0).all());self.assertTrue((bound>=0).all())
   lo=np.maximum(0,price-bound);hi=price+bound
   self.assertTrue((lo<=hi).all())
   rows.append(dict(case=p.parents[3].name,stored_draws=int(ok.size),finite_draws=int(ok.sum()),strictly_positive_lower_bounds=int((lo>0).sum()),zero_or_unresolved=int((lo==0).sum()),retrospectively_qualified=False))
  self.assertEqual(len(rows),172);self.assertEqual(sum(r.get('functional_available',False) for r in json.loads((OLD/'scientific/rows.json').read_text()) if r['model']=='DPM'),84);write_json(RUN/'saved-functional-enclosures.json',rows)
class Operations(unittest.TestCase):
 def test_reader_recovery_and_missing_child_charge(self):
  import tempfile
  from pathlib import Path
  from . import common,run_retrospective as rr
  from ..storage import seal
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp);d=root/'chunk';d.mkdir();(d/'data').write_text('saved fixture');seal(d,{})
   self.assertTrue(rr.completed(d));(d/'data').write_text('corrupt fixture')
   with self.assertRaises(Exception):rr.completed(d)
   with patch.object(common,'OUT',root),patch.object(rr,'OUT',root):
    rr.charge_unrecorded_failure('toy',set(),-9)
    self.assertEqual(sum(r['CPU_seconds'] for r in common.ledger()),600)
    common.charge('retrospective-v1-toy-0',2)
    rr.charge_unrecorded_failure('toy',set(),1)
    self.assertEqual(sum(r['CPU_seconds'] for r in common.ledger()),602)
class Gamma(unittest.TestCase):
 def test_registered_mass_ratio_quantiles(self):
  fixtures=json.loads((Path(__file__).parent/'fixtures/restricted-gamma-failures.json').read_text())['rows'];rows=[]
  domain=[(a,l,h) for a in [.1,.5,1,3,53,253,1000] for l,h in [(0.,.01),(.01,.011),(max(.01,a-.1),a+.1),(1000.,1000.1),(1000.,math.inf)]]
  domain += [(r['shape'],r['scale']/r['variance_max'],r['scale']/r['variance_min']) for r in fixtures]
  # Narrow intervals on both tails are separate from ordinary CDF subtraction.
  domain += [(.1,1e-8,1.000001e-8),(53.,.01,.01000001),(3.,1000.,1000.000001)]
  for a,l,h in domain:
   exact=mp_log(a,l,h);actual=g.log_mass(a,l,h);err=abs(exact-actual)
   self.assertLessEqual(err,1e-10,msg=str((a,l,h,actual,exact)))
   ratio=(g.log_mass(a+1,l,h)-actual)-(mp_log(a+1,l,h)-exact)
   self.assertLessEqual(abs(ratio),2e-10)
   errs=[];resolution_limited=[]
   for u in [.001,.01,.1,.5,.9,.99,.999]:
    x=g.conditional_quantile(a,l,h,u)
    with mp.workdps(100):
     cdf=float(mp_mass(a,l,x)/mp_mass(a,l,h))
    errs.append(abs(cdf-u))
    if errs[-1]>2e-10:
     # Do not relax the CDF target: distinguish unachievable coordinate
     # precision from a bad inverse by an independent adjacent-float bracket.
     with mp.workdps(100):
      cl=float(mp_mass(a,l,np.nextafter(x,-np.inf))/mp_mass(a,l,h));ch=float(mp_mass(a,l,np.nextafter(x,np.inf))/mp_mass(a,l,h))
     self.assertLessEqual(cl,u);self.assertGreaterEqual(ch,u)
     resolution_limited.append(dict(u=u,error=errs[-1],adjacent_CDF=[cl,ch],status='CDF_tolerance_NOT_MET_binary64_resolution'))
   rows.append(dict(shape=a,lo=l,hi=h if math.isfinite(h) else 'infinity',log_mass=actual,log_error=err,ratio_error=abs(ratio),max_conditional_CDF_error=max(errs),resolution_limited=resolution_limited))
  write_json(RUN/'gamma-oracles.json',dict(rows=rows,counts=g.COUNTS))
 def test_restricted_predictive_extreme_fixtures(self):
  rows=[];p=s.prior('fixed','real')
  for r in json.loads((Path(__file__).parent/'fixtures/restricted-gamma-failures.json').read_text())['rows']:
   x=np.load(OLD/'scientific/cases'/r['case']/'prediction/data.npy');logs=[];refs=[]
   for y in [x[:-1],x]:
    n=len(y);ss=float(y.sum());tt=float(y@y);logs.append(float(s.log_marginal(n,ss,tt,0,p)))
    with mp.workdps(100):
     k=mp.mpf(2+n);a=mp.mpf(3)+mp.mpf(n)/2;b=mp.mpf('.25')+(mp.mpf(tt)-mp.mpf(ss)**2/n)/2+mp.mpf(ss)**2/(n*k)
     ref=-mp.mpf(n)/2*mp.log(2*mp.pi)+mp.log(2/k)/2+3*mp.log(mp.mpf('.25'))-mp.loggamma(3)+mp.loggamma(a)-a*mp.log(b)+mp.log(mp_mass(a,b, b/mp.mpf('.0009'))/mp.gamma(a))-mp.log(mp_mass(3,mp.mpf('.25'),mp.mpf('.25')/mp.mpf('.0009'))/mp.gamma(3))
     refs.append(float(ref))
   error=abs((logs[1]-logs[0])-(refs[1]-refs[0]));self.assertLess(error,2e-10);rows.append(dict(case=r['case'],log_predictive=logs[1]-logs[0],absolute_error=error))
  write_json(RUN/'restricted-predictive-oracles.json',rows)
 def test_independent_density_quadrature(self):
  # Independent log-scaled physical-coordinate integral, not incomplete-Gamma identity.
  rows=[]
  for a,l,h in [(3.,.001,1.),(.5,.0001,.002),(53.,1618.0380029376959,1620.),(3.,1000.,1001.)]:
   with mp.workdps(100):
    aa,ll,hh=map(mp.mpf,(a,l,h));ref=mp.log(mp.quad(lambda x:mp.exp((aa-1)*mp.log(x)-x),[ll,hh]))-mp.loggamma(aa)
   err=abs(g.log_mass(a,l,h)-float(ref));self.assertLess(err,1e-10);rows.append(dict(shape=a,lo=l,hi=h,error=err))
  write_json(RUN/'gamma-density-quadrature.json',rows)
 def test_ordinary_parity_and_sampler_recovery(self):
  from ..engines import truncated_ig
  from ..extended_dpm import core
  p=s.prior('fixed','real');a=np.array([3.,5.,53.]);b=np.array([.25,1.,10.])
  for seed in range(8):
   np.testing.assert_array_equal(truncated_ig(np.random.default_rng(seed),a,b,p.variance_min,p.variance_max),g.truncated_ig(np.random.default_rng(seed),a,b,p.variance_min,p.variance_max))
  for sm in [False,True]:
   old=core.Collapsed([-.4,.1,.7,1.],'real',p,911,0,sm);new=s.Collapsed([-.4,.1,.7,1.],'real',p,911,0,sm)
   for _ in range(30):old.step();new.step()
   np.testing.assert_array_equal(old.labels,new.labels)
  for r in json.loads((Path(__file__).parent/'fixtures/restricted-gamma-failures.json').read_text())['rows']:
   x=np.load(OLD/'scientific/cases'/r['case']/'prediction/data.npy');c=s.Collapsed(x,r['domain'],p,715,0)
   self.assertTrue(math.isfinite(s.partition_log_target(c.x,c.labels,c.g,p)))
   c.step();self.assertTrue(math.isfinite(s.partition_log_target(c.x,c.labels,c.g,p)))
  c=s.Collapsed([-.4,.1,.7,1.],'real',p,44,0,True)
  for _ in range(10):c.step()
  d=s.Collapsed([-.4,.1,.7,1.],'real',p,44,0,True);d.restore(json.loads(json.dumps(c.state())))
  for _ in range(10):c.step();d.step()
  self.assertEqual(c.state(),d.state())
  seeds=[715,716,717,718];serial=list(map(task,seeds))
  with ProcessPoolExecutor(max_workers=4) as pool:parallel=list(pool.map(task,seeds))
  self.assertEqual(serial,parallel)
 def test_ported_independent_partition_and_variance_oracles(self):
  # Run existing independent density, exhaustive transition and reconstruction
  # oracles against the new kernel by replacing only the tested implementation.
  from ..extended_dpm import tests as old
  names=['test_marginal_quadrature','test_gibbs_exact_partition_stationarity','test_split_merge_exhaustive_detailed_balance','test_random_global_slice_independent_gaussian_variance_oracle','test_reconstructed_population_posterior_moment_oracle','test_checkpoint_prefix']
  with patch.multiple(old,log_marginal=s.log_marginal,partition_log_target=s.partition_log_target,split_proposal=s.split_proposal,Collapsed=s.Collapsed,Blocked=s.Blocked):
   for name in names:
    with self.subTest(oracle=name):getattr(old.Tests(name),name)()
if __name__=='__main__':
 with accounting('minimax-validation-'+str(time.time_ns())):
  suite=unittest.defaultTestLoader.loadTestsFromModule(__import__(__name__,fromlist=['x']))
  result=unittest.TextTestRunner(verbosity=2).run(suite)
  write_json(RUN/'new-test-verdict.json',dict(tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),passed=result.wasSuccessful()))
 if not result.wasSuccessful():raise SystemExit(1)
