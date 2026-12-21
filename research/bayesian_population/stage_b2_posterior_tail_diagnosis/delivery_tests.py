"""Execution/storage and independent generative fixtures; no scientific panels."""
import json,math,time,unittest
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm,lognorm
from .common import OUT,write
from .calibration import prior_atom
from .oracles import partitions
from .fixtures import coordinates,truth_linear
from ..engines import generator
from ..dpm_target_qualification.model import design_a

class Tests(unittest.TestCase):
 def test_CRPlaw_independent_EPPF(self):
  for labels in partitions(4):
   counts=[1];probability=Fraction(1)
   for i,label in enumerate(labels[1:],1):
    if label==len(counts):probability*=Fraction(1,i+1);counts.append(1)
    else:probability*=Fraction(counts[label],i+1);counts[label]+=1
   expected=Fraction(math.prod(math.factorial(n-1) for n in counts),math.factorial(4));self.assertEqual(probability,expected)
 def test_independent_prior_atom_variance(self):
  from scipy.special import gammaincc
  p=design_a('positive');rng=generator(8401902);atoms=np.array([prior_atom(rng,p,0.) for _ in range(6000)]);v=atoms[:,1]
  expected=p.variance_scale/(p.variance_shape-1)*gammaincc(p.variance_shape-1,p.variance_scale/p.variance_max)/gammaincc(p.variance_shape,p.variance_scale/p.variance_max)
  self.assertLess(abs(v.mean()-expected),5*v.std()/math.sqrt(len(v)));self.assertLess(abs(atoms[:,0].mean()),5*atoms[:,0].std()/math.sqrt(len(v)))
 def test_mechanism_truth_independent_density(self):
  for domain in ['real','positive']:
   d=6. if domain=='real' else 2.5;law=dict(weights=[.99,.01],theta=[0.,d],variance=[1.,.25]);threshold,action=coordinates(domain,True);result=truth_linear(law,domain,threshold,action)
   a=norm(0,1) if domain=='real' else lognorm(s=1,scale=1);b=norm(d,.5) if domain=='real' else lognorm(s=.5,scale=math.exp(d));density=lambda y:.99*a.pdf(y)+.01*b.pdf(y)
   lower=-math.inf if domain=='real' else 0.
   for name,order,L,U in [('mu',1,lower,math.inf),('M2',2,lower,math.inf),('tail_mass',0,threshold,math.inf),('tail_M2',2,threshold,math.inf),('content',0,*action)]:
    expected=quad(lambda y:y**order*density(y),L,U,epsabs=1e-9,epsrel=1e-10,limit=250)[0];self.assertAlmostEqual(result[name],expected,delta=1e-8*max(1,abs(expected)))
 def test_missing_chain_rejected(self):
  from .study import assess
  with self.assertRaises(ValueError):assess(np.ones((3,10,19)),list(map(str,range(19))),OUT/'tests'/('missing-chain-'+str(time.time_ns())))
 def test_downstream_stops_before_truth_generation(self):
  from . import later
  with patch.object(later,'qualification',return_value=dict(status='UNRESOLVED',rows=[])),patch.object(later,'write') as output,patch('research.bayesian_population.stage_b2_posterior_tail_diagnosis.calibration.own_model') as generate:
   result=later.run('SBC');self.assertEqual(result['N_generated'],0);generate.assert_not_called()
 def test_atomic_JSON_scalars_and_rejected_object(self):
  path=OUT/'tests'/('atomic-JSON-'+str(time.time_ns())+'.json');write(path,dict(flag=np.bool_(True),count=np.int64(3)));self.assertEqual(json.loads(path.read_text()),dict(flag=True,count=3))
  bad=path.with_name(path.name+'-bad')
  with self.assertRaises(TypeError):write(bad,dict(value=object()))
  self.assertFalse(bad.exists())
  with self.assertRaises(FileExistsError):write(path,{})
 def test_checkpoint_orphan_receipt_recovery(self):
  from . import study
  folder=OUT/'tests'/('orphan-'+str(time.time_ns()));folder.mkdir(parents=True);state=dict(iteration=2)
  with patch.object(study,'write',side_effect=KeyboardInterrupt):
   with self.assertRaises(KeyboardInterrupt):study.save_chunk(folder,[[1.,2.]],[[0,1]],state)
  self.assertTrue((folder/'chunk-2.npz').exists());self.assertFalse((folder/'chunk-2.json').exists())
  study.save_chunk(folder,[[1.,2.]],[[0,1]],state);self.assertTrue((folder/'chunk-2.json').exists())
 def test_ordinary_fitter_refuses_truth(self):
  from .study import validate_spec
  with self.assertRaises(ValueError):validate_spec(dict(truth={'mu':0}))
  with self.assertRaises(ValueError):validate_spec(dict(oracle_labels=[0,0]))
  validate_spec(dict(oracle_labels=[0,1],phase='mechanism',oracle=True))
 def test_atom_conditional_normal_and_IG_moments(self):
  from scipy.special import gammaincc
  from .posterior import Sampler
  z=np.array([-.3,0,.2,2.])
  for domain in ['real','positive']:
   sampler=Sampler(z if domain=='real' else np.exp(z),domain,901,0);sampler.labels=np.array([0,0,0,1]);sampler.g=.25;rng=generator(841901);normal=[];variance=[]
   p=sampler.p;counts=np.array([3.,1.]);means=np.array([z[:3].mean(),z[3]]);k=p.mean_precision+counts;M=(p.mean_precision*.25+counts*means)/k;A=p.variance_shape+counts/2;S=np.array([np.sum((z[:3]-means[0])**2),0.]);B=p.variance_scale+.5*(S+p.mean_precision*counts/k*(means-.25)**2)
   expected=B/(A-1)*gammaincc(A-1,B/p.variance_max)/gammaincc(A,B/p.variance_max)
   for _ in range(3000):
    n,t,v=sampler.atoms(rng);normal.extend((t-M)/np.sqrt(v/k));variance.append(v)
   normal=np.asarray(normal);variance=np.asarray(variance);self.assertLess(abs(normal.mean()),5/math.sqrt(len(normal)));self.assertLess(abs(normal.var()-1),.1)
   self.assertTrue((abs(variance.mean(axis=0)-expected)<5*variance.std(axis=0)/math.sqrt(len(variance))).all())
