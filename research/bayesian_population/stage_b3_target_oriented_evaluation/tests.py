"""Focused progression, source reuse, schedules and reference regression."""
import copy,math,tempfile,time,unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.stats import kstest
from .common import OUT,configuration
from .science import require,bb_reference
from .calibration import ks_bounds
from .study import validate_spec,stop_after,can_start,chain
from .diagnostics import localize,FULL,LINEAR

class Tests(unittest.TestCase):
 def test_local_warning_does_not_block_scientific_execution(self):
  for phase in ['SBC','mechanism']:require(dict(systemic_correctness='PASS',resource_safety='PASS',R2='UNRESOLVED',R3='FAIL'),phase)
 def test_systemic_invalidity_and_unsafe_resources_block(self):
  for gates in [{},dict(systemic_correctness='FAIL',resource_safety='PASS'),dict(systemic_correctness='PASS',resource_safety='FAIL')]:
   with self.assertRaises(RuntimeError):require(gates,'mechanism')
  with self.assertRaises(ValueError):require({},'invented')
 def test_SBC_fixed_length_not_mean_or_g_driven(self):
  for status in ['QUALIFIED','UNRESOLVED']:
   self.assertFalse(stop_after(dict(phase='SBC'),1024,dict(status=status)))
   self.assertFalse(stop_after(dict(phase='SBC'),2048,dict(status=status)))
   self.assertTrue(stop_after(dict(phase='SBC'),3072,dict(status=status)))
 def test_mechanism_local_stopping_and_maximum(self):
  self.assertTrue(stop_after(dict(phase='mechanism'),1024,dict(status='QUALIFIED')))
  self.assertFalse(stop_after(dict(phase='mechanism'),1024,dict(status='UNRESOLVED')))
  self.assertTrue(stop_after(dict(phase='mechanism'),3072,dict(status='UNRESOLVED')))
 def test_64h_plan_is_not_hard_ceiling(self):
  c=configuration();self.assertTrue(can_start(65*3600,0,1000,c));self.assertFalse(can_start(79*3600,0,1000,c));self.assertEqual(c['budget']['initial_CPU_seconds'],4*3600)
 def test_outstanding_reservations_and_delivery_protected(self):
  c=configuration();self.assertFalse(can_start(50*3600,25*3600,1000,c));self.assertTrue(can_start(50*3600,10*3600,1000,c))
 def test_rank_eligibility_does_not_require_mean_or_CDF(self):
  from .analysis import rank_eligibility
  q=dict(rows=[dict(variable='draw0_M2',status='QUALIFIED'),dict(variable='RB0_M2',status='IMPRECISE'),dict(variable='CDF0_M2_0.5',status='IMPRECISE')])
  self.assertTrue(rank_eligibility(q,'M2')[0]);q['rows'][0]['status']='MIXING_UNRESOLVED';self.assertFalse(rank_eligibility(q,'M2')[0])
 def test_missing_rank_extrema_and_full_denominator(self):
  for a in [[[0,1]]*32,[[.4,.4]]*31+[[0,1]]]:
   r=ks_bounds(a);self.assertLessEqual(r['D_lower'],r['D_upper']);self.assertGreaterEqual(r['p_upper'],r['p_lower'])
  self.assertEqual(ks_bounds([[0,1]]*32)['D_upper'],1)
 def test_KS_bounds_independent_grid_and_left_limits(self):
  import itertools
  intervals=[[.1,.3],[.2,.7],[.6,.9]];r=ks_bounds(intervals);D=[kstest(v,'uniform').statistic for v in itertools.product(*[np.linspace(a,b,7) for a,b in intervals])];self.assertLessEqual(r['D_lower'],min(D)+1e-12);self.assertAlmostEqual(r['D_upper'],max(D))
 def test_BB_action_specific_exact_expectations(self):
  from . import science
  root=OUT/'tests'/('BB-action-'+str(time.time_ns()));root.mkdir(parents=True);cfg=copy.deepcopy(configuration());cfg['mechanisms']['BB_checkpoints']=[16,32,64]
  spec=dict(id='software',data=[-2.,-1.,0.,1.,2.],domain='real',cell='body-only',replicate=999,threshold=1.,actions=[[-2.,-.5],[-2.,2.]])
  with patch.object(science,'OUT',root):r=bb_reference(spec,cfg)
  self.assertEqual(r['rows'][0]['means']['content'],.4);self.assertEqual(r['rows'][1]['means']['content'],1.)
  self.assertEqual(r['rows'][0]['means']['A'],-.6);self.assertEqual(r['rows'][1]['means']['A'],0.)
 def test_ordinary_metadata_guard_and_explicit_oracle(self):
  s=dict(id='test',domain='real',phase='mechanism',n=2,data=[0.,1.])
  for k in ['labels','truth','true_parameters']:
   with self.assertRaises(ValueError):validate_spec(dict(s,**{k:[]}))
  validate_spec(dict(s,oracle=True,oracle_labels=[0,1]))
 def test_new_stage_checkpoint_resume_exact(self):
  from . import study
  c=copy.deepcopy(configuration());c['sampler'].update(warmup=4,stride=2,chunk_states=2);spec=dict(id='B3-TEST-'+str(time.time_ns()),domain='real',phase='SBC',n=4,data=[-.3,0.,.2,1.4],threshold=1.,actions=[[-1.,2.]],with_score=True)
  root=OUT/'tests'/spec['id'];root.mkdir(parents=True)
  with patch.object(study,'OUT',root/'resume'):chain(spec,0,4,c);a=chain(spec,0,8,c)
  with patch.object(study,'OUT',root/'full'):b=chain(spec,0,8,c)
  for key in a:np.testing.assert_array_equal(a[key],b[key])
 def test_known_prior_remains_identical(self):
  from ..dpm_target_qualification.model import design_a
  for d in ['real','positive']:
   p=design_a(d);self.assertEqual((p.alpha,p.variance_shape,p.variance_scale,p.mean_precision),(1.,3.,.25,.25))
 def test_g_mean_precision_descriptive_not_target_gate(self):
  from . import diagnostics as d
  from ..engines import generator
  cfg=configuration();rng=generator(789);raw=rng.normal(size=(4,1024,4,1,len(FULL)));raw[:,:,:,:,10:12]=1;rb=rng.normal(size=(4,1024,1,7));state=rng.normal(size=(4,1024,3))
  def fake(values,names,path):return dict(method='software',variables=[dict(variable=n,mean=float(values[:,:,i].mean()),sd=1.,rhat=1.,ess_bulk=1000.,ess_tail=1000.,mcse_mean=.05 if n=='state_g' else .0001) for i,n in enumerate(names)])
  with patch.object(d,'assess',fake):r=d.diagnostics(dict(raw=raw,RB=rb,state=state),dict(phase='SBC',with_score=True),cfg,OUT/'tests'/'mock-no-files')
  self.assertEqual(r['status'],'QUALIFIED');g=next(row for row in r['rows'] if row['variable']=='state_g');self.assertFalse(g['legacy_MCSE_benchmark_pass']);self.assertFalse(r['state_warning']);self.assertEqual(r['events'][0]['status'],'EVENT_UNRESOLVED')
  self.assertEqual(r['events'][0]['definite_successes'],4*1024*4);self.assertEqual(r['events'][0]['working_3MCSE_enclosure'],[0.,1.])
 def test_mixing_failure_stays_local_and_unqualified(self):
  from .analysis import rank_eligibility
  self.assertFalse(rank_eligibility(dict(rows=[dict(variable='draw0_mu',status='MIXING_UNRESOLVED')]),'mu')[0])
  require(dict(systemic_correctness='PASS',resource_safety='PASS'),'mechanism')
