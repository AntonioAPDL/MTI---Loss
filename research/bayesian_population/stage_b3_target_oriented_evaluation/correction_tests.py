"""Counterexamples verified without scientific fit outcomes."""
import json,sys,unittest,copy
from pathlib import Path
HERE=Path(__file__).resolve().parent
if __package__:
 from .common import OUT,ROOT as WT
else:OUT=HERE;WT=OUT/'worktree';sys.path.insert(0,str(WT))
import numpy as np
from unittest.mock import patch
if __package__:
 from . import derived_analysis_correction_v3 as correction
else:
 import derived_analysis_correction_v3 as correction
from research.bayesian_population.stage_b3_target_oriented_evaluation.common import configuration,accounting,write,sha
from research.bayesian_population.stage_b3_target_oriented_evaluation.emissions import FULL
class Tests(unittest.TestCase):
 def test_severe_state_imprecision_claim_precedence_and_stop_invariance(self):
  q=dict(state_warning=True,severe_state_warning=True,rows=[dict(variable='RB0_M2',kind='expectation',limit=.02,mcse_mean=.03,status='IMPRECISE',constant=False,rhat=1.,ess_bulk=1000.,ess_tail=1000.,sd=1.,tail_ESS=True,chain_block_contrasts=dict(stable=True))]);r=correction.qualification(q)['rows'][0];self.assertEqual(r['status'],'MIXING_UNRESOLVED');self.assertEqual(r['mean_precision_status'],'IMPRECISE');self.assertFalse(r['status'].startswith('QUALIFIED'));self.assertEqual(q['rows'][0]['status'],'IMPRECISE')
  if __package__:
   from . import diagnostics as d
   rng=np.random.default_rng(782);raw=rng.normal(size=(4,64,4,1,len(FULL)));raw[:,:,:,:,10:12]=1;arrays=dict(raw=raw,RB=rng.normal(size=(4,64,1,7)),state=rng.normal(size=(4,64,3)))
   def fake(values,names,path):return dict(method='canonical severe-state counterexample',variables=[dict(variable=n,mean=float(values[:,:,i].mean()),sd=1.,rhat=1.1 if n=='state_g' else 1.,ess_bulk=1000.,ess_tail=1000.,mcse_mean=.03 if n=='RB0_M2' else .0001) for i,n in enumerate(names)])
   with patch.object(d,'assess',fake):actual=d.diagnostics(arrays,dict(phase='SBC',with_score=True),configuration(),OUT/'tests'/'canonical-state-no-files')
   row=next(v for v in actual['rows'] if v['variable']=='RB0_M2');self.assertEqual(row['status'],'MIXING_UNRESOLVED');self.assertEqual(row['mean_precision_status'],'IMPRECISE')
 def test_unbounded_displacement_retains_rank_set_and_unrelated_targets(self):
  if __package__:
   from .calibration import rank_records as canonical_rank_records
   self.assertIs(canonical_rank_records,correction.rank_records)
  cfg=configuration();rng=np.random.default_rng(777);raw=rng.normal(size=(4,1024,1,1,len(FULL)));errors=np.zeros((4,1024,1,5));truth=dict(bounds={name:[0.,0.] for name in cfg['SBC']['targets']});spec=dict(domain='real',replicate=900001)
  def enclosure(v,e):return {name:([-np.inf,np.inf] if name=='displacement' else [float(v[FULL.index(name)])]*2) for name in cfg['SBC']['targets']}
  with patch.object(correction,'enclosures',enclosure):r=correction.rank_records(dict(raw=raw,errors=errors),truth,spec,cfg)
  d=next(v for v in r['rows'] if v['target']=='displacement');self.assertEqual(d['rank'],[0,32]);self.assertEqual(len(d['numerical_unbounded_draws']),32);self.assertTrue(d['ambiguous']);self.assertEqual(len(r['rows']),8);json.dumps(r,allow_nan=False)
 def test_NaN_is_invalid_not_qualified_finite_rank(self):
  cfg=configuration();rng=np.random.default_rng(778);raw=rng.normal(size=(4,1024,1,1,len(FULL)));errors=np.zeros((4,1024,1,5));truth=dict(bounds={name:[0.,0.] for name in cfg['SBC']['targets']});spec=dict(domain='positive',replicate=900002)
  def enclosure(v,e):return {name:([np.nan,np.nan] if name=='M2' else [float(v[FULL.index(name)])]*2) for name in cfg['SBC']['targets']}
  with patch.object(correction,'enclosures',enclosure):r=correction.rank_records(dict(raw=raw,errors=errors),truth,spec,cfg)
  d=next(v for v in r['rows'] if v['target']=='M2');self.assertTrue(d['numerical_invalid']);self.assertEqual(d['rank'],[0,32]);self.assertEqual(d['rank_numerical_status'],'NUMERICAL_UNRESOLVED');json.dumps(r,allow_nan=False)
 def test_distribution_medians_do_not_require_raw_mean_precision(self):
  from research.bayesian_population.stage_b3_target_oriented_evaluation.diagnostics import contrasts
  cfg=configuration();rng=np.random.default_rng(779);raw=rng.normal(1,.05,size=(4,3072,1,1,len(FULL)));raw[0,1200,0,0,FULL.index('M2')]=1e6;x=raw[:,:,0,0,FULL.index('M2')]
  self.assertFalse(contrasts(x,.1*float(np.std(x)))['stable'])
  q=dict(state_warning=True,severe_state_warning=False,rows=[dict(variable='draw0_M2',kind='distribution',constant=False,rhat=1.,ess_bulk=1000.,ess_tail=1000.,status='MIXING_UNRESOLVED')]);good,status,proof=correction.rank_qualification(q,'M2',dict(raw=raw));self.assertTrue(good);self.assertEqual(status,'QUALIFIED_TARGET_WITH_STATE_WARNING');self.assertTrue(proof['stable'])
 def test_distribution_median_drift_cannot_pass_state_exception(self):
  rng=np.random.default_rng(780);raw=rng.normal(size=(4,3072,1,1,len(FULL)));raw[0,:,:,0,FULL.index('mu')]+=2
  q=dict(state_warning=True,severe_state_warning=False,rows=[dict(variable='draw0_mu',kind='distribution',constant=False,rhat=1.,ess_bulk=1000.,ess_tail=1000.,status='QUALIFIED')]);good,status,proof=correction.rank_qualification(q,'mu',dict(raw=raw));self.assertFalse(good);self.assertEqual(status,'MIXING_UNRESOLVED')
 def test_event_direct_mean_ESS_not_rank_bulk_ESS(self):
  r=dict(kind='event',limit=.005,mcse_mean=.004,sd=.05,rhat=1.,ess_bulk=1000.,ess_tail=1000.,tail_ESS=False,constant=False,status='QUALIFIED',chain_block_contrasts=dict(stable=True));q=dict(state_warning=False,severe_state_warning=False,rows=[dict(r,variable='event0_q_lower'),dict(r,variable='event0_q_upper')],events=[dict(action=0,status='QUALIFIED',lower=.99,upper=.99,ambiguity=0.)]);v=correction.qualification(q);self.assertAlmostEqual(v['events'][0]['direct_mean_ESS_lower'],156.25);self.assertEqual(v['events'][0]['status'],'EVENT_UNRESOLVED');self.assertEqual(v['events'][0]['working_3MCSE_enclosure'],[0.,1.]);self.assertEqual(v['events'][0]['lower'],.99)
  if __package__:
   from . import diagnostics as d
   rng=np.random.default_rng(781);raw=rng.normal(size=(4,64,4,1,len(FULL)));raw[:,:,:,:,10:12]=1;raw[0,0,0,0,10:12]=0;arrays=dict(raw=raw,RB=rng.normal(size=(4,64,1,7)),state=rng.normal(size=(4,64,3)))
   def fake(values,names,path):return dict(method='canonical direct-mean ESS counterexample',variables=[dict(variable=n,mean=float(values[:,:,i].mean()),sd=.05 if n.startswith('event') else 1.,rhat=1.,ess_bulk=1000.,ess_tail=1000.,mcse_mean=.004 if n.startswith('event') else .0001) for i,n in enumerate(names)])
   with patch.object(d,'assess',fake):actual=d.diagnostics(arrays,dict(phase='SBC',with_score=True),configuration(),OUT/'tests'/'canonical-event-no-files')
   self.assertEqual(actual['events'][0]['status'],'EVENT_UNRESOLVED');self.assertEqual(actual['events'][0]['working_3MCSE_enclosure'],[0.,1.]);self.assertEqual(actual['status'],'QUALIFIED')
if __name__=='__main__':
 with accounting('B3-independent-derived-analysis-correction-regressions'):
  r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Tests));write('DERIVED_CORRECTION_TESTS_V3.json',dict(status='PASS' if r.wasSuccessful() else 'FAIL',distinct_tests=r.testsRun,failures=len(r.failures),errors=len(r.errors),source_SHA256=sha(OUT/'derived_analysis_correction_v3.py'),validated_analysis_SHA256=sha(OUT/'validated_analysis_v3.py'),scope='Six software counterexamples only, not scientific data; sampling worktree unchanged'))
  if not r.wasSuccessful():raise RuntimeError('Derived correction tests failed')

