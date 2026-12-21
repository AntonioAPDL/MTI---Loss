"""New estimator tests plus all65 relevant unchanged B2 regression tests."""
import json,os,sys,time,unittest
from pathlib import Path
from unittest.mock import patch
from .common import OUT,ROOT,SOURCE,write,read,sha,git,accounting,preservation,safe

def run():
 dest=OUT/'tests'/str(time.time_ns());dest.mkdir(parents=True);legacy_root=dest/'legacy-B2';legacy_root.mkdir();os.environ['MTI_MINIMAX_WORK']=str(dest/'legacy-minimax');os.environ['MTI_TARGET_WORK']=str(dest/'legacy-target')
 from ..stage_b2_posterior_tail_diagnosis import common as old
 from ..stage_b2_posterior_tail_diagnosis import study,tests,delivery_tests,later
 original=ROOT/'research/bayesian_population/evidence/stage_b2_posterior_tail_diagnosis_v1'
 assert (original/'AUTHOR_AUTHORIZATION.json').exists()
 for module in [old,study,delivery_tests,later]:module.OUT=legacy_root
 old.safe=safe
 # The one frozen16-hour unit test exercises its unchanged old guard with
 # mocked exhausted usage and the sealed read-only original authorization in
 # Git evidence (no historical private bank dependency). All output
 # and all actual CPU charges belong to B2R, never inherited B2 allowance.
 original_exhausted=tests.Tests.test_exhausted_CPU_guard
 def exhausted(self):
  with patch.object(old,'OUT',original):original_exhausted(self)
 tests.Tests.test_exhausted_CPU_guard=exhausted
 package=__package__;names=[package+'.tests']
 oldpackage='research.bayesian_population.stage_b2_posterior_tail_diagnosis';names += [oldpackage+'.'+n for n in ['tests','oracle_tests','delivery_tests']]
 names += ['research.bayesian_population.dpm_target_qualification.tests.'+n for n in ['Moments','Hierarchy','Residual']]
 names += ['research.bayesian_population.minimax_followup.tests.Gamma.'+n for n in ['test_registered_mass_ratio_quantiles','test_restricted_predictive_extreme_fixtures','test_independent_density_quadrature']]
 loader=unittest.TestLoader();suites=[loader.loadTestsFromName(n) for n in names];counts={n:s.countTestCases() for n,s in zip(names,suites)}
 with (dest/'tests.log').open('x') as f:result=unittest.TextTestRunner(stream=f,verbosity=2).run(unittest.TestSuite(suites))
 protected=preservation();verdict=dict(status='PASS' if result.wasSuccessful() else 'FAIL',distinct_tests=result.testsRun,counts=counts,failures=len(result.failures),errors=len(result.errors),skipped=[str(x) for x in result.skipped],source_commit=git('rev-parse','HEAD'),config_SHA256=sha(SOURCE/'config.json'),source_files={p.name:sha(p) for p in SOURCE.glob('*.py')},log_SHA256=sha(dest/'tests.log'),preservation=protected,routing='Legacy test writes only to new B2R software directories; original B2 authorization read only for its mocked exhausted-budget unit test. Actual execution charged solely to fresh B2R64h. No old allocation inherited.')
 write(dest/'verdict.json',verdict);write('TESTS-'+dest.name+'.json',dict(path=str(dest),**verdict));print(json.dumps(dict(path=str(dest),**{k:verdict[k] for k in ['status','distinct_tests','counts','failures','errors','skipped']})),flush=True)
 if not result.wasSuccessful():raise RuntimeError('Tests failed; preserve and fix evidenced defects before qualification')
 return verdict,dest
if __name__=='__main__':
 with accounting('B2R-new-and-relevant-regression-tests'):run()
