"""Focused full release suite and frozen relevant historical regression."""
import json,os,time,unittest
from pathlib import Path
from .common import OUT,SOURCE,write,git,sha

def main():
 dest=OUT/'tests'/str(time.time_ns());dest.mkdir(parents=True)
 os.environ['MTI_MINIMAX_WORK']=str(dest/'legacy-minimax')
 os.environ['MTI_TARGET_WORK']=str(dest/'legacy-target')
 loader=unittest.TestLoader();names=[__package__+'.tests',__package__+'.oracle_tests',__package__+'.delivery_tests']
 names+=['research.bayesian_population.dpm_target_qualification.tests.'+x for x in ['Moments','Hierarchy','Residual']]
 names+=['research.bayesian_population.minimax_followup.tests.Gamma.'+x for x in ['test_registered_mass_ratio_quantiles','test_restricted_predictive_extreme_fixtures','test_independent_density_quadrature']]
 suites=[loader.loadTestsFromName(name) for name in names];counts={name:suite.countTestCases() for name,suite in zip(names,suites)}
 with (dest/'tests.log').open('x') as f:r=unittest.TextTestRunner(stream=f,verbosity=2).run(unittest.TestSuite(suites))
 verdict=dict(status='PASS' if r.wasSuccessful() else 'FAIL',distinct_tests=r.testsRun,counts=counts,failures=len(r.failures),errors=len(r.errors),skipped=[str(x) for x in r.skipped],source_commit=git('rev-parse','HEAD'),source_files={p.name:sha(p) for p in SOURCE.glob('*.py')},log_sha256=sha(dest/'tests.log'),regression_routing='Only process-local MTI_MINIMAX_WORK/MTI_TARGET_WORK point to new B2 test directories; no historical source/root modified',optional_NOT_RUN=['New C++/sanitizers: no native implementation introduced','Full unrelated historical 130-test suite','Scientific SBC/mechanisms: G2 closed'])
 write(dest/'verdict.json',verdict);write('FINAL_TESTS.json',dict(path=str(dest),verdict_sha256=sha(dest/'verdict.json'),status=verdict['status'],distinct_tests=r.testsRun))
 print(json.dumps(dict(path=str(dest),**{k:verdict[k] for k in ['status','distinct_tests','failures','errors','skipped','counts']})),flush=True)
 if not r.wasSuccessful():raise RuntimeError('Release verification failed; retain log')
