"""Isolated new tests and applicable old deterministic oracles, no fit CLI."""
import json,os,sys,time,unittest,platform,subprocess
from pathlib import Path
from .common import OUT,ROOT,SOURCE,CONFIG,write,sha,accounting

def main():
 attempt=OUT/'tests'/str(time.time_ns());attempt.mkdir(parents=True)
 # Set these BEFORE loading historical modules: their RUN directory is
 # initialized at import. Only raw frozen inputs retain the default data root.
 os.environ['MTI_MINIMAX_WORK']=str(attempt/'historical-minimax')
 os.environ['MTI_TARGET_WORK']=str(attempt/'historical-target')
 loader=unittest.TestLoader()
 names=['research.bayesian_population.stage_b1_prior_qualification.tests']
 names+=['research.bayesian_population.stage_b1_prior_qualification.postprocess_tests']
 names += ['research.bayesian_population.dpm_target_qualification.tests.'+x for x in ['Transport','Moments','Hierarchy','Residual']]
 names += ['research.bayesian_population.minimax_followup.tests.Gamma.'+x for x in ['test_registered_mass_ratio_quantiles','test_restricted_predictive_extreme_fixtures','test_independent_density_quadrature']]
 suite=unittest.TestSuite(loader.loadTestsFromName(name) for name in names)
 with (attempt/'tests.log').open('x') as f:result=unittest.TextTestRunner(stream=f,verbosity=2).run(suite)
 own=sum(loader.loadTestsFromName(name).countTestCases() for name in names[:2])
 record=dict(status='PASS' if result.wasSuccessful() else 'FAIL',distinct_tests=result.testsRun,new_tests=own,existing_tests=result.testsRun-own,failures=len(result.failures),errors=len(result.errors),skips=[str(x) for x in result.skipped],commands=['python -m research.bayesian_population.stage_b1_prior_qualification.validate'],names=names,log=str(attempt/'tests.log'),log_sha256=sha(attempt/'tests.log'),configuration_sha256=sha(SOURCE/'config.json'),source_files={str(p.relative_to(ROOT)):sha(p) for p in SOURCE.glob('*.py')},inherited='Historical 130-test full suite not rerun wholesale: unrelated sampler/native/bank and sanitizer tests, plus old Operations writing historical status. 25 directly applicable deterministic checks rerun here in addition to new fixtures. No posterior chain or old output mutation.',scope='Fixed deterministic/fixed-seed software fixtures, not N_prior study banks; serial with at most one child worker for parity test.')
 write(attempt/'verdict.json',record)
 if result.wasSuccessful():
  gate=OUT/'G1.json'
  if gate.exists():write(attempt/'previous-G1.json',json.loads(gate.read_text()))
  core=['common.py','prior.py','population.py','functionals.py','summaries.py','study.py','cli.py','tests.py']
  payload=dict(status='PASS',target='Mathematics and prior-generator software fixtures under registered assumptions; no application or posterior qualification',evidence=str(attempt/'verdict.json'),sha256=sha(attempt/'verdict.json'),source_files={name:sha(SOURCE/name) for name in core})
  write(attempt/'G1.json',payload)
  temporary=OUT/'G1.part';temporary.write_text(json.dumps(payload,indent=2,sort_keys=True)+'\n');os.replace(temporary,gate)
 print(json.dumps(dict(attempt=str(attempt),**{k:record[k] for k in ['status','distinct_tests','new_tests','existing_tests','failures','errors']})),flush=True)
 if not result.wasSuccessful():raise SystemExit(1)

if __name__=='__main__':
 with accounting('B1-deterministic-validation'):main()
