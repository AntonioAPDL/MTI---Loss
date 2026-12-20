"""New fixtures and frozen historical checks, with all writers redirected."""
import json,os,time,unittest,resource,warnings
from pathlib import Path
from unittest.mock import patch
from .common import OUT,ROOT,SOURCE,write,sha

def main():
 attempt=OUT/'tests'/str(time.time_ns());attempt.mkdir(parents=True)
 resource.setrlimit(resource.RLIMIT_CORE,(0,0))
 os.environ['MTI_MINIMAX_WORK']=str(attempt/'historical-minimax')
 os.environ['MTI_TARGET_WORK']=str(attempt/'historical-target')
 from ..stage_b1_prior_qualification import common as old
 oldroot=attempt/'stage_b1_prior_qualification_v1_regression';oldroot.mkdir()
 # Patch process-local path constants, never old source. Its own path-escape
 # tests still exercise the frozen guard relative to this isolated DATA root.
 frozen_root=old.safe_root
 def redirected_root(path=None):
  # The frozen function's default argument captured old.OUT at definition.
  # Supply the isolated root explicitly while retaining its actual guard.
  return frozen_root(oldroot if path is None else path)
 with patch.object(old,'DATA',attempt),patch.object(old,'OUT',oldroot),patch.object(old,'safe_root',redirected_root):
  loader=unittest.TestLoader()
  names=['research.bayesian_population.stage_b1r_prior_refinement.tests',
   'research.bayesian_population.stage_b1_prior_qualification.tests',
   'research.bayesian_population.stage_b1_prior_qualification.postprocess_tests']
  names+=['research.bayesian_population.dpm_target_qualification.tests.'+x for x in ['Transport','Moments','Hierarchy','Residual']]
  names+=['research.bayesian_population.minimax_followup.tests.Gamma.'+x for x in ['test_registered_mass_ratio_quantiles','test_restricted_predictive_extreme_fixtures','test_independent_density_quadrature']]
  suite=unittest.TestSuite(loader.loadTestsFromName(n) for n in names)
  own=loader.loadTestsFromName(names[0]).countTestCases()
  from ..dpm_target_qualification import tests as transport_tests
  original_lp=transport_tests.linprog;native_warnings=[]
  def serial_lp(*args,**kwargs):
   # BLAS/OMP environment variables do not bound HiGHS's own worker pool.
   # The installed SciPy bridge forwards this native option verbatim.
   kwargs['options']=dict(kwargs.get('options') or {},threads=1)
   with warnings.catch_warnings(record=True) as seen:
    result=original_lp(*args,**kwargs)
   native_warnings.extend(str(w.message) for w in seen)
   return result
  with patch.object(transport_tests,'linprog',serial_lp):
   with (attempt/'tests.log').open('x') as f:result=unittest.TextTestRunner(stream=f,verbosity=2).run(suite)
 record=dict(status='PASS' if result.wasSuccessful() else 'FAIL',distinct_tests=result.testsRun,new_tests=own,regression_tests=result.testsRun-own,failures=len(result.failures),errors=len(result.errors),skipped=[str(x) for x in result.skipped],
  log=str(attempt/'tests.log'),log_sha256=sha(attempt/'tests.log'),command='existing venv Python -m research.bayesian_population.stage_b1r_prior_refinement.cli test; four numerical thread envs=1',
  historical_routing='B.1 common.DATA/OUT process-local constants patched to fresh B.1R test root; minimax/target environment set before test-module import; no old file mutation',
  source_files={p.name:sha(p) for p in SOURCE.glob('*.py')},units_tolerances='Registered fixture/query units and ordinary 1e-8 relative/1e-10 absolute; normalized quantile bracket 2e-12; solver 1e-3 SD',
  native_LP_threads=1,native_LP_warnings=native_warnings,core_dump_limit_bytes=0,
  optional_not_run=['new C++/sanitizers: Python-only stage','parallel scaling: one worker only','full historical 130 sampler/native suite: unrelated to prior-only wrappers'],
  no_posterior_fits=True)
 write(attempt/'verdict.json',record)
 if result.wasSuccessful():
  core=['common.py','bank_reader.py','moment_oracle.py','conditional_mc.py','numerical_enclosures.py','functional_solver.py']
  gate=dict(status='PASS',test_receipt=str(attempt/'verdict.json'),test_receipt_sha256=sha(attempt/'verdict.json'),source_files={n:sha(SOURCE/n) for n in core})
  write(attempt/'ENGINEERING_PASS.json',gate)
  # Mutable pointer; all versioned attempts and prior gate snapshots remain.
  p=OUT/'ENGINEERING_PASS.json'
  if p.exists():write(attempt/'previous-engineering-gate.json',json.loads(p.read_text()))
  tmp=OUT/'ENGINEERING_PASS.part';tmp.write_text(json.dumps(gate,indent=2,sort_keys=True)+'\n');os.replace(tmp,p)
 print(json.dumps({k:record[k] for k in ['status','distinct_tests','new_tests','regression_tests','failures','errors']}),flush=True)
 if not result.wasSuccessful():raise SystemExit(1)
