"""Required regressions plus new deterministic tests; no study launcher."""
import os,subprocess,sys,resource,time
from .common import OUT,accounting,write_json
MODULES=['research.bayesian_population.tests','research.bayesian_population.comp_validation.tests','research.bayesian_population.population_validation_v2.tests','research.bayesian_population.extended_dpm.tests','research.bayesian_population.extended_dpm.controller_tests','research.bayesian_population.minimax_followup.tests','research.bayesian_population.dpm_target_qualification.tests']
if __name__=='__main__':
 with accounting('required-regressions-and-new-oracles'):
  attempt=OUT/'test-attempts'/str(time.time_ns());attempt.mkdir(parents=True)
  root=attempt/'regressions';root.mkdir()
  (root/'edpm').mkdir()
  env=dict(os.environ,MTI_EDPM_WORK=str(root/'edpm'),MTI_CV_WORK=str(root/'cv'),MTI_PV2_WORK=str(root/'pv2'),MTI_MINIMAX_WORK=str(root/'minimax'))
  script="import unittest;from pathlib import Path;from research.bayesian_population import native;native.workdir=lambda:Path("+repr(str(root/'weighted-native'))+");native.build();unittest.main(module=None)"
  args=[sys.executable,'-c',script,'-v']+MODULES
  with (attempt/'tests.log').open('x') as log:
   p=subprocess.run(args,env=env,stdout=log,stderr=subprocess.STDOUT,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_CPU,(1800,1801)))
  write_json(attempt/'test-verdict.json',dict(status='PASS' if p.returncode==0 else 'FAIL',exit_code=p.returncode,modules=MODULES,command=args,scope='104 existing top-level tests plus new deterministic tests; historical tiny stochastic regression fixtures only, no new stochastic qualification',CPU_limit_seconds=1800))
  if p.returncode:raise SystemExit(p.returncode)
