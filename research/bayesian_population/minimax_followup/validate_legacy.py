"""Required unchanged regressions with fresh output destinations and CPU cap."""
import os,subprocess,sys,time,resource
from .common import OUT,accounting,write_json
if __name__=='__main__':
 with accounting('unchanged-regression-suites-'+str(time.time_ns())):
  root=OUT/'legacy-regressions';root.mkdir(exist_ok=True)
  env=dict(os.environ,MTI_EDPM_WORK=str(root),MTI_CV_WORK=str(root/'cv'),MTI_PV2_WORK=str(root/'pv2'))
  args=[sys.executable,'-m','unittest','-v','research.bayesian_population.tests','research.bayesian_population.comp_validation.tests','research.bayesian_population.population_validation_v2.tests','research.bayesian_population.extended_dpm.tests','research.bayesian_population.extended_dpm.controller_tests']
  # The weighted frozen kernel is an explicit prerequisite. Build it in
  # fresh scratch and redirect only its workdir, preserving all fixture paths.
  script="import unittest;from pathlib import Path;from research.bayesian_population import native;native.workdir=lambda:Path("+repr(str(root/'weighted-native'))+");native.build();unittest.main(module=None)"
  args=[sys.executable,'-c',script,'-v']+args[4:]
  suffix=''
  if '--only-native-recheck' in sys.argv:
   args=args[:4]+['research.bayesian_population.tests.InfrastructureTests.test_frozen_path_compatibility_and_actions','research.bayesian_population.tests.InfrastructureTests.test_terminal_mass_gate_and_stale_scoring'];suffix='-prerequisite-recheck'
  with (OUT/('legacy-tests'+suffix+'.log')).open('x') as log:
   p=subprocess.run(args,env=env,stdout=log,stderr=subprocess.STDOUT,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_CPU,(1800,1801)))
  write_json(OUT/('legacy-verdict'+suffix+'.json'),dict(exit_code=p.returncode,modules=args[4:],log='legacy-tests'+suffix+'.log',fresh_output=str(root),CPU_cap=1800))
  if p.returncode:raise SystemExit(p.returncode)
