"""Read-only manuscript checks in isolated destinations; no scientific CLI."""
import os,subprocess,sys,time,re,shutil
from concurrent.futures import ThreadPoolExecutor
from .common import ROOT,OUT,accounting,write

def main():
 attempt=OUT/'validation'/str(time.time_ns());attempt.mkdir(parents=True)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',MTI_TARGET_WORK=str(attempt/'target-software-fixtures'))
 tasks=[(name,[sys.executable,str(ROOT/'paper/revision'/name)]) for name in ['contact_check.py','rank_check.py','calculation_checks.py','prose_check.py','convex_order_check.py']]
 tasks += [('frozen-display-reproduction',[sys.executable,str(ROOT/'paper/revision/verify_and_build.py'),'--output',str(attempt/'displays')]),('embedded-exact-arithmetic',[sys.executable,str(OUT/'review-input/MTI_StageA_checks.py')]),('new-adversarial-tests',[sys.executable,'-m','unittest','-v','research.manuscript_stage_a.checks']),('existing-stability-regressions',[sys.executable,'-m','unittest','-v','research.bayesian_population.dpm_target_qualification.tests.Transport'])]
 def run(task):
  name,cmd=task;start=time.monotonic()
  with (attempt/(name+'.log')).open('x') as f:
   proc=subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
  return dict(name=name,command=cmd,exit_code=proc.returncode,wall_seconds=time.monotonic()-start)
 with ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(run,tasks))
 # The five numerical tables are immutable; reproduce their bytes directly.
 displays=[]
 for p in sorted((attempt/'displays').glob('*.tex')):
  old=ROOT/'paper/revision'/p.name;equal=p.read_bytes()==old.read_bytes();displays.append(dict(name=p.name,bytes_equal=equal));assert equal,p.name
 # PDF metadata may differ; table/figure source and original figure bytes stay protected.
 verdict=dict(status='PASS' if all(r['exit_code']==0 for r in rows) else 'FAIL',tasks=rows,tasks_completed=len(rows),new_unit_tests=9,existing_stability_unit_tests=6,immutable_table_reproduction=displays,scientific_datasets_generated=0,inherited_not_rerun='130-test historical DPM suite: unrelated samplers, C++ kernels, saved population-bank tests and sanitizers; previous exact checkpoint receipt preserved')
 write(attempt/'verdict.json',verdict);print(attempt,flush=True)
 if verdict['status']!='PASS':raise SystemExit(1)
if __name__=='__main__':
 with accounting('manuscript-deterministic-validation'):main()
