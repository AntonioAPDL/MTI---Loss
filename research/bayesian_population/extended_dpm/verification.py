"""Independent release checks in an isolated build root, charged to new ledger."""
import ctypes as ct,json,os,resource,subprocess,sys,time
from pathlib import Path
import numpy as np
from .worker import OUT,ROOT,config
from .controller import charge
from ..storage import write_json,sha


def run():
    dest=OUT/'verification';dest.mkdir(exist_ok=False);start=time.monotonic();before=resource.getrusage(resource.RUSAGE_CHILDREN);cpu=time.process_time();env=os.environ.copy()
    for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[k]='1'
    env['MTI_BP_WORK']=str(dest/'isolated-build');env['MTI_BP_INPUTS']=str(OUT.parent);env['MTI_EDPM_WORK']=str(OUT)
    rows=[]
    commands=[('build',[sys.executable,'-c','from research.bayesian_population.native import build; from research.bayesian_population.comp_validation.native import build as b; build(); b()']),('new',[sys.executable,'-m','research.bayesian_population.extended_dpm.tests']),('original',[sys.executable,'-m','research.bayesian_population.tests']),('cv1',[sys.executable,'-m','research.bayesian_population.comp_validation.tests']),('pv2',[sys.executable,'-m','research.bayesian_population.population_validation_v2.tests']),('oracles',[sys.executable,'-m','research.bayesian_population.check_oracles'])]
    for name,cmd in commands:
        t=time.monotonic()
        with (dest/(name+'.log')).open('x') as log:r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
        rows.append(dict(check=name,exit_code=r.returncode,wall_seconds=time.monotonic()-t,log_sha256=sha(dest/(name+'.log'))))
    # UBSan exercises the same native loops/C API without replacing production.
    from .fast import SOURCE,FLAGS,library,parameters
    lib=dest/'allocation-ubsan.so'
    with (dest/'ubsan-build.log').open('x') as log:
        result=subprocess.run(['g++',*FLAGS,'-fsanitize=undefined','-fno-sanitize-recover=all',str(SOURCE),'-o',str(lib)],stdout=log,stderr=subprocess.STDOUT)
    if result.returncode==0:
        h=ct.CDLL(str(lib));ref,callbacks=library();h.edpm_sweep.argtypes=ref.edpm_sweep.argtypes;h.edpm_sweep.restype=ct.c_int
        from .core import Collapsed,prior
        s=Collapsed(np.array([-2.,-.4,.7,1.]),'real',prior('fixed','real'),13,0)
        for i in range(500):
            labels=np.array(s.labels,dtype=np.int32);order=np.array(s.rng.permutation(4),dtype=np.int32);u=s.rng.random(4)
            rc=h.edpm_sweep(4,s.x,labels,s.n,s.s,s.t,s.g,parameters(s.p),order,u,*callbacks)
            if rc:raise ArithmeticError('UBSan loop returned error '+str(rc))
            s.labels=labels
        rows.append(dict(check='allocation-UBSan-500-sweeps',exit_code=0,binary_sha256=sha(lib)))
    else:rows.append(dict(check='allocation-UBSan-build',exit_code=result.returncode))
    after=resource.getrusage(resource.RUSAGE_CHILDREN);used=time.process_time()-cpu+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
    write_json(dest/'summary.json',dict(checks=rows,passed=all(r['exit_code']==0 for r in rows),CPU_seconds=used,wall_seconds=time.monotonic()-start))
    charge(dict(key='independent-release-verification',exit_code=0 if all(r['exit_code']==0 for r in rows) else 1,CPU_seconds=used+2,wall_seconds=time.monotonic()-start))
    print(json.dumps(rows,indent=2))


if __name__=='__main__':run()
