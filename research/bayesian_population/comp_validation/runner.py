"""Explicit bounded engineering stages; no study generator or confirmation."""
import sys,json,time,cProfile,pstats
import numpy as np
from .resources import directory,config,run,inputs
from ..native import workdir
from ..distributions import MixtureDraw
from ..functional import path as reference_path
from ..storage import write_json,sha

def banks():
    for law,domain in [('normal','real'),('heavy','positive')]:
        for n in [100,500]:
            p=inputs()/f'engineering-benchmark-v3/{law}-{n}/parameters.npz'
            loaded=np.load(p);z={k:loaded[k] for k in loaded.files};yield law,n,domain,z,sha(p)

def draw(z,i,domain):
    C,B,K=z['weights'].shape;j,k=divmod(int(i),B)
    return MixtureDraw(z['weights'][j,k],z['location'][j,k],z['variance'][j,k],domain,metadata={'chain':j,'draw':k,'model':'DPM'})

def ids(z):
    a=z['trace'].reshape(-1,z['trace'].shape[-1]);return sorted(set(np.linspace(0,len(a)-1,12,dtype=int).tolist()+[int(f(a[:,k])) for f in [np.argmin,np.argmax] for k in [0,1]]))

def baseline():
    out=directory()/'baseline';out.mkdir();rows=[];c=config()
    for law,n,domain,z,digest in banks():
        for i in ids(z):
            d=draw(z,i,domain);start=time.perf_counter();cpu=time.process_time()
            profiler=cProfile.Profile();profiler.enable()
            result=reference_path([d],c['etas'],.9)
            profiler.disable();wall=time.perf_counter()-start;used=time.process_time()-cpu
            profiler.dump_stats(str(out/f'{law}-{n}-{i}.prof'))
            write_json(out/f'{law}-{n}-{i}.json',result)
            rows.append(dict(law=law,n=n,draw_id=i,domain=domain,fit_sha256=digest,wall_seconds=wall,cpu_seconds=used,
                rows=len(result),unresolved=sum(r['status']=='unresolved_global_gap' for r in result)))
            print(rows[-1],flush=True)
        write_json(out/f'{law}-{n}-ids.json',ids(z))
    write_json(out/'results.json',rows)
    stats=pstats.Stats(*map(str,out.glob('*.prof')))
    with (out/'profile.txt').open('w') as f:stats.stream=f;stats.sort_stats('cumtime').print_stats(30)

if __name__=='__main__':
    stage=sys.argv[1]
    if len(sys.argv)>2 and sys.argv[2]=='--execute':run(stage)
    elif '--worker' not in sys.argv:
        print(json.dumps(dict(stage=stage,execution='dry run; add --execute',resources=config()),indent=2))
    elif stage=='build':
        from .native import build as native_build
        from ..native import build as frozen_build
        print(frozen_build());print(native_build())
    elif stage=='blocks':
        from .blocks import run as run_blocks
        plan=json.loads((directory()/'block-plan.json').read_text())
        print(run_blocks(plan['jobs'],plan['fit'],plan['domain'],directory()/'planned-blocks',plan['etas'],workers=plan['workers'],resume=True,execute_requested=True))
    elif stage.startswith('report'):
        from .report import generate
        print(generate())
    elif stage=='baseline':baseline()
    elif stage.startswith('tests'):
        import unittest
        from . import tests
        result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(tests))
        if not result.wasSuccessful():raise RuntimeError('new core checks failed')
    elif stage=='compare':
        from .experiments import compare
        compare()
    elif stage.startswith('collapsed-targets-'):
        from .collapsed_targets import run as check_targets
        check_targets(stage.removeprefix('collapsed-targets-'))
    elif stage=='collapsed':
        from .collapsed import run as collapsed_check
        collapsed_check()
    elif stage.startswith('parity'):
        from .experiments import final_parity
        final_parity("final-"+stage)
    elif stage=='debug-current':
        from .safety import debug_current
        debug_current()
    elif stage=='ubsan':
        from .safety import run as check_sanitizers
        check_sanitizers('undefined')
    elif stage=='sanitizers':
        from .safety import run as check_sanitizers
        check_sanitizers()
    elif stage.startswith('regression'):
        import subprocess
        subprocess.run([sys.executable,'-m','research.bayesian_population.tests'],check=True)
        from ..check_oracles import run as oracle_checks
        write_json(directory()/'regression-oracles.json',oracle_checks())
    elif stage=='targets-heavy':
        from .target_audit import run as audit_targets
        audit_targets(stage,law='heavy')
    elif stage=='decision-cost':
        from .decision_cost import run as decision_cost
        decision_cost()
    elif stage=='archive':
        from .archive import run as pack_archive
        pack_archive()
    elif stage.startswith('targets-audit'):
        from .target_audit import run as audit_targets
        audit_targets(stage)
    elif stage.startswith('weighted-cost'):
        from .weighted_cost import run as audit_cost
        audit_cost(stage)
    elif stage.startswith('sensitivity-recovery'):
        from .sensitivity import recover
        recover(stage)
    elif stage=='root-detail':
        from .failure_audit import detail
        detail()
    elif stage.startswith('failure-recheck'):
        from .failure_audit import recheck
        recheck(stage)
    elif stage=='native-failures':
        from .failure_audit import run as audit_failures
        audit_failures()
    elif stage=='coupling':
        from .positive_dp import coupling_replay
        coupling_replay()
    elif stage=='positive-dp':
        from .positive_dp import run as positive_dp
        positive_dp()
    elif stage=='sensitivity':
        from .sensitivity import run as sensitivity_check
        sensitivity_check()
    elif stage=='prior':
        from .prior_audit import run as prior_check
        prior_check()
    elif stage=='operational':
        from .operational import run as operational_check
        operational_check()
    elif stage=='ties':
        from .ties import run as adjudicate
        adjudicate()
    elif stage=='dp':
        from .dp_diagnostic import run as diagnose_dp
        diagnose_dp()
    elif stage=='posterior':
        from .posterior import run as diagnose_posterior
        diagnose_posterior()
    elif stage.startswith('fullpaths'):
        from .experiments import fullpaths
        fullpaths(stage)
    else:raise ValueError('unknown stage')
