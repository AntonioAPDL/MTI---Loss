"""Explicit stage dispatch. Importing or dry-running never creates a pilot."""
import argparse,json
from .resources import run,config

STAGES=['checkpoint','tests','tests-final','tests-prepilot','tests-integration','exact','identities','identities-r2','refinement','priors','q','dpm-prior','dpm-extension','dpm-targets','dpm-normal100','dpm-normal500','dpm-heavy100','dpm-heavy500','regression','regression-integration','examples','report','archive','pilot-operational','full-bb','frozen-build','identity-secondary','current-parity']

def worker(stage):
    if stage=='checkpoint':
        from .checkpoint import run as call
    elif stage.startswith('tests'):
        import unittest
        from . import tests
        r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(tests))
        if not r.wasSuccessful():raise RuntimeError('v2 core tests failed')
        return
    else:
        from . import experiments
        call=lambda:experiments.dispatch('identities' if stage=='identities-r2' else 'regression' if stage=='regression-integration' else stage)
    call()

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=STAGES);p.add_argument('--execute',action='store_true');p.add_argument('--worker',action='store_true');a=p.parse_args()
    if a.worker:worker(a.stage)
    elif a.execute:run(a.stage)
    else:print(json.dumps(dict(stage=a.stage,execution='dry run; --execute required',resources=config()),indent=2))
