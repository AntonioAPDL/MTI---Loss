"""Dry-run first interface for bounded validation and immutable block plans."""
import argparse,json
from pathlib import Path
from .resources import run,config,directory,inputs
from ..storage import write_json,sha

STAGES=['build','baseline','compare','dp','ties','coupling','positive-dp','posterior','prior','sensitivity','operational','parity','fullpaths','collapsed','sanitizers','ubsan','regression','report','targets-heavy','decision-cost','archive','native-failures','failure-recheck-v2','parity-v2','fullpaths-v2','sensitivity-recovery-v2','targets-audit-v2','weighted-cost-v2']

def main():
    p=argparse.ArgumentParser();p.add_argument('stage',choices=STAGES+['tests-final','theory','parallel-plan','blocks','verify'])
    p.add_argument('--execute',action='store_true');p.add_argument('--fit',type=Path);p.add_argument('--domain',choices=['real','positive'],default='real')
    p.add_argument('--fixture',default='engineering');p.add_argument('--draws',type=int,default=4000);p.add_argument('--chunk',type=int,default=64);p.add_argument('--workers',type=int,default=1);p.add_argument('--directory',type=Path)
    a=p.parse_args()
    if a.stage=='theory':print(Path(__file__).resolve().parents[1]/'THEORY.md');return
    if a.stage=='verify':
        from ..storage import verify
        if a.directory is None:raise ValueError('--directory required')
        print(json.dumps(verify(a.directory),indent=2));return
    if a.stage=='parallel-plan':
        from .blocks import schedule
        if a.fit is None:raise ValueError('--fit required; no fitting is started')
        plan=dict(jobs=schedule(a.fixture,sha(a.fit),a.draws,a.chunk),fit=str(a.fit.resolve()),domain=a.domain,workers=a.workers,etas=config()['etas'])
        print(json.dumps(plan,indent=2))
        if a.execute:write_json(directory()/'block-plan.json',plan)
        return
    if not a.execute:
        print(json.dumps(dict(stage=a.stage,execution='dry run; add --execute',resources=config()),indent=2));return
    run(a.stage)

if __name__=='__main__':main()
