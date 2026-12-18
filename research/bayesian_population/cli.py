"""Explicit modes; planning is default for costly prospective runs."""
import argparse,json,sys,subprocess,platform,hashlib
from pathlib import Path
import numpy as np,pandas as pd,scipy
from .native import ROOT,workdir,build
from .storage import write_json,source_hashes,sha


def main():
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['preflight','build','test','prior','benchmark','pilot','fit-only','score-only','aggregate','lock','report','replay','rehearsal'])
    ap.add_argument('--config',type=Path,default=Path(__file__).with_name('config.json'))
    ap.add_argument('--execute',action='store_true');ap.add_argument('--limit',type=int,default=1)
    ap.add_argument('--phase',choices=['development','confirmation'],default='development')
    ap.add_argument('--target',choices=['functional','operational'],default='functional')
    ap.add_argument('--directory',type=Path);ap.add_argument('--label',default='engineering-benchmark-v3')
    a=ap.parse_args();c=json.loads(a.config.read_text());w=workdir();w.mkdir(parents=True,exist_ok=True)
    if a.mode=='preflight':
        subprocess.run(['sha256sum','-c','--quiet','frozen.sha'],cwd=ROOT/'run16',check=True)
        info=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,
                  platform=platform.platform(),host=platform.node(),
                  branch=subprocess.check_output(['git','branch','--show-current'],cwd=ROOT,text=True).strip(),
                  commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
                  source_hashes=source_hashes(),config_sha256=sha(a.config))
        print(json.dumps(info,indent=2));write_json(w/f'preflight-{c["version"]}.json',info)
    elif a.mode=='build':print(build())
    elif a.mode=='test':
        subprocess.run([sys.executable,'-m','research.bayesian_population.tests'],cwd=ROOT,check=True)
    elif a.mode=='prior':
        from .engines import configured_prior
        from .priors import prior_predictive
        for i,variant in enumerate(['primary','stronger','weaker']):
            for domain in ['real','positive']:
                out=prior_predictive(configured_prior(c,domain,variant),domain,128,20,c['seeds']['prior']+i)
                dest=w/f'prior-{c["version"]}'/(variant+'-'+domain+'.json');write_json(dest,out)
                print(variant,domain,out['analytic_predictive_moments'])
    elif a.mode=='rehearsal':
        from .rehearsal import run
        if not a.execute:print('Bounded deterministic signed fixture only; add --execute.')
        else:print(run(c))
    elif a.mode=='benchmark':
        from .benchmark import run
        if not a.execute:print('Engineering benchmark only; add --execute. Does not generate confirmation.')
        else:run(c,a.label)
    elif a.mode in ('pilot','fit-only'):
        from .pipeline import schedule,fit_only,key
        plan=schedule(c,a.phase,a.target)
        if not a.execute:print(json.dumps({'scheduled_fits':len(plan),'phase':a.phase,'target':a.target,'first_keys':[key(j) for j in plan[:6]],'execution':'add --execute only after engineering/resource gates'},indent=2))
        else:
            gate=w/'engineering_gate.json'
            if not gate.exists() or not json.loads(gate.read_text()).get('passed'):
                raise RuntimeError('engineering gate unresolved; refusing population development/evaluation')
            count=0
            for job in plan:
                dest=w/'predictions'/key(job)
                if (dest/'manifest.json').exists():continue
                print(fit_only(job,c),flush=True);count+=1
                if count>=a.limit:break
    elif a.mode=='score-only':
        from .pipeline import score_only
        if a.directory is None:raise ValueError('--directory required')
        print(json.dumps(score_only(a.directory,c),indent=2))
    elif a.mode=='aggregate':
        from .pipeline import aggregate
        z=aggregate(c,a.phase,a.target)
        print(json.dumps({k:v for k,v in z.items() if k!='rows'},indent=2))
    elif a.mode=='lock':
        from .pipeline import lock
        print(json.dumps(lock(c),indent=2))
    elif a.mode=='report':
        from .report import generate
        print(generate(c))
    elif a.mode=='replay':
        from .storage import verify
        if a.directory is None:raise ValueError('--directory required')
        print(json.dumps(verify(a.directory),indent=2))


if __name__=='__main__':main()
