"""Rank split Rhat/ESS through installed posterior, no per-draw R calls."""
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd


def assess(values,names,output,rhat=1.01,ess=400,includes_functionals=False):
    a=np.asarray(values,float)
    if a.ndim!=3 or a.shape[0]<4 or a.shape[-1]!=len(names) or not np.isfinite(a).all():
        raise ValueError('four balanced finite chains [chain,iteration,variable] required')
    out=Path(output);out.mkdir(parents=True,exist_ok=True)
    table=pd.DataFrame(a.reshape(-1,len(names)),columns=names)
    table.insert(0,'iteration',np.tile(np.arange(1,a.shape[1]+1),a.shape[0]))
    table.insert(0,'chain',np.repeat(np.arange(a.shape[0]),a.shape[1]))
    table.to_csv(out/'diagnostic_input.csv',index=False)
    subprocess.run(['Rscript',str(Path(__file__).with_suffix('.R')),str(out/'diagnostic_input.csv'),
                    str(out/'diagnostics.csv')],check=True,capture_output=True,text=True)
    s=pd.read_csv(out/'diagnostics.csv')
    passed=bool((s.rhat<=rhat).all() and (s.ess_bulk>=ess).all()
                and (s.ess_tail>=ess).all() and np.isfinite(s[['rhat','ess_bulk','ess_tail','mcse_mean']]).all().all())
    clean=s.astype(object).where(pd.notna(s),None)
    return dict(passed=passed,includes_functionals=includes_functionals,
                variables=clean.to_dict('records'),scope='permutation-invariant supplied variables only',
                unestimable=s.loc[~np.isfinite(s[['rhat','ess_bulk','ess_tail','mcse_mean']]).all(axis=1),'variable'].tolist())
