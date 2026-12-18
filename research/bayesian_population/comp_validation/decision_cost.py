"""Saved-bank one-allowance plus free extraction cost, not operational approval."""
import time
import numpy as np
from .resources import directory
from .runner import banks,draw
from .native import build,path
from ..storage import write_json


def run():
    build();out=directory()/'decision-cost';out.mkdir();rows=[]
    for law,n,domain,z,digest in banks():
        if n!=500:continue
        ids=[ch*1000+int(i) for ch in range(4) for i in np.linspace(0,999,16)]
        start=time.perf_counter();cpu=time.process_time();errors=[]
        for i in ids:
            try:
                rr=path(draw(z,i,domain),[.1])
                if any(a['status']!='numerical_gap_met' for a in rr):errors.append(dict(draw_id=i,status='unresolved'))
            except ArithmeticError as exc:errors.append(dict(draw_id=i,error=repr(exc)))
        rows.append(dict(law=law,n=n,draws=64,solves=128,wall_seconds=time.perf_counter()-start,cpu_seconds=time.process_time()-cpu,errors=errors,qualified=False,source_fit_sha256=digest,scope='one finite allowance plus free solve on saved populations; source posterior unqualified'))
    write_json(out/'results.json',rows)
