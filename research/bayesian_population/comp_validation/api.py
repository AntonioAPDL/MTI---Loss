"""Explicit experimental backends; no replacement of package defaults."""
import math
import numpy as np
from .native import path as native_path
from .optimized import CachedSolver
from .weighted import ExactSweep,rational
from ..distributions import WeightedDraw,MixtureDraw
from ..functional import path as legacy_path


def path(draw,etas,c=.9,backend='native',**controls):
    if backend=='legacy_reference':
        out=legacy_path([draw],etas,c,**controls)
        for r in out:r.update(backend='legacy_reference',validation='historical reference; no new quality assertion')
        return out
    if isinstance(draw,WeightedDraw):
        if backend!='rational':raise ValueError('weighted draws require explicit rational backend')
        values=list(etas)
        if not values:raise ValueError('nonempty allowance path required')
        extra=not any(math.isinf(v) for v in values)
        out=ExactSweep(draw,c).path(values+([np.inf] if extra else []))
        return out[:-1] if extra else out
    if backend=='native':return native_path(draw,etas,c,**controls)
    if backend=='cached_python':return CachedSolver(draw,c,gap=controls.get('relative_gap',1e-6),cap=controls.get('max_evaluations',65536)).path(etas)
    raise ValueError('unknown explicit backend')


def solve(draw,c=.9,eta=.1,epsilon=None,backend='native',**controls):
    if epsilon is not None:
        if eta is not None or np.isnan(epsilon) or epsilon<0:raise ValueError('choose eta or finite absolute epsilon')
        if isinstance(draw,WeightedDraw):
            if backend!='rational':raise ValueError('weighted draws require explicit rational backend')
            return ExactSweep(draw,c).path([epsilon,np.inf],absolute=True)[0]
        result=path(draw,[epsilon/draw.sigma],c,backend,**controls)[0]
        result.update(allowance_type='absolute',epsilon=float(epsilon));return result
    return path(draw,[eta],c,backend,**controls)[0]


def fixed_shift(draw,delta,c=.9):
    if not np.isfinite(delta):raise ValueError('finite absolute signed shift required')
    if not isinstance(draw,WeightedDraw):
        solver=CachedSolver(draw,c);u=solver.root(delta)
        if abs(solver.disp(u)-delta)>1e-10*draw.sigma:raise ValueError('unattainable shift')
        L,U,W=solver.node(u);return dict(L=L,U=U,width=W,start=u,displacement=solver.disp(u),status='numerical_fixed_shift')
    sweep=ExactSweep(draw,c);target=rational(delta);valid=[]
    for row in sweep.candidates:
        width,i,j,a,b,da,db,opened=row
        if not opened and da==target:u=a
        elif opened and da==db==target:u=(a+b)/2
        elif opened and da<target<db:u=a+(target-da)*(b-a)/(db-da)
        else:continue
        valid.append((width,i,j,u))
    if not valid:raise ValueError('unattainable exact finite-law shift')
    width,i,j,u=min(valid)
    return dict(L=float(sweep.x[i]),U=float(sweep.x[j]),width=float(width),start=float(u),start_rational=str(u),displacement=float(target),mass=c,status='exact_rational_fixed_shift',support_ids=[i,j])
