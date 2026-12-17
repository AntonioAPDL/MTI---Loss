"""Validated-array C ABI, atomic source/flags cache; never compile during fit."""
from functools import lru_cache
import ctypes as ct
import hashlib,json,os,subprocess
from pathlib import Path
import numpy as np
from .resources import directory
from ..storage import sha
from ..distributions import MixtureDraw

SOURCE=Path(__file__).parent/'native_src/mixture.cpp'
FLAGS=['-std=c++17','-O3','-Wall','-Wextra','-Wpedantic','-shared','-fPIC']
_HANDLES={}

@lru_cache(maxsize=1)
def compiler_version():
    return subprocess.check_output(['g++','--version'],text=True).splitlines()[0]

def identity():
    return dict(source_sha256=sha(SOURCE),compiler=compiler_version(),flags=FLAGS,ABI='mti_path_v1/14')

def build():
    meta=identity();key=hashlib.sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()[:20]
    d=directory()/'native'/key;d.mkdir(parents=True,exist_ok=True);lib=d/'mixture.so';record=d/'build.json'
    if lib.exists():
        saved=json.loads(record.read_text())
        if saved['identity']!=meta or saved['binary_sha256']!=sha(lib):raise RuntimeError('stale native binary')
        return lib
    lock=d/'build.lock'
    fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.close(fd)
    part=d/'mixture.so.part'
    try:
        with (d/'compiler.log').open('w') as f:subprocess.run(['g++',*FLAGS,str(SOURCE),'-o',str(part)],stdout=f,stderr=subprocess.STDOUT,check=True)
        os.replace(part,lib);record.write_text(json.dumps(dict(identity=meta,binary_sha256=sha(lib)),indent=2)+'\n')
    finally:lock.unlink()
    return lib

def library():
    # Check source/configured compiler fingerprint on each use; immutable handles
    # themselves are cached. No automatic build is allowed.
    meta=identity();key=hashlib.sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()[:20]
    lib=directory()/'native'/key/'mixture.so'
    if not lib.exists():raise RuntimeError('explicit native build required')
    if key not in _HANDLES:
        record=json.loads(lib.with_name('build.json').read_text())
        if record['identity']!=meta or sha(lib)!=record['binary_sha256']:raise RuntimeError('stale binary')
        h=ct.CDLL(str(lib));f=h.mti_path_v1;vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
        f.argtypes=[ct.c_int,vec,vec,vec,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_int,vec,vec];f.restype=ct.c_int;_HANDLES[key]=f
    return _HANDLES[key]

def path(draw,etas,c=.9,relative_gap=1e-6,max_evaluations=65536):
    if not isinstance(draw,MixtureDraw):raise ValueError('mixture draw required')
    e=np.ascontiguousarray(np.r_[np.inf,np.asarray(etas,float)])
    if (e.ndim!=1 or len(e)<2 or np.isnan(e).any() or (e<0).any() or not 0<c<1 or relative_gap<=0 or max_evaluations<3):raise ValueError('invalid controls')
    output=np.empty((len(e),14));params=[np.ascontiguousarray(v,float) for v in [draw.weights,draw.loc,draw.variance]]
    rc=library()(len(draw.weights),*params,int(draw.domain=='positive'),c,draw.sigma/draw.scale,relative_gap,max_evaluations,len(e),e,output)
    if rc:raise ArithmeticError('native mixture path unresolved: status '+str(rc))
    out=[];free=output[0,2]*draw.scale
    for eta,r in zip(e[1:],output[1:]):
        L,U=draw.offset+draw.scale*r[:2];width=r[2]*draw.scale;gap=r[6]*draw.scale;price=width-free;error=gap+output[0,6]*draw.scale
        if price< -error-1e-10*draw.sigma:raise ArithmeticError('negative price exceeds numeric error')
        if not np.isfinite([L,U,width]).all() or U<L:raise ArithmeticError('unrepresentable physical endpoints')
        s=draw.closed_interval_stats(L,U)
        if abs(float(s['displacement']))>eta*draw.sigma+1e-8*draw.sigma or float(s['mass'])<c-1e-10:raise ArithmeticError('independent candidate audit failed')
        out.append(dict(eta=float(eta),L=float(L),U=float(U),width=float(width),start=float(r[3]),displacement=float(r[4]*draw.scale),mass=c,
            closed_mass=float(s['mass']),closed_displacement=float(s['displacement']),numerical_gap=float(gap),evaluations=int(r[7]),cache_hits=int(r[8]),monotone_prunes=int(r[9]),quantile_calls=int(r[10]),shape_certificate=int(r[11]),
            status='numerical_gap_met' if r[12]==0 else 'unresolved_global_gap',quantile_width_enclosure=float(r[13]*draw.scale),
            price=max(0,float(price)),raw_price=float(price),price_error_bound=float(error),free_width=float(free),free_status='numerical_gap_met' if output[0,12]==0 else 'unresolved_global_gap',
            backend='native_v1_experimental',tie='near-ties not excluded' if r[11]==0 else False,posterior_draw=draw.metadata))
    return out
