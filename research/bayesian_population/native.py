"""Read-only reuse of the exact frozen weighted kernel, built outside source."""
import ctypes as ct
import hashlib
import os
from pathlib import Path
import subprocess
import numpy as np

ROOT=Path(__file__).resolve().parents[2]


def workdir():
    return Path(os.environ.get('MTI_BP_WORK',str(ROOT/'scratch/bayesian_population'))).resolve()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build():
    dest=workdir()/'build';dest.mkdir(parents=True,exist_ok=True)
    src=ROOT/'run16/engine.cpp'; lib=dest/'frozen_engine.so'
    subprocess.run(['g++','-O3','-shared','-fPIC',str(src),'-o',str(lib)],check=True)
    (dest/'engine.source.sha256').write_text(digest(src)+'\n')
    return lib


def profile(draw,c,allowance):
    dest=workdir()/'build'
    if not (dest/'frozen_engine.so').exists():
        raise RuntimeError('build the extension kernel first; no automatic compilation during fitting')
    if (dest/'engine.source.sha256').read_text().strip()!=digest(ROOT/'run16/engine.cpp'):
        raise RuntimeError('stale native source digest')
    lib=ct.CDLL(str(dest/'frozen_engine.so')); f=lib.profile
    vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    ivec=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int,ct.c_int,vec,vec,ct.c_double,ct.c_double,vec,ivec]
    f.restype=None
    scale=float(np.ptp(draw.x))
    if scale==0:raise ValueError('nondegenerate weighted support required')
    x=np.ascontiguousarray((draw.x-draw.x[0])/scale)
    w=np.ascontiguousarray(draw.w)
    z=np.empty(13); scratch=np.zeros(1,np.int32)
    f(0,len(x),x,w,c,allowance/draw.sigma,z,scratch)
    for j in (0,1,4,5,9):z[j]=z[j]*scale+draw.x[0]
    # Atom endpoints must be the original bit patterns. A one-ulp affine
    # roundtrip can otherwise exclude an entire boundary atom from a closed band.
    for j in (0,1,4,5):
        index=int(np.argmin(np.abs(draw.x-z[j])))
        if abs(draw.x[index]-z[j])>1e-10*scale:
            raise ArithmeticError('native endpoint does not match original support')
        z[j]=draw.x[index]
    for j in (2,6,7,10):z[j]*=scale
    if not np.isfinite(z).all():raise ArithmeticError('nonfinite frozen weighted solution')
    return z
