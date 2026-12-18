"""Checked native allocation bridge, reusing installed SciPy Gamma C API."""
import ctypes as ct
import hashlib,json,os,subprocess
from functools import lru_cache
from pathlib import Path
import numpy as np
import scipy
from scipy.special import cython_special
from ..storage import sha,write_json
from .core import log_z

SOURCE=Path(__file__).with_name('allocation.cpp')
FLAGS=['-std=c++17','-O3','-Wall','-Wextra','-Wpedantic','-shared','-fPIC']


def root():return Path(os.environ.get('MTI_EDPM_WORK',str(Path(os.environ.get('MTI_BP_WORK','/data/muscat_data/jaguir26/mti_bayesian_population_runs'))/'edpm1')))/'native'


def identity():return dict(source_sha256=sha(SOURCE),flags=FLAGS,compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],scipy=scipy.__version__,gamma_ABI='double(double,double,int)')


def location():
    meta=identity();key=hashlib.sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()[:20]
    return root()/key/'allocation.so'


def build():
    lib=location();lib.parent.mkdir(parents=True,exist_ok=True)
    if lib.exists():
        if json.loads(lib.with_suffix('.json').read_text())['sha256']!=sha(lib):raise RuntimeError('corrupt allocation library')
        return lib
    with (lib.parent/'compiler.log').open('x') as log:subprocess.run(['g++',*FLAGS,str(SOURCE),'-o',str(lib)+'.part'],stdout=log,stderr=subprocess.STDOUT,check=True)
    os.rename(str(lib)+'.part',lib);write_json(lib.with_suffix('.json'),dict(identity=identity(),sha256=sha(lib)));return lib


@lru_cache(maxsize=1)
def library():
    lib=location()
    if not lib.exists():raise RuntimeError('explicit allocation build required')
    meta=json.loads(lib.with_suffix('.json').read_text())
    if meta['identity']!=identity() or meta['sha256']!=sha(lib):raise RuntimeError('stale native allocation library')
    get=ct.pythonapi.PyCapsule_GetPointer;get.restype=ct.c_void_p;get.argtypes=[ct.py_object,ct.c_char_p]
    signature=b'double (double, double, int __pyx_skip_dispatch)'
    callbacks=[get(cython_special.__pyx_capi__[name],signature) for name in ['gammainc','gammaincc']]
    h=ct.CDLL(str(lib));vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');ivec=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
    h.edpm_sweep.argtypes=[ct.c_int,vec,ivec,vec,vec,vec,ct.c_double,vec,ivec,vec,ct.c_void_p,ct.c_void_p];h.edpm_sweep.restype=ct.c_int
    h.edpm_split.argtypes=[ct.c_int,vec,ct.c_int,ivec,ct.c_int,ct.c_int,ct.c_double,vec,vec,ivec,vec,ct.c_void_p,ct.c_void_p];h.edpm_split.restype=ct.c_int
    h.edpm_logm.argtypes=[ct.c_double]*4+[vec,ct.c_void_p,ct.c_void_p];h.edpm_logm.restype=ct.c_double
    return h,callbacks


def parameters(p):return np.array([p.mean_precision,p.variance_shape,p.variance_scale,p.variance_min,p.variance_max,p.alpha,float(log_z(p.variance_shape,p.variance_scale,p))])


def sweep(s):
    h,callbacks=library();N=len(s.x);labels=np.ascontiguousarray(s.labels,dtype=np.int32);order=np.ascontiguousarray(s.rng.permutation(N),dtype=np.int32);u=s.rng.random(N)
    rc=h.edpm_sweep(N,s.x,labels,s.n,s.s,s.t,s.g,parameters(s.p),order,u,*callbacks)
    if rc:raise ArithmeticError('native allocation sweep unresolved '+str(rc))
    s.labels=labels


def proposal(x,members,i,j,g,p,rng=None,forced=None):
    h,callbacks=library();N=len(x);sides=np.full(N,-1,np.int32);u=np.zeros(N) if rng is None else rng.random(N)
    if forced is not None:
        for k,v in forced.items():sides[k]=v
    output=np.empty(1);members=np.ascontiguousarray(sorted(members),dtype=np.int32)
    rc=h.edpm_split(N,x,len(members),members,i,j,g,parameters(p),u,sides,output,*callbacks)
    if rc:raise ArithmeticError('native split proposal unresolved '+str(rc))
    return {int(k):int(sides[k]) for k in members},float(output[0])
