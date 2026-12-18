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
    return dict(source_sha256=sha(SOURCE),compiler=compiler_version(),flags=FLAGS,ABI='mti_path_v2/16; queries_v1/5; quantiles_v1/4')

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
        with (d/'compiler.log').open('x') as f:subprocess.run(['g++',*FLAGS,str(SOURCE),'-o',str(part)],stdout=f,stderr=subprocess.STDOUT,check=True)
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
        h=ct.CDLL(str(lib));f=h.mti_path_v2;vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
        f.argtypes=[ct.c_int,vec,vec,vec,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_int,vec,vec];f.restype=ct.c_int;_HANDLES[key]=f
    return _HANDLES[key]

def parameters(draw):
    if not isinstance(draw,MixtureDraw):raise ValueError('mixture draw required')
    arrays=[np.array(v,dtype=float,order='C',copy=True) for v in [draw.weights,draw.loc,draw.variance]]
    w,m,v=arrays
    if (w.ndim!=1 or not w.size or m.shape!=w.shape or v.shape!=w.shape or
            not all(np.isfinite(a).all() for a in arrays) or (w<0).any() or abs(w.sum()-1)>1e-12 or (v<=0).any() or
            draw.domain not in ('real','positive') or not np.isfinite([draw.offset,draw.scale,draw.sigma]).all() or draw.scale<=0 or draw.sigma<=0):
        raise ValueError('invalid or mutated bridge input')
    return arrays


def path(draw,etas,c=.9,relative_gap=1e-6,max_evaluations=65536):
    if not isinstance(draw,MixtureDraw):raise ValueError('mixture draw required')
    e=np.ascontiguousarray(np.r_[np.inf,np.asarray(etas,float)])
    if (e.ndim!=1 or len(e)<2 or np.isnan(e).any() or (e<0).any() or not 0<c<1 or not np.isfinite(relative_gap) or relative_gap<=0 or not isinstance(max_evaluations,(int,np.integer)) or not 3<=max_evaluations<=2147483647):raise ValueError('invalid controls')
    output=np.empty((len(e),16));params=parameters(draw)
    rc=library()(len(draw.weights),*params,int(draw.domain=='positive'),c,draw.sigma/draw.scale,relative_gap,max_evaluations,len(e),e,output)
    if rc:raise ArithmeticError('native mixture path unresolved: '+{2:'invalid or unrepresentable input',3:'numerical inversion/feasibility unresolved',4:'evaluation budget exhausted',5:'numeric overflow'}.get(rc,'unknown status '+str(rc)))
    out=[];free=output[0,2]*draw.scale
    free_L,free_U=draw.offset+draw.scale*output[0,:2]
    if not np.isfinite([free_L,free_U,free]).all():raise ArithmeticError('unrepresentable unconstrained endpoints')
    free_gap=output[0,6]*draw.scale+abs(float(free_U-free_L)-float(free))+abs(float(np.spacing(free_L)))+abs(float(np.spacing(free_U)))
    free_ok=output[0,12]==0 and free_gap<=relative_gap*draw.sigma
    for eta,r in zip(e[1:],output[1:]):
        L,U=draw.offset+draw.scale*r[:2];width=r[2]*draw.scale;gap=r[6]*draw.scale;price=width-free;error=gap+free_gap
        if price< -error-1e-10*draw.sigma:raise ArithmeticError('negative price exceeds numeric error')
        if not np.isfinite([L,U,width]).all() or U<L or (draw.domain=='positive' and r[3]>0 and L<=draw.offset):raise ArithmeticError('unrepresentable physical endpoints')
        roundoff=abs(float(U-L)-float(width))+abs(float(np.spacing(L)))+abs(float(np.spacing(U)))
        gap+=roundoff;error+=roundoff
        s=draw.closed_interval_stats(L,U)
        if abs(float(s['displacement']))>eta*draw.sigma+1e-8*draw.sigma or abs(float(s['mass'])-c)>1e-10:raise ArithmeticError('independent candidate audit failed')
        out.append(dict(eta=float(eta),L=float(L),U=float(U),width=float(width),start=float(r[3]),displacement=float(r[4]*draw.scale),mass=c,
            closed_mass=float(s['mass']),closed_displacement=float(s['displacement']),numerical_gap=float(gap),evaluations=int(r[7]),cache_hits=int(r[8]),monotone_prunes=int(r[9]),quantile_calls=int(r[10]),shape_certificate=int(r[11]),
            status='numerical_gap_met' if r[12]==0 and gap<=relative_gap*draw.sigma and free_ok else 'unresolved_global_gap',quantile_width_enclosure=float(r[13]*draw.scale),
            free_L=float(draw.offset+draw.scale*output[0,0]),free_U=float(draw.offset+draw.scale*output[0,1]),free_displacement=float(draw.scale*output[0,4]),
            price=max(0,float(price)),raw_price=float(price),price_error_bound=float(error),free_width=float(free),free_status='numerical_gap_met' if free_ok else 'unresolved_global_gap',
            active=bool(abs(abs(r[4]*draw.scale)-eta*draw.sigma)<=1e-8*draw.sigma),boundary_width_error=float(r[14]*draw.scale),mode_width_error=float(r[15]*draw.scale),backend='native_v2_experimental',tie='near-ties not excluded' if r[11]==0 else False,posterior_draw=draw.metadata))
    return out


def queries(draw,x):
    return _query(draw,x,False)

def quantiles(draw,p):
    return _query(draw,p,True)

def _query(draw,values,inverse):
    if not isinstance(draw,MixtureDraw):raise ValueError('mixture required')
    original=np.asarray(values,float);shape=original.shape
    if np.isnan(original).any() or (inverse and (not np.isfinite(original).all() or ((original<0)|(original>1)).any())):raise ValueError('invalid query')
    if original.size==0:raise ValueError('nonempty query required')
    args=np.ascontiguousarray(original.ravel() if inverse else ((original-draw.offset)/draw.scale).ravel())
    columns=4 if inverse else 5;output=np.empty((len(args),columns))
    # The already verified library path and source/compiler identity are shared.
    library();key=hashlib.sha256(json.dumps(identity(),sort_keys=True).encode()).hexdigest()[:20]
    handle=ct.CDLL(str(directory()/'native'/key/'mixture.so'))
    f=getattr(handle,'mti_quantiles_v1' if inverse else 'mti_queries_v1')
    vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int,vec,vec,vec,ct.c_int,ct.c_int,vec,vec];f.restype=ct.c_int
    params=parameters(draw)
    rc=f(len(draw.weights),*params,int(draw.domain=='positive'),len(args),args,output)
    if rc:raise ArithmeticError('native query unresolved')
    if inverse:
        interior=(args>0)&(args<1)
        tolerance=np.minimum(2e-14,2e-12*np.minimum(args,1-args))
        if np.any(abs(output[interior,3])>tolerance[interior]):raise ArithmeticError('quantile probability residual unresolved')
        with np.errstate(over='raise',invalid='raise'):output[:,:3]=draw.offset+draw.scale*output[:,:3]
        if np.any(~np.isfinite(output[interior,:3])) or (draw.domain=='positive' and np.any(output[interior,0]<=draw.offset)):raise ArithmeticError('physical quantile not representable')
        return output.reshape(*shape,columns)
    h=output[:,2].copy();h2=output[:,3].copy();p=output[:,0]
    output[:,2]=draw.offset*p+draw.scale*h
    output[:,3]=draw.offset**2*p+2*draw.offset*draw.scale*h+draw.scale**2*h2
    output[:,4]/=draw.scale
    if not np.isfinite(output).all():raise ArithmeticError('physical moment or density not representable')
    return output.reshape(*shape,columns)
