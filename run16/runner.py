from design import *
from concurrent.futures import ProcessPoolExecutor
import ctypes as ct,time,hashlib,os,resource,sys,json
import design
fast=ct.CDLL('./fast.so').batch
fast.argtypes=[ct.c_int]*2+[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]*4;fast.restype=None
def batch(data,seed,B,etas):
 assert np.array_equal(etas,eta)
 n=len(data);s=np.ptp(data);x=(data-data[0])/s
 W=np.random.default_rng(seed).exponential(size=(B,n));z=np.empty((B,12,13))
 fast(n,B,x,W,eta,z)
 assert np.isfinite(z).all()
 for k in [0,1,4,5,9]:z[:,:,k]=z[:,:,k]*s+data[0]
 for k in [2,6,7,10]:z[:,:,k]*=s
 return dict(empirical=path(data,seed,1,eta)['empirical'],draws=z)
design.path=batch
methods=['Dense','Trim1','Range','Central','Ref463','Hybrid','Old','Ladder','Strict']
def fit(x,s,B):
 if len(x)==500 and B==0:return np.array([[methods.index(row[0]),*row[1:]] for row in protect(x,s)])
 return np.array(functional(x,s,B))
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def job(t):
 c,j0,N,p=t;d=Path('fits' if p else 'dry');f=d/f'{c:03}_{j0:05}.npz';h=f.with_suffix('.sha')
 if f.exists() and h.exists():
  assert h.read_text()==digest(f);return
 tic=time.perf_counter();rows=[];meta=[];errors=[];B=(1000 if p else 50) if c>=100 else 0
 for j in range(j0,j0+N):
  x,a,k,s=generate(c,j,16840721 if p else fixtures)
  try:
   g=fit(x,s,B)
   rows.append(np.column_stack([np.full(len(g),j),g]))
  except Exception as e:
   errors.append([j,repr(e)])
  meta.append([j,a,k,(x/a>=10).sum(),s>>32,s%(2**32)])
 v=f.with_suffix('.part')
 with v.open('wb') as fd:np.savez(fd,pred=np.vstack(rows) if rows else np.empty((0,7 if c<100 else 1+len(fcols))),meta=np.array(meta),errors=json.dumps(errors))
 os.replace(v,f);h.write_text(digest(f))
 f.with_suffix('.log').write_text(f'{time.perf_counter()-tic} {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}')
def reconcile(t):
 c,j,N,p=t;f=Path('fits' if p else 'dry')/f'{c:03}_{j:05}.npz'
 assert digest(f)==f.with_suffix('.sha').read_text()
 with np.load(f) as z:
  rows=z['pred'];m=z['meta'];e=json.loads(str(z['errors']))
 assert np.array_equal(m[:,0],np.arange(j,j+N))
 ok=np.setdiff1d(m[:,0],[r[0] for r in e])
 assert np.array_equal(np.unique(rows[:,0]),ok)
 if c<100:
  assert np.isfinite(rows).all() and (rows[:,3]>rows[:,2]).all() and (rows[:,4]>0).all()
  assert np.allclose(np.bincount((rows[:,0]*9+rows[:,1]-j*9).astype(int),weights=rows[:,4],minlength=N*9).reshape(N,9)[ok.astype(int)-j],1,rtol=0,atol=1e-10)
 else:
  assert np.array_equal(rows[:,1],np.tile(eta,len(ok))) and np.array_equal(rows[:,0],np.repeat(ok,12))
  assert np.isfinite(np.delete(rows,[6,7,8,9],axis=1)).all()
 return [c,j,N,len(rows),len(e),digest(f),*map(float,f.with_suffix('.log').read_text().split())]
def run(p):
 d=Path('fits' if p else 'dry');d.mkdir(exist_ok=True)
 jobs=[(c,j,100 if p else 2,p) for c,v in schedule.iterrows() for j in range(0,int(v.R) if p else 2,100)]
 np.random.default_rng(4421).shuffle(jobs)
 tic=time.time()
 with ProcessPoolExecutor(8) as pool:
  for i,_ in enumerate(pool.map(job,jobs)):
   if i%100==0:print(i,len(jobs),round(time.time()-tic),flush=True)
 if not p:
  for t in jobs[::10]:
   f=d/f'{t[0]:03}_00000.npz';v=digest(f);f.unlink();job(t);assert digest(f)==v
 ledger=pd.DataFrame([reconcile(t) for t in jobs],columns='cell start N rows errors sha seconds KiB'.split())
 assert ledger.N.sum()==(228000 if p else 78)
 ledger.sort_values(['cell','start']).to_csv(d/'ledger.csv',index=False)
 print(ledger[['N','rows','errors']].sum())
if __name__=='__main__':run(sys.argv[1]=='production')
