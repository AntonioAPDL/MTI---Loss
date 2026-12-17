"""Engineering rehearsal only. Executes two microbatches per cell and replays interrupted writes."""
from design import *
from scoring import scoreP,scoreF,primary
from concurrent.futures import ProcessPoolExecutor
import tempfile,hashlib,os,resource
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def write(t):
 folder,cell,j=t
 f=folder/f'{cell}_{j}.csv'
 h=f.with_suffix('.sha256')
 if f.exists() and h.exists():
  assert digest(f)==h.read_text()
  return digest(f)
 x,a,k,s=generate(cell,j,fixtures)
 if cell<100:v=pd.DataFrame(protect(x,s),columns=pcols)
 else:v=pd.DataFrame(functional(x,s,32),columns=fcols)
 tmp=f.with_suffix('.part');v.to_csv(tmp,index=False);os.replace(tmp,f)
 h.write_text(digest(f));return digest(f)
def rehearsal():
 with tempfile.TemporaryDirectory() as d:
  folder=Path(d)
  keys=[(folder,c,j) for c in schedule.index for j in [2,3]]
  with ProcessPoolExecutor(4) as pool:
   h=list(pool.map(write,keys))
   for _,c,j in keys[::5]:
    (folder/f'{c}_{j}.csv').unlink()
   assert list(pool.map(write,keys))==h
  for i in (1,32,77):
   _,c,j=keys[i];(folder/f'{c}_{j}.csv').unlink()
   assert write(keys[i])==h[i]
  assert len(list(folder.glob('*.csv')))==len(keys)==len(set(keys))
  for dig,(_,c,j) in zip(h,keys):
   f=folder/f'{c}_{j}.csv';assert dig==digest(f)
   z=pd.read_csv(f,float_precision='round_trip')
   if c<100:
    assert set(z.method)==set(primary+['Ref463','Hybrid','Old','Ladder'])
    assert np.isclose(z[z.method=='Dense'].weight.sum(),1)
    assert not z[z.method!='Dense'].method.duplicated().any()
   else:assert np.array_equal(z.eta,eta)
  nf=npop=0
  for _,c,j in keys:
   z=pd.read_csv(folder/f'{c}_{j}.csv',float_precision='round_trip')
   _,a,k,_=generate(c,j,fixtures);l=schedule.loc[c,'population']
   if c<100:
    z=scoreP(l,z,a);w=z[['W','contentOK','meanOK','J']].multiply(z.weight,axis=0).groupby(z.method).sum()
    assert len(w)==9 and w.J.between(-1e-10,1+1e-10).all();npop+=len(w)
   else:nf+=len(scoreF(l,z,a))
  print('verified',len(h),'files, 16 interrupted jobs, 3 serial repeats,',nf,'functional rows and',npop,'protection summaries')
  print('peak child KiB',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
if __name__=='__main__':rehearsal()
