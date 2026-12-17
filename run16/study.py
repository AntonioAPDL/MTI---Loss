from core import *
def data(l,n,b,stream=0):
 return sample(l,b,stream,n,25)
def run(t):
 l,n,b,B,stream,alpha=t
 rows=[];raw,sc=data(l,n,b,stream)
 for j,(x,a) in enumerate(zip(raw,sc[:,0])):
  r=b*25+j;seed=np.random.SeedSequence([151603,l,n,r,stream]).generate_state(1,dtype=np.uint64)[0]
  z=learn(x,seed,B,alpha=alpha if l!=9 else 0)
  for k,(pp,y,dec) in enumerate(z.values()):
   units=np.array([a,a,a,1,a,a,a,a,1,a,a])
   v=y[:,:11]/units;A=np.array(list(dec.values()));A[:,:2]/=a
   rows.append(np.r_[l,n,r,k,pp[:11]/units,np.quantile(v,[.025,.5,.975],axis=0).ravel(),v.mean(0),A[:3].ravel(),min(x)/a,max(x)/a,(x/a>=100).sum(),np.quantile(y[:,11],.025),np.quantile(y[:,12],.975),np.mean(y[:,11]<=-.1+1e-11),np.mean(y[:,12]>=.1-1e-11),A[3:].ravel()])
 return np.array(rows)
def schedule():
 for n in (100,500):
  for l in range(11):
   for b in range(24 if n==100 else 40):yield l,n,b,384,0,1
def compute(tasks,file):
 with ProcessPoolExecutor(7) as pool:
  D=[]
  for j,v in enumerate(pool.map(run,tasks)):
   D.append(v)
   if j%40==0:print(j,flush=True)
 np.save('out/'+file,np.vstack(D))
if __name__=='__main__':compute(schedule(),'main')
