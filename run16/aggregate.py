from runner import *
from scoring import *
import mpmath as mp
def high(l,a,b):
 with mp.workdps(65):
  m=mp.mpf;E=mp.exp;G=lambda x:mp.erfc(-x/mp.sqrt(2))/2
  def one(x):
   if l=='Gamma2':return 1-(1+x)*E(-x),2-(2+2*x+x*x)*E(-x),2,6
   if l in ('Exp','Shift100','Shift20','Shift12','Shift50p013','Below','Above','Overlap','Diffuse'):
    r,h,k={'Exp':('0',0,1),'Shift100':('.015',100,1),'Shift12':('.012',100,1),'Shift20':('.015',20,1),'Shift50p013':('.013',50,1),'Below':('.01',100,1),'Above':('.014',100,1),'Overlap':('.02',6,1),'Diffuse':('.015',40,10)}[l]
    r=m(r);t=l in ['Below','Above','Overlap','Diffuse'];v=E(-10) if t else 0
    y=min(x,10) if t else x;z=max((x-h)/k,0);f=1-E(-z)
    return ((1-r)*(1-E(-y))/(1-v)+r*f,(1-r)*(1-(1+y)*E(-y))/(1-v)+r*(h*f+k*(f-z*E(-z))),(1-r)*(1-11*v)/(1-v)+r*(h+k),(1-r)*(2-122*v)/(1-v)+r*(h*h+2*h*k+2*k*k))
   if l=='Stretch':
    h=m('1.25');u=mp.sqrt(2)*mp.erfinv(m('.98'));q=E(h*u);A=E(h*h/2);B=E(2*h*h)
    v=A*G(h-u);s=A+2*(v-q/100);y=x*s;z=mp.log(min(y,q)+max(y-q,0)/3)/h
    return G(z),(A*G(z-h) if y<=q else 3*A*G(z-h)-2*(A-v)-2*q*(G(z)-m('.99')))/s,1,(B+8*B*G(2*h-u)-12*q*v+q*q/25)/s**2
   par=[(m('.85'),1/m('1.45'),m('.5')),(m('.15'),4/m('1.45'),m('.7'))] if l=='Mixture' else [(1,1,m(l[2:])/100)]
   v=np.array([0]*4,dtype=object)
   for r,t,h in par:
    z=mp.log(x/t)/h+h/2;v+=np.array([r*G(z),r*t*G(z-h),r*t,r*t*t*E(h*h)])
   return v
  x,y,mu,s=one(m(float(a)));u,v,_,_=one(m(float(b)));p=u-x;d=((v-y)/p-mu)/mp.sqrt(s-mu**2)
  return float(p),float(d),p>=m('.9'),abs(d)<=m('.1')
def meanse(x):return [np.nanmean(x),np.nanstd(x,ddof=1)/np.sqrt(np.isfinite(x).sum())]
def get(c,p):
 d=Path('fits' if p else 'dry');L=pd.read_csv(d/'ledger.csv');V=[];M=[]
 for r in L[L.cell==c].itertuples():
  f=d/f'{c:03}_{r.start:05}.npz';assert digest(f)==r.sha
  with np.load(f) as z:V.append(z['pred']);M.append(z['meta'])
 return np.vstack(V),np.vstack(M)
def decideclaim(y,a,b):
 if not np.isfinite(y).all():return np.nan,False
 u=paired(y)
 return u,bool(a>=.95 and b>=.95 and u<0)
def reportP(c,p):
 l=schedule.loc[c,'population'];v,m=get(c,p);n=len(m);idx=v[:,0].astype(int);x=v[:,2:4]/m[idx,1,None]
 S=scores(l,x);flags=[]
 for j in np.flatnonzero((abs(S[:,1]-.9)<1e-10)|(abs(abs(S[:,2])-.1)<1e-10)):
  u,d,t1,t2=high(l,*x[j]);flags.append([l,idx[j],v[j,1],*S[j,1:],u,d,t1,t2]);S[j,1:]=u,d,t1,t2,t1 and t2
 H=[];groups=[];T={};bound={}
 for i,name in enumerate(methods):
  sel=v[:,1]==i;I=idx[sel];w=v[sel,4];q=S[sel];z=np.zeros((n,7))
  np.add.at(z,I,w[:,None]*np.c_[q,abs(q[:,2])])
  ok=np.bincount(I,minlength=n)>0;z[~ok,:3]=np.nan;z[~ok,-1]=np.nan
  assert np.isfinite(z[ok]).all()
  T[name]=z;W,P,D,C,M,J,AD=z.T;bound[name]=lower(min(1,J.mean()),n) if name in primary else np.nan
  fallback=(v[sel,5]<0).mean() if i>=5 else np.nan
  H.append(dict(law=l,method=name,N=n,available=ok.mean(),J=J.mean(),lower=bound[name],seJ=meanse(J)[1],W=meanse(W)[0],seW=meanse(W)[1],p50=weighted_quantile(q[:,0],w,.5),p90=weighted_quantile(q[:,0],w,.9),p99=weighted_quantile(q[:,0],w,.99),content=C.mean(),balance=M.mean(),mass=np.nanmean(P),shift=np.nanmean(D),absShift=np.nanmean(AD),fallback=fallback))
  if m[:,2].min()>=0:
   for y,k in [('latent',m[:,2]),('proxy10',m[:,3])]:
    for a,test in [('0-2',k<=2),('3-4',(k>=3)&(k<=4)),('5+',k>=5)]:
     groups.append([l,name,y,a,test.sum(),J[test].mean() if test.any() else np.nan,np.mean(W[test]) if test.any() else np.nan])
 if p:np.savez_compressed('out/pairs_'+l,**{k:T[k] for k in primary},counts=m[:,2:4])
 y=T['Strict']-T['Dense'];d=y[:,0];j=y[:,5];a=abs(d);ix=np.argsort(-a)[:int(np.ceil(n*.01))]
 up,win=decideclaim(d,bound['Strict'],bound['Dense']) if p else (np.nan,False)
 return H,[[l,*meanse(d),up,win,*meanse(j),a[ix].sum()/a.sum() if a.sum() else 0,d[ix].sum()/n,np.max(a)]],groups,flags
def reportF(c,p):
 v,m=get(c,p);l=schedule.loc[c,'population'];n=len(m);idx=v[:,0].astype(int)
 r=pd.DataFrame(v[:,1:],columns=fcols);names0=fcols[1:-5];r[names0]=r[names0].values/m[idx,1,None]
 A=[];U=[]
 for e in eta:
  z=r[r.eta==e];t=pop(l,e);s=t[4];w0=pop(l,1.)[2];tie=(l=='box' and e>0) or (l=='split' and e>=.25)
  for k in acts:
   y=z[[k+'L',k+'U']].values;ok=np.isfinite(y).all(1)
   row=dict(law=l,n=schedule.loc[c,'n'],eta=e,method=k,available=ok.sum()/n,tied=tie)
   if ok.any():
    y=y[ok];W,P,D=scores(l,y)[:,:3].T
    for key,v0 in dict(W=W,price=W-w0/s,maeW=abs(W-t[2]/s),maeL=abs(y[:,0]-t[0])/s,maeU=abs(y[:,1]-t[1])/s,mass=P,shift=D,absShift=abs(D),shortfall=np.maximum(.9-P,0),excess=np.maximum(abs(D)-e,0)).items():
     if tie and key in ('maeL','maeU'):continue
     row[key],row['se_'+key]=meanse(v0)
   A.append(row)
  for k,target in zip(['L','U','W','Price'],[*t[:3],t[2]-w0]):
   if tie and k in ('L','U'):continue
   lo,med,hi=z[['lo'+k,'med'+k,'hi'+k]].values.T
   U.append([l,schedule.loc[c,'n'],e,k,target,*meanse(((lo<=target+1e-12*s)&(hi>=target-1e-12*s)).astype(float)),*meanse(abs(med-target)/s),*meanse((hi-lo)/s),*meanse(z.pact),z.elo.mean(),z.ehi.mean(),z.envlo.mean(),z.envhi.mean()])
 return A,U
def aggregate(p):
 out=Path('out' if p else 'smoke');out.mkdir(exist_ok=True)
 A=[];U=[];H=[];T=[];G=[];F=[]
 for c in schedule.index:
  if c<100:
   h,t,g,f=reportP(c,p);H+=h;T+=t;G+=g;F+=f
  else:
   h,t=reportF(c,p);A+=h;U+=t
 assert len(A)==2016 and len(H)==135
 for k,v,col in [('function',A,None),('coverage',U,'law n eta key truth coverage seCoverage mae seMAE length seLength binding seBinding elo ehi envlo envhi'),('protection',H,None),('contrasts',T,'law dW seW upper passBoth dJ seJ topAbsShare topSignedContribution maxAbs'),('groups',G,'law method countSource group N J W'),('near',F,'law id methodIndex mass shift cp mp J massHP shiftHP cpHP mpHP')]:
  pd.DataFrame(v,columns=col.split() if col else None).to_csv(out/(k+'.csv'),index=False)
 print('tables',len(A),len(U),len(H),len(T),len(G),len(F))
if __name__=='__main__':
 if sys.argv[1]=='test':
  for l in schedule.population[:15]:
   y=np.array([.1,5.]);z=scores(l,y);np.testing.assert_allclose(high(l,*y)[:2],z[1:3],atol=1e-11)
  assert not decideclaim(np.r_[np.nan,np.zeros(11999)],1,1)[1]
  assert decideclaim(np.zeros(12000),1,1)==(0,False)
  assert not decideclaim(-np.ones(12000),.9499,1)[1]
  assert weighted_quantile([2,5],[.55,.45],.5)==2 and .90>=.9 and abs(-.10)<=.10
  aggregate(False)
 else:aggregate(True)
