"""Independent multiprecision closed-action and moment verification."""
import math,json
import mpmath as mp
from .common import OUT,SOURCE,CONFIG,write,git,sha,accounting
from .bank_reader import Reader
from ..distributions import MixtureDraw

def reference(d,lo,hi):
 with mp.workdps(70):
  w,t,v=[[mp.mpf(str(x)) for x in a] for a in [d.weights,d.loc,d.variance]]
  den=mp.fsum(w);w=[x/den for x in w]
  o,s,lo,hi=map(lambda x:mp.mpf(str(x)),[d.offset,d.scale,lo,hi])
  means=t if d.domain=='real' else [mp.exp(a+b/2) for a,b in zip(t,v)]
  variances=v if d.domain=='real' else [mp.exp(2*a+b)*mp.expm1(b) for a,b in zip(t,v)]
  mean0=mp.fsum(a*b for a,b in zip(w,means));mean=o+s*mean0
  sigma=s*mp.sqrt(mp.fsum(a*(b+(m-mean0)**2) for a,b,m in zip(w,variances,means)))
  def mass(a,b):
   if a>=0:return (mp.erfc(a/mp.sqrt(2))-mp.erfc(b/mp.sqrt(2)))/2
   return (mp.erfc(-b/mp.sqrt(2))-mp.erfc(-a/mp.sqrt(2)))/2
  C=mp.mpf(0);M=mp.mpf(0)
  if d.domain=='positive' and hi<=o:return dict(mean=float(mean),sd=float(sigma),content=0.,displacement=None)
  for weight,theta,var in zip(w,t,v):
   sd=mp.sqrt(var)
   if d.domain=='real':a=((lo-o)/s-theta)/sd;b=((hi-o)/s-theta)/sd
   else:
    a=-mp.inf if lo<=o else (mp.log((lo-o)/s)-theta)/sd
    b=(mp.log((hi-o)/s)-theta)/sd
   c=mass(a,b)
   if d.domain=='real':first=theta*c+sd*(mp.exp(-a*a/2)-mp.exp(-b*b/2))/mp.sqrt(2*mp.pi)
   else:first=mp.exp(theta+var/2)*mass(a-sd,b-sd)
   C+=weight*c;M+=weight*(o*c+s*first)
  return dict(mean=float(mean),sd=float(sigma),content=float(C),displacement=float((M/C-mean)/sigma) if C>0 else None)

def check(d,action,label):
 ref=reference(d,*action);actual=d.closed_interval_stats(*action)
 mass_error=abs(float(actual['mass'])-ref['content'])
 mean_error=abs(d.mu-ref['mean'])/d.sigma;sd_error=abs(d.sigma/ref['sd']-1)
 de=None if ref['displacement'] is None else abs(float(actual['standardized_displacement'])-ref['displacement'])
 passed=mass_error<=1e-10 and mean_error<=1e-8 and sd_error<=1e-8 and (de is None or de<=1e-8)
 return dict(id=label,status='PASS' if passed else 'UNRESOLVED',action=action,content_error=mass_error,normalized_mean_error=mean_error,
  relative_sd_error=sd_error,standardized_displacement_error=de,reference=ref,reference_dps=70,
  scope='Finite-prefix moment/content/displacement evaluation; full residual uncertainty remains a separate analytical envelope')

def main():
 reader=Reader();sol=json.loads((OUT/'SOLVE_COMPLETE.json').read_text());folder=__import__('pathlib').Path(sol['path']);rows=[]
 for ident in CONFIG['high_precision_bank_IDs']:
  r=json.loads((folder/('case-'+'-'.join(map(str,ident))+'.json')).read_text());K=r['K']
  pop=reader.load(ident,K) if K<=r['original_K'] else reader.continuation(ident,K)
  centered=pop.centered();d=MixtureDraw(centered.weights,centered.loc+pop.g,centered.variance,ident[0])
  rows.append(check(d,[-2,2] if ident[0]=='real' else [.5,2],ident))
 for r in json.loads((SOURCE/'fixtures.json').read_text())['holdout']:
  o,s=r.get('offset',0),r.get('scale',1)
  d=MixtureDraw(r['w'],r['theta'],r['v'],r['domain'],offset=o,scale=s)
  action=[o+s*x for x in ([-2,2] if r['domain']=='real' else [.5,2])]
  rows.append(check(d,action,r['id']))
 receipt=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'UNRESOLVED',N=len(rows),rows=rows,
  source_commit=git('rev-parse','HEAD'),source_sha256=sha(__file__),reference='Independent mpmath 70-digit scalar erfc and direct closed-interval integrals; no primary helper')
 write('FIXED_ACTION_AUDIT.json',receipt);print(json.dumps(dict(status=receipt['status'],N=len(rows))),flush=True)
if __name__=='__main__':
 with accounting('B1R-independent-fixed-action-audit'):main()
