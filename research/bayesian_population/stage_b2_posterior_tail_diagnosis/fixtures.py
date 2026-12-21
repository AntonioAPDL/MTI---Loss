"""Locked deterministic engineering inputs and prospective external truths."""
import math
import numpy as np
from scipy.special import ndtri,ndtr
from .common import CONFIG
from ..engines import generator

def fixture(spec):
 n=spec['n'];z=.65*ndtri((np.arange(n)+.5)/n)
 if spec['kind']=='remote':z[-1]=4. if spec['domain']=='real' else 2.
 if spec['kind']=='tiny-exact':z=np.array([-.4,-.1,.2,1.6]) if spec['domain']=='real' else np.array([-.4,-.1,.2,1.])
 return z if spec['domain']=='real' else np.exp(z)
def coordinates(domain,mechanism=False):
 if mechanism:
  sep=CONFIG['mechanisms']['separation_real' if domain=='real' else 'separation_positive'];t=sep/2
  action=(-2.,2.) if domain=='real' else (math.exp(-2.),math.exp(2.))
 else:t=2. if domain=='real' else 1.;action=(-1.6,1.6) if domain=='real' else (math.exp(-1.6),math.exp(1.6))
 return (t if domain=='real' else math.exp(t)),action

def mechanism(spec):
 c=CONFIG['mechanisms'];domain=spec['domain'];count=0 if spec['cell']=='body-only' else int(spec['cell'][-1]);n=c['n'];epsilon=0. if spec['cell']=='body-only' else c['epsilon'];sep=c['separation_real' if domain=='real' else 'separation_positive']
 rng=generator(CONFIG['seeds']['master'],440,0 if domain=='real' else 1,['body-only','tail0','tail1','tail3'].index(spec['cell']),spec['replicate'])
 z=np.r_[rng.normal(size=n-count),rng.normal(sep,math.sqrt(c['remote_variance']),count)];labels=np.r_[np.zeros(n-count,int),np.ones(count,int)];order=rng.permutation(n);z=z[order];labels=labels[order]
 y=z if domain=='real' else np.exp(z)
 return y,dict(weights=[1-epsilon,epsilon],theta=[0.,sep],variance=[1.,c['remote_variance']],count=count,labels=labels.tolist(),conditional_count=True)

def truth_linear(law,domain,threshold,action):
 # Direct scipy distributions supply an independent truth path to primary
 # kernel calculations, with scipy.integrate quadrature in verification.
 from scipy.stats import norm,lognorm
 weights=np.asarray(law['weights']);theta=np.asarray(law['theta']);v=np.asarray(law['variance']);dist=norm(loc=theta,scale=np.sqrt(v)) if domain=='real' else lognorm(s=np.sqrt(v),scale=np.exp(theta))
 mean=dist.mean();second=dist.var()+mean**2;tail=dist.sf(threshold);C=dist.cdf(action[1])-dist.cdf(action[0])
 if domain=='real':
  a=(threshold-theta)/np.sqrt(v);tail1=theta*tail+np.sqrt(v)*norm.pdf(a);tail2=(theta**2+v)*tail+np.sqrt(v)*(theta+threshold)*norm.pdf(a)
  aa=(action[0]-theta)/np.sqrt(v);bb=(action[1]-theta)/np.sqrt(v);A=theta*C+np.sqrt(v)*(norm.pdf(aa)-norm.pdf(bb))
 else:
  tail1=np.exp(theta+v/2)*norm.sf((math.log(threshold)-theta-v)/np.sqrt(v));tail2=np.exp(2*theta+2*v)*norm.sf((math.log(threshold)-theta-2*v)/np.sqrt(v));A=np.exp(theta+v/2)*(norm.cdf((math.log(action[1])-theta-v)/np.sqrt(v))-norm.cdf((math.log(action[0])-theta-v)/np.sqrt(v)))
 linear=weights@np.stack([mean,second,tail,tail1,tail2,C,A],axis=-1);mu,M2,tail,tail1,tail2,C,A=linear;sd=math.sqrt(M2-mu*mu);D=(A/C-mu)/sd
 return dict(mu=mu,M2=M2,SD=sd,tail_mass=tail,tail_M1=tail1,tail_M2=tail2,content=C,displacement=D,q=bool(C>=.9 and abs(D)<=.1),tail_centered_share=(tail2-2*mu*tail1+mu*mu*tail)/(sd*sd))
