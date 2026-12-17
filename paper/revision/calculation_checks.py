import mpmath as m
import numpy as np
m.mp.dps=85
Phi=lambda z:m.erfc(-z/m.sqrt(2))/2
c=m.mpf('.9')
def F(x,h):return Phi((m.log(x)+h*h/2)/h)
def H(x,h):return Phi((m.log(x)-h*h/2)/h)
def density(x,h):return m.exp(-((m.log(x)+h*h/2)/h)**2/2)/(x*h*m.sqrt(2*m.pi))
# Solve in measurement endpoints, without the note's probability-window parametrization.
def equations(L,U,h):
 return F(U,h)-F(L,h)-c,density(U,h)-density(L,h),(H(U,h)-H(L,h))/c-1+m.mpf('.1')*m.sqrt(m.expm1(h*h))
L,U,h=m.findroot(equations,(m.mpf('.7'),m.mpf('1.29'),m.mpf('.184')))
print('Independent endpoint-coordinate contact root',m.nstr(h,24))
assert abs(h-m.mpf('0.1842407454855110302231'))<m.mpf('1e-22')
assert abs(m.quad(lambda x:density(x,h),[L,U])-c)<m.mpf('1e-75')
assert abs(m.quad(lambda x:x*density(x,h),[L,U])/c-1+m.mpf('.1')*m.sqrt(m.expm1(h*h)))<m.mpf('1e-75')
# Normal/exponential integral check and Gaussian-root canonical coefficients.
q=m.mpf('.8');sr=m.mpf('.7');xi=(1-2*q)/(q*(1-q));phi=2/(q*(1-q))
def mix(e):
 return m.quad(lambda v:m.exp(-(e-xi*v)**2/(2*phi*sr*v)-v/sr)/(sr*m.sqrt(2*m.pi*phi*sr*v)),[0,1,m.inf])
def rho(e):return e*(q if e>=0 else q-1)
base=mix(0)
for e in map(m.mpf,['-.8','.2','1.4']):assert abs(mix(e)/base-m.exp(-rho(e)/sr))<m.mpf('1e-40')
x=np.array([-.7,.1,1.3,2.]);v=np.array([.4,.9,.6,1.1]);b=.3;lam=.25
for delta in [-.2,0,.2]:
 d=x-b;ww=1/(float(phi*sr)*v)
 Q=lam+(ww*d*d).sum(); HH=(ww*d*(x*d-float(xi)*v)).sum()+len(x)*float(q)*delta/float(sr)
 def neg(a):return .5*lam*a*a+.5*(ww*((x-a)*d-float(xi)*v)**2).sum()-len(x)*float(q)*delta*a/float(sr)
 for aa in [-1.,.2,1.8]:np.testing.assert_allclose(neg(aa)-neg(0),.5*Q*aa*aa-HH*aa,atol=1e-12)
print('Direct density integrals, fixed-target normal/exponential identity and both-sign Gaussian canonical tilt: PASS')
# Uniform law directional thresholds and remote-component limiting counterexample.
eta=m.mpf('.1');r=eta/m.sqrt(3);a=eta**2/(1+eta**2)
assert r>a and 2*eta**2*(1-r)**2/r<1
for weight in map(m.mpf,['.01','.0105','.02']):assert m.sqrt(weight/(1-weight))>eta
print('Uniform-law critical-tail check and remote-mixture necessity stress: PASS')
