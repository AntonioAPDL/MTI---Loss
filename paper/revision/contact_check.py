import mpmath as m
m.mp.dps=85
c=m.mpf('.9');Phi=lambda x:m.erfc(-x/m.sqrt(2))/2
phi=lambda x:m.exp(-x*x/2)/m.sqrt(2*m.pi)
zq=lambda p:m.sqrt(2)*m.erfinv(2*p-1)
eta=lambda h,z:(1-(Phi(z-2*h)-Phi(-z-2*h))/c)/m.sqrt(m.expm1(h*h))
h,z=m.findroot(lambda h,z:(Phi(z-h)-Phi(-z-h)-c,eta(h,z)-m.mpf('.1')),(.184,1.673))
u=Phi(-h-z); Q=lambda t:m.exp(h*zq(t)-h*h/2)
d=lambda t:((Phi(zq(t+c)-h)-Phi(zq(t)-h))/c-1)/m.sqrt(m.expm1(h*h))
w=lambda t:Q(t+c)-Q(t)
L=Q(u);U=Q(u+c);sd=m.sqrt(m.expm1(h*h))
f=lambda x:phi((m.log(x)+h*h/2)/h)/(x*h)
fp=lambda x:-f(x)*(1+(m.log(x)+h*h/2)/h**2)/x
f0=f(L);K=(fp(L)-fp(U))/f0**3;D=w(u)/(c*sd);A=K/(2*D**2)
print(*(f'{k} = {m.nstr(v,22)}' for k,v in [('h',h),('z',z),('u0',u),('L',L),('U',U),('sd',sd),('d',d(u)),('w',w(u)),('f0',f0),('wprime',m.diff(w,u)),('wcurv',K),('dprime',D),('A',A),('A/sd',A/sd),('wcurv diff',K-m.diff(w,u,2)),('dprime diff',D-m.diff(d,u))]),sep='\n')
for eps in map(m.mpf,['.02','.01','.001','.0001','.00001','.000001','.00000001']):
 t=m.findroot(lambda t:d(t)+m.mpf('.1')-eps,(u,u+eps/D))
 print(m.nstr(eps),m.nstr(t-u,14),m.nstr((w(t)-w(u))/eps**2,15),m.nstr((w(t)-w(u))/(eps**2*A),15))
print('root n sd of width',m.sqrt(c*(1-c))/f0)
print('cube root typical start scale empirical', (m.sqrt(2)/f0/(K/2))**(m.mpf(2)/3))
# Reflection: Q_R(t)=-Q(1-t), d_R(u)=-d(1-c-u).
uR=1-c-u
wR=lambda t:w(1-c-t)
dR=lambda t:-d(1-c-t)
assert abs(dR(uR)-m.mpf('.1'))<m.mpf('1e-70')
assert abs(m.diff(wR,uR,2)-K)<m.mpf('1e-70')
assert abs(m.diff(dR,uR)-D)<m.mpf('1e-70')
for eps in map(m.mpf,['.01','.001','.0001','.000001']):
 t=m.findroot(lambda t:d(t)+m.mpf('.1')-eps,(u,u+eps/D))
 tR=m.findroot(lambda t:dR(t)-m.mpf('.1')+eps,(uR,uR-eps/D))
 assert abs(t+tR-(1-c))<m.mpf('1e-70')
 assert abs(wR(tR)-w(t))<m.mpf('1e-70')
assert abs(K-m.diff(w,u,2))<m.mpf('1e-70')
assert abs(D-m.diff(d,u))<m.mpf('1e-70')
assert abs(f(L)-f(U))<m.mpf('1e-70')
assert abs((w(t)-w(u))/(eps**2*A)-1)<m.mpf('3e-6')
print('Reflection, equal density, derivatives and quadratic convergence: passed.')
