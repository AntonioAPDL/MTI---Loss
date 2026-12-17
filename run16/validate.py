from runner import *
from certificate import bounds
from fractions import Fraction as R
for c in range(100,124):
 x,a,k,s=generate(c,4,fixtures)
 z=batch(x,s,100,eta);ref=path(x,s,100,eta)
 for key in z:np.testing.assert_array_equal(z[key],ref[key])
print('24 paths of 100 draws x 12 x 13 identical')
assert bounds(301)[1]<R(19,20)<=bounds(302)[0] and bounds(500,1)[0]>=R(19,20)>bounds(500,2)[1]
print('rational bounds OK')
