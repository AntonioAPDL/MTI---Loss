"""Independent posterior predictive reference checks, without new datasets."""
import unittest,math
import mpmath as mp
from .predictive_oracle import variance_exponential

class Tests(unittest.TestCase):
 def test_physical_V_exponential_high_precision(self):
  with mp.workdps(50):
   for A,B,cap,c in [(3,.25,.25,10),(5,.4,.25,2.5),(3.5,.3,4,0),(4,2,.25,1.2)]:
    den=mp.gammainc(A,mp.mpf(str(B))/mp.mpf(str(cap)),mp.inf)/mp.mpf(str(B))**A
    expected=mp.quad(lambda v:mp.exp(c*v)*v**(-A-1)*mp.exp(-B/v) if v else 0,[0,cap/10,cap/2,cap])/den
    self.assertAlmostEqual(variance_exponential(A,B,cap,c),float(expected),delta=1e-8*max(1,abs(float(expected))))
