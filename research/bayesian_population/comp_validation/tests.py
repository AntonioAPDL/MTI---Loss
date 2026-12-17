"""Independent geometry, weighted rational, native and cache checks."""
import math,unittest
import numpy as np
from scipy.stats import norm,lognorm
from scipy.optimize import minimize_scalar
from ..distributions import MixtureDraw,WeightedDraw
from ..functional import path as oldpath
from ..engines import generator
from .optimized import CachedSolver,shape,density_bounds
from .weighted import ExactSweep,pair_oracle
from .native import build,path

class GeometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):build()

    def test_shape_dispatch(self):
        cases=[([0,1],[1,1],'real',True),([0,2],[1,1],'real',False),([0,2.001],[1,1],'real',False),([0,0],[.01,4],'real',True),([0,0],[.01,4],'positive',False),([0,1],[1,1],'positive',True),([0,1],[1,1.0000000001],'real',False)]
        for m,v,domain,expect in cases:self.assertEqual(shape(MixtureDraw([.5,.5],m,v,domain))!='unknown',expect)
        d=MixtureDraw([1,0],[0,100],[1,1]);self.assertNotEqual(shape(d),'unknown')
        d=MixtureDraw([1-1e-14,1e-14],[0,100],[1,1]);self.assertEqual(shape(d),'unknown')

    def test_analytic_normal_lognormal_all_content(self):
        for c in [.1,.5,.9,.99]:
            d=MixtureDraw([1],[.4],[1.7]);r=path(d,[0,.1,1,np.inf],c)
            for s in r:
                np.testing.assert_allclose([s['L'],s['U']],[.4+np.sqrt(1.7)*norm.ppf((1-c)/2),.4+np.sqrt(1.7)*norm.ppf((1+c)/2)],atol=2e-9)
            d=MixtureDraw([1],[.3],[.7],'positive');free=path(d,[np.inf],c)[0]
            self.assertAlmostEqual(float(d.density(free['L'])),float(d.density(free['U'])),places=9)
            self.assertGreaterEqual(free['closed_mass'],c-1e-10)

    def test_bound_enclosures_and_derivative(self):
        g=generator(601217)
        for domain in ['real','positive']:
            for _ in range(8):
                d=MixtureDraw([.2,.3,.5],g.normal(size=3),np.exp(g.normal(size=3)),domain)
                solver=CachedSolver(d,c=.6)
                for a,b in [(.001,.02),(.02,.1),(.1,.2),(.2,.399)]:
                    l,r,_=solver.node(a);ll,rr,_=solver.node(b)
                    for lo,hi in [(l,ll),(r,rr)]:
                        low,high=density_bounds(d,lo,hi);actual=d.density(np.linspace(lo,hi,201))
                        self.assertLessEqual(low,float(actual.min())+1e-14);self.assertGreaterEqual(high,float(actual.max())-1e-14)
                    lower=solver.bound(a,b)
                    actual=[solver.node(u)[2] for u in np.linspace(a,b,101)]
                    self.assertLessEqual(lower,min(actual)+1e-10*d.sigma)

    def test_multibasin_native_python_and_independent_minima(self):
        examples=[MixtureDraw([.44,.12,.44],[-4,0,4],[.002,.05,.002]),MixtureDraw([.6,.4],[-1,1],[.03,.1],'positive'),MixtureDraw([.499,.002,.499],[-5,0,5],[.01,.00001,.01])]
        for d in examples:
            c=.4;etas=[0,.03,.1,.5,1,np.inf];native=path(d,etas,c);python=CachedSolver(d,c).path(etas)
            for a,b in zip(native,python):
                self.assertEqual(a['status'],'numerical_gap_met')
                self.assertLessEqual(abs(a['width']-b['width']),a['numerical_gap']+b['numerical_gap']+1e-8*d.sigma)
            p=np.linspace(.000001,1-c-.000001,10001);q=d.quantile(np.r_[p,p+c]);ww=q[len(p):]-q[:len(p)]
            ids=np.flatnonzero((ww[1:-1]<ww[:-2])&(ww[1:-1]<=ww[2:]))+1
            ref=min(minimize_scalar(lambda u:float(np.diff(d.quantile([u,u+c]))[0]),bounds=(p[i-1],p[i+1]),method='bounded',options={'xatol':1e-14}).fun for i in ids)
            self.assertLessEqual(abs(native[-1]['width']-ref),native[-1]['numerical_gap']+1e-7*d.sigma)

    def test_full_grid_pairing_monotonic_affine_reflection(self):
        etas=[0,.03,.05,.08,.1,.12,.15,.2,.25,.3,.4,1,np.inf]
        for domain in ['real','positive']:
            d=MixtureDraw([.2,.8],[-1,1],[.4,.1],domain);a=path(d,etas)
            b=path(MixtureDraw(d.weights,d.loc,d.variance,domain,offset=7,scale=3),etas)
            for x,y in zip(a,b):
                self.assertLessEqual(abs(y['width']-3*x['width']),1e-8*d.sigma)
                self.assertLessEqual(abs(y['L']-(7+3*x['L'])),1e-8*d.sigma)
                self.assertAlmostEqual(x['raw_price'],x['width']-x['free_width'])
                self.assertGreaterEqual(x['raw_price'],-x['price_error_bound']-1e-10*d.sigma)
                self.assertLessEqual(abs(x['displacement']),x['eta']*d.sigma+1e-8*d.sigma)
            self.assertTrue(all(b['width']<=a['width']+a['numerical_gap']+b['numerical_gap'] for a,b in zip(a,a[1:])))
        reflected=path(MixtureDraw(d.weights,-d.loc,d.variance,'real'),etas)
        real=path(MixtureDraw(d.weights,d.loc,d.variance,'real'),etas)
        for a,b in zip(real,reflected):self.assertLess(abs(a['width']-b['width']),a['numerical_gap']+b['numerical_gap']+1e-7)

    def test_tightening_and_invalid(self):
        d=MixtureDraw([.4,.6],[-2,2],[.2,.7]);a=path(d,[.1,np.inf]);b=path(d,[.1,np.inf],relative_gap=1e-8)
        for x,y in zip(a,b):self.assertLessEqual(abs(x['width']-y['width']),x['numerical_gap']+y['numerical_gap']+1e-9)
        for args in [dict(c=0),dict(c=1),dict(relative_gap=0),dict(max_evaluations=0)]:
            with self.assertRaises(ValueError):path(d,[.1],**args)
        with self.assertRaises(ValueError):path(d,[-.1])

    def test_polynomial_counterexample(self):
        c=.4;u=np.linspace(0,1-c,1001);Q=lambda p:2*p+p*p/2-p**3/6
        width=Q(u+c)-Q(u)
        self.assertTrue(np.all(np.diff(width)>0));self.assertTrue(np.all(np.diff(width,2)<0))
        self.assertTrue(np.all(2+u-u*u/2>0))

class WeightedTests(unittest.TestCase):
    def test_exact_pair_oracle_bank(self):
        g=generator(502190)
        for i in range(48):
            n=4+i%5;x=np.sort(g.normal(size=n));w=g.exponential(size=n)
            if i%3==0:w[0]=1e-25
            if i%7==0:x[1]=x[0]
            d=WeightedDraw(x,w)
            for c in [.5,.73,.9]:
                exact=ExactSweep(d,c).path([0,.1,1,np.inf])
                for r in exact:self.assertAlmostEqual(r['width'],pair_oracle(d,c,r['eta']),places=12)

    def test_breakpoint_small_weights_and_closed(self):
        cases=[([0,1,10],[.5,.5,1e-30],.5),([0,1,2],[.25,.5,.25],.5),([0,0,1,100],[1e-25,.5,.5,1e-25],.9),([-1e8,0,1],[1e-18,.5,.5],.9)]
        for x,w,c in cases:
            d=WeightedDraw(x,w);rs=ExactSweep(d,c).path([0,.1,np.inf])
            for r in rs:
                self.assertEqual(r['L'],float(d.x[r['support_ids'][0]]));self.assertEqual(r['U'],float(d.x[r['support_ids'][1]]))
                self.assertGreaterEqual(r['closed_mass'],c-1e-15)
                self.assertGreaterEqual(r['raw_price'],0)
        d=WeightedDraw([0,1,2],[.25,.5,.25]);r=ExactSweep(d,.5).path([np.inf])[0]
        self.assertEqual(r['width'],0);self.assertEqual(r['support_ids'],[1,1])

if __name__=='__main__':unittest.main(verbosity=2)
