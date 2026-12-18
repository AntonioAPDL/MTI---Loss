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

    def test_near_boundary_shift_bracket(self):
        d=MixtureDraw([.9,.1],[-.5,1.5],[.08,.04],"positive")
        solver=CachedSolver(d,.9);u=1-.9-1e-9
        eta=abs(solver.disp(u))/d.sigma
        rows=path(d,[eta])
        self.assertEqual(rows[0]["status"],"numerical_gap_met")
        self.assertLessEqual(abs(rows[0]["closed_displacement"]),eta*d.sigma+1e-8*d.sigma)

    def test_unresolved_free_path_cannot_validate_price(self):
        from unittest.mock import patch
        from . import native
        original=native.library()
        def unresolved(*args):
            rc=original(*args)
            args[-1][0,12]=1
            return rc
        with patch.object(native,"library",return_value=unresolved):
            rows=native.path(MixtureDraw([1],[0],[1]),[0,.1,1])
        self.assertTrue(all(r["status"]=="unresolved_global_gap" and r["free_status"]=="unresolved_global_gap" for r in rows))

    def test_tightening_and_invalid(self):
        d=MixtureDraw([.4,.6],[-2,2],[.2,.7]);a=path(d,[.1,np.inf]);b=path(d,[.1,np.inf],relative_gap=1e-8)
        for x,y in zip(a,b):self.assertLessEqual(abs(x['width']-y['width']),x['numerical_gap']+y['numerical_gap']+1e-9)
        for args in [dict(c=0),dict(c=1),dict(relative_gap=0),dict(relative_gap=np.inf),dict(relative_gap=np.nan),dict(max_evaluations=3.5),dict(max_evaluations=0)]:
            with self.assertRaises(ValueError):path(d,[.1],**args)
        for controls in [dict(gap=np.inf),dict(gap=np.nan),dict(cap=3.5)]:
            with self.assertRaises(ValueError):CachedSolver(d,**controls)
        with self.assertRaises(ValueError):path(d,[-.1])
        with self.assertRaises(ArithmeticError):path(d,[.1],max_evaluations=3)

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
        from .portable import encode
        from ..storage import canonical
        import json
        saved=json.loads(canonical(encode([r])))
        self.assertEqual(saved[0]['eta'],'infinity');self.assertEqual(saved[0]['allowance_value'],'infinity')
        with self.assertRaises(ValueError):encode(float('nan'))

class BridgeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):build()

    def test_quantiles_moments_and_tail_brackets(self):
        from .native import queries,quantiles
        from scipy.integrate import quad
        for domain in ['real','positive']:
            d=MixtureDraw([.3,.7],[-.3,.8],[.15,.6],domain,offset=2,scale=1.7)
            p=np.array([0,1e-12,.1,.5,.9,1-1e-12,1,.5])
            q=quantiles(d,p)
            self.assertTrue(np.all(q[:,1]<=q[:,0]));self.assertTrue(np.all(q[:,0]<=q[:,2]))
            self.assertLess(np.max(abs(q[:,3])),2e-14)
            np.testing.assert_allclose(q[:,0],d.quantile(p),rtol=2e-11,atol=1e-11)
            x=np.array([-np.inf,2.2,3.,6.,np.inf]);vals=queries(d,x)
            np.testing.assert_allclose(vals[:,0],d.cdf(x),atol=3e-15)
            np.testing.assert_allclose(vals[:,1],d.survival(x),atol=3e-15)
            for k in [1,2]:
                np.testing.assert_allclose(vals[:,k+1],d.partial_moment(x,k),rtol=1e-11,atol=1e-11)
            for x in [3.,6.]:
                reference=quad(lambda y:y*y*float(d.density(y)),2 if domain=='positive' else -np.inf,x,epsabs=1e-10)[0]
                self.assertAlmostEqual(float(queries(d,x)[3]),reference,places=8)
        d=MixtureDraw([1],[0],[1]);q=quantiles(d,[1e-300,1e-100,1e-12,1-1e-12])
        np.testing.assert_allclose(q[:,0],norm.ppf([1e-300,1e-100,1e-12,1-1e-12]),atol=2e-12)
        vals=queries(d,[10,11]);self.assertGreater(vals[0,1],0)
        np.testing.assert_allclose(vals[:,1],norm.sf([10,11]),rtol=1e-12)

    def test_invalid_mutated_input_and_unrepresentable_units(self):
        from .native import queries,quantiles
        d=MixtureDraw([.5,.5],[0,1],[1,2]);d.loc=np.array([0.])
        with self.assertRaises(ValueError):path(d,[.1])
        with self.assertRaises(ValueError):queries(d,[0])
        good=MixtureDraw([1],[0],[1])
        with self.assertRaises(ValueError):quantiles(good,[-1])
        with self.assertRaises(ValueError):quantiles(good,[np.nan])
        with self.assertRaises(ValueError):queries(good,[np.nan])
        with self.assertRaises(ArithmeticError):path(MixtureDraw([1],[0],[1e-10],offset=1e14),[0])
        underflow=MixtureDraw([.1,.9],[-1000,0],[1,1],'positive')
        with self.assertRaises(ArithmeticError):underflow.quantile(.05)
        with self.assertRaises(ArithmeticError):quantiles(underflow,[.05])

    def test_sampler_instrumentation_keeps_exact_seed_prefix(self):
        from ..engines import dpm,Prior
        a=dpm([-1.,0.,1.],draws=12,warmup=8,chains=4,K=2,seed=231,prior=Prior())
        b=dpm([-1.,0.,1.],draws=12,warmup=8,chains=4,K=2,seed=231,prior=Prior(),diagnostic_state=True)
        for key in ['weights','location','variance','trace']:np.testing.assert_array_equal(a[key],b[key])
        x=np.exp(np.linspace(-.7,.7,15));prior=Prior(global_sd=0)
        first=dpm(x,draws=8,warmup=5,chains=4,K=1,seed=562,domain='positive',prior=prior)
        second=dpm(-5+3*x,draws=8,warmup=5,chains=4,K=1,seed=562,domain='positive',prior=prior.transformed(-5,3))
        np.testing.assert_allclose(first['location'],second['location'],atol=1e-13)
        np.testing.assert_allclose(first['variance'],second['variance'],atol=1e-13)
        pieces=[dpm([-1.,0.,1.],draws=12,warmup=8,chains=1,K=2,seed=231,prior=Prior(),chain_offset=i) for i in range(4)]
        for key in ['weights','location','variance','trace']:np.testing.assert_array_equal(a[key],np.concatenate([part[key] for part in pieces]))
        self.assertEqual(b['sampler_states'].shape,(4,12,5))
        self.assertTrue(np.all(b['allocation_counts'].sum(axis=2)==3))

    def test_serial_emulated_parallel_resume_and_stale_inputs(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from ..storage import sha,verify
        from .blocks import schedule,run,aggregate
        with TemporaryDirectory(dir=__import__('os').environ.get('MTI_BP_WORK')) as tmp:
            root=Path(tmp);fit=root/'fit.npz'
            weights=np.ones((4,4,1));location=np.zeros_like(weights);variance=np.ones_like(weights)
            np.savez_compressed(fit,weights=weights,location=location,variance=variance,trace=np.zeros((4,4,4)))
            ids=schedule('fixture',sha(fit),16,4)
            one=run(ids,fit,'real',root/'a',[0,.1],execute_requested=True)
            two=run(list(reversed(ids)),fit,'real',root/'b',[0,.1],execute_requested=True)
            self.assertTrue(one['complete']);self.assertTrue(two['complete'])
            for a,b in zip(one['paths'],two['paths']):np.testing.assert_array_equal(np.load(a/'path.npz')['values'],np.load(b/'path.npz')['values'])
            self.assertFalse(aggregate(ids,root/'missing')['complete'])
            with self.assertRaises(RuntimeError):aggregate(ids+ids,root/'a')
            interrupted=root/'c'/ids[0]['key'];interrupted.mkdir(parents=True);(interrupted/'x.part').write_text('interrupted')
            with self.assertRaises(RuntimeError):run(ids,fit,'real',root/'c',[0,.1],execute_requested=True)
            recovered=run(ids,fit,'real',root/'c',[0,.1],resume=True,execute_requested=True)
            self.assertTrue(recovered['complete']);self.assertTrue(list((root/'c').glob('interrupted-*')))
            with self.assertRaises(RuntimeError):run(ids,fit,'positive',root/'a',[0,.1],execute_requested=True)
            with self.assertRaises(RuntimeError):run(ids,fit,'real',root/'d',[0,.1],workers=2,execute_requested=True)
            for workers in [2,4]:
                order=[j for worker in range(workers) for j in ids[worker::workers]]
                simulated=run(order,fit,'real',root/f'emulated-{workers}',[0,.1],execute_requested=True)
                for a,b in zip(one['paths'],simulated['paths']):np.testing.assert_array_equal(np.load(a/'path.npz')['values'],np.load(b/'path.npz')['values'])
            four=schedule('fixture',sha(fit),16,8)
            final=run(four,fit,'real',root/'e',[0,.1],execute_requested=True)
            x=np.concatenate([np.load(p/'path.npz')['values'] for p in one['paths']]);y=np.concatenate([np.load(p/'path.npz')['values'] for p in final['paths']])
            np.testing.assert_array_equal(x,y)

class DecisionAndAPITests(unittest.TestCase):
    def test_full_closed_menu_cache_and_same_draw_events(self):
        from .closed import evaluate,probability
        from ..decisions import joint_probability,observed_menu
        from ..engines import bb,direct_dp
        x=np.exp(np.linspace(-2,2,500));menu=observed_menu(x)
        for d in [bb(x,1,51)[0],direct_dp(x,1,52,domain='positive')[0],MixtureDraw([.3,.7],[0,1],[.3,.7],'positive')]:
            cached=evaluate(d,menu);s=d.closed_interval_stats(menu[:,0],menu[:,1])
            np.testing.assert_allclose(cached['mass'],s['mass'],atol=3e-15)
            np.testing.assert_allclose(cached['displacement'],s['displacement'],atol=1e-11*d.sigma)
            truth=(s['mass']>=.9)&(abs(s['displacement'])<=.1*d.sigma)
            self.assertTrue(np.all(~cached['lower']|truth));self.assertTrue(np.all(cached['upper']|~truth))
        a=WeightedDraw([.1,100],[.99,.01]);b=WeightedDraw([-5,.1,5.2],[.1,.8,.1])
        q=probability([a,b],np.array([[0,.2]]));self.assertEqual(q['upper'][0],0)
        for fn in [joint_probability,probability]:
            with self.assertRaises(ValueError):fn([a,b],[[0,1]],chains=0)
            with self.assertRaises(ValueError):fn([a,b],[[0,1]],chains=-1)

    def test_absolute_fixed_shift_and_prices(self):
        from .api import solve,fixed_shift,path as explicit_path
        d=WeightedDraw([0,1,5],[2,3,1]);r=solve(d,eta=None,epsilon=.1,backend='rational')
        self.assertEqual(r['allowance_type'],'absolute');self.assertIsNone(r['eta']);self.assertLessEqual(abs(r['displacement']),.1)
        s=fixed_shift(d,0,.7);self.assertAlmostEqual(s['displacement'],0)
        with self.assertRaises(ValueError):fixed_shift(d,100,.7)
        with self.assertRaises(ValueError):solve(d,eta=.1,epsilon=.1,backend='rational')
        with self.assertRaises(ValueError):solve(d,eta=None,epsilon=.1,backend='native')
        with self.assertRaises(ValueError):explicit_path(d,[],backend='rational')
        paths=explicit_path(d,[0,.1,1],backend='rational')
        self.assertTrue(all('price' in r and r['price']>=0 for r in paths))
        x=MixtureDraw([1],[0],[1]);s=fixed_shift(x,.1);self.assertLess(abs(s['displacement']-.1),1e-10)
        with self.assertRaises(ValueError):fixed_shift(x,100)

    def test_uniform_exponential_gamma_geometry(self):
        from scipy.stats import expon,gamma
        for distribution in [expon(),gamma(2)]:
            c=.9;u=np.linspace(1e-7,1-c-1e-7,20001);w=distribution.ppf(u+c)-distribution.ppf(u)
            best=int(np.argmin(w))
            self.assertTrue(np.all(np.diff(w[:best+1])<=1e-10));self.assertTrue(np.all(np.diff(w[best:])>=-1e-10))
        c=.7;u=np.linspace(0,1-c,101);w=(u+c)-u;np.testing.assert_allclose(w,c,atol=1e-15)

class CollapsedBlockTests(unittest.TestCase):
    def test_global_conditional_independent_integration(self):
        from scipy.integrate import quad
        from ..engines import collapsed_global_posterior,Prior
        p=Prior(center=.1,global_sd=.7);n=np.array([2,0,3]);sums=np.array([.7,0,4.2]);variance=np.array([.3,.2,.8])
        mean,var=collapsed_global_posterior(n,sums,variance,p)
        def density(g):
            value=norm.pdf(g,p.center,p.global_sd)
            for count,total,v in zip(n,sums,variance):
                if count:value*=norm.pdf(total/count,g,np.sqrt(v*(1/p.mean_precision+1/count)))
            return value
        den=quad(density,-np.inf,np.inf,epsabs=1e-13)[0]
        reference=quad(lambda g:g*density(g),-np.inf,np.inf,epsabs=1e-13)[0]/den
        second=quad(lambda g:g*g*density(g),-np.inf,np.inf,epsabs=1e-13)[0]/den
        self.assertAlmostEqual(mean,reference,places=10);self.assertAlmostEqual(var,second-reference**2,places=10)
        changed=variance.copy();changed[1]=100
        self.assertEqual((mean,var),collapsed_global_posterior(n,sums,changed,p))

    def test_random_global_K1_against_marginal_quadrature(self):
        from scipy.integrate import quad
        from scipy.stats import invgamma
        from ..engines import dpm,Prior
        x=np.array([-.7,.2,.8,1.3]);p=Prior(global_sd=.7);n=len(x);center=x.mean();S=np.sum((x-center)**2)
        def weight(v):
            prior_var=p.global_sd**2+v/p.mean_precision
            return invgamma.pdf(v,p.variance_shape,scale=p.variance_scale)*v**(-(n-1)/2)*np.exp(-S/(2*v))*norm.pdf(center,p.center,np.sqrt(prior_var+v/n))
        def conditional_mean(v):
            prior_var=p.global_sd**2+v/p.mean_precision
            return (x.sum()/v+p.center/prior_var)/(n/v+1/prior_var)
        den=quad(weight,p.variance_min,p.variance_max,epsabs=1e-11)[0]
        ev=quad(lambda v:v*weight(v),p.variance_min,p.variance_max,epsabs=1e-11)[0]/den
        em=quad(lambda v:conditional_mean(v)*weight(v),p.variance_min,p.variance_max,epsabs=1e-11)[0]/den
        fit=dpm(x,draws=1500,warmup=500,chains=4,K=1,seed=552916,prior=p,global_update='collapsed')
        self.assertLess(abs(fit['variance'].mean()-ev),.03)
        self.assertLess(abs(fit['location'].mean()-em),.04)
        fixed=Prior(global_sd=0)
        a=dpm(x,draws=10,warmup=5,chains=4,K=1,seed=12,prior=fixed)
        b=dpm(x,draws=10,warmup=5,chains=4,K=1,seed=12,prior=fixed,global_update='collapsed')
        np.testing.assert_array_equal(a['variance'],b['variance']);np.testing.assert_array_equal(a['location'],b['location'])

class DeterministicTargetTests(unittest.TestCase):
    def test_covariance_bound_and_proof_exceptions(self):
        from .proofs import universal_zero_price,deterministic_target
        self.assertTrue(universal_zero_price(.9,.4));self.assertTrue(universal_zero_price(.9,1));self.assertFalse(universal_zero_price(.9,.3))
        self.assertIsNone(deterministic_target('Price_eta0.1'));self.assertIsNotNone(deterministic_target('Price_eta0.4'))
        self.assertIsNotNone(deterministic_target('tilt_eta0'));self.assertIsNone(deterministic_target('joint_1'))
        d=WeightedDraw([0,0,0,100],[3,3,3,1]);r=ExactSweep(d,.9).path([.4,1,np.inf])
        self.assertTrue(all(a['price']==0 for a in r))
        # Sharp indicator example: p=.9, two-point law approaches equality.
        exact=ExactSweep(d,.9);delta=abs(float(exact.displacement(0)));sd=math.sqrt(float(exact.var))
        self.assertAlmostEqual(delta/sd,math.sqrt((1-.9)/.9),places=12)

if __name__=='__main__':unittest.main(verbosity=2)
