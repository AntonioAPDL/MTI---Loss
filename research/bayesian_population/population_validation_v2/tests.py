"""Independent exact-support, partition, precision and safety regression tests."""
import itertools,math,unittest
from fractions import Fraction as R
import numpy as np
from scipy.integrate import quad
from scipy.stats import beta,norm
from .weighted import IntegerSweep
from .dp import Base,group_draw,sample,content
from .partition import conditional,bounded_h
from .precision import bernoulli_bounds,bounded_mean_bounds,adaptive_check,quantile_bracket
from ..comp_validation.weighted import ExactSweep
from ..distributions import WeightedDraw


def support_oracle(d,c,eta):
    """Exhaust all support pairs, boundary capacity & STRICT positive allocations.

    Independent from window breakpoints. Allocation to left endpoint controls
    displacement affinely; interval endpoints can be excluded by tight hull.
    """
    x=list(map(lambda v:R(float(v)),d.x));w=list(map(lambda v:R(float(v)),d.w));s=sum(w);w=[v/s for v in w];c=R(float(c));mu=sum(a*b for a,b in zip(w,x));v=sum(a*(b-mu)**2 for a,b in zip(w,x));bound=None if math.isinf(eta) else R(float(eta))**2*v
    hits=[]
    for i in range(len(x)):
        for j in range(i,len(x)):
            if i==j:
                ok=w[i]>=c and (bound is None or (x[i]-mu)**2<=bound)
            else:
                need=c-sum(w[i+1:j]);lo=max(R(0),need-w[j]);hi=min(w[i],need)
                if need<=0 or lo>hi or hi<=0 or lo>=need:continue
                moment=sum(a*b for a,b in zip(w[i+1:j],x[i+1:j]))
                def f(a):return (moment+a*x[i]+(need-a)*x[j])/c-mu
                dl,dh=f(hi),f(lo);low_closed=hi>0 and hi<need;high_closed=lo>0 and lo<need
                if bound is None:ok=True
                elif dl<0<dh:ok=True
                elif dl>=0:ok=dl*dl<bound or (dl*dl==bound and low_closed)
                else:ok=dh*dh<bound or (dh*dh==bound and high_closed)
            if ok:hits.append((x[j]-x[i],i,j))
    best=min(v[0] for v in hits);return sorted((i,j) for width,i,j in hits if width==best)


def compare(d,c,etas,absolute=False):
    a=ExactSweep(d,c).path(etas,absolute);b=IntegerSweep(d,c).path(etas,absolute)
    for r,s in zip(a,b):
        for key in ['L','U','width','support_ids','tied_support_ids','start_rational','optimal_cell_constraints','closed_mass','closed_displacement','displacement']:
            if r[key]!=s[key]:raise AssertionError((key,r[key],s[key]))
    return a,b


class Tests(unittest.TestCase):
    def test_exact_exhaustive_dyadic(self):
        count=0
        for n in range(2,5):
            for w in itertools.product([1,2,3],repeat=n):
                d=WeightedDraw(np.arange(n,dtype=float),w)
                for c in [.5,.75,.9]:
                    a,b=compare(d,c,[0,.1,1/3,.5,math.inf]);count+=1
                    for r in b:self.assertEqual(r['tied_support_ids'],[list(s) for s in support_oracle(d,c,r['allowance_value'])])
        self.assertEqual(count,351)

    def test_randomized_thousands(self):
        g=np.random.default_rng(202612170301)
        for i in range(2400):
            n=int(g.integers(2,12));x=np.cumsum(g.choice([.125,.5,2,64],n));w=g.exponential(size=n)
            d=WeightedDraw(x,w);c=[.5,.9,.75][i%3];a,b=compare(d,c,[math.inf,.1,0,.5,.1])
            if i<50:
                for r in b:self.assertEqual(r['tied_support_ids'],[list(s) for s in support_oracle(d,c,r['allowance_value'])])

    def test_tiny_mass_gaps_and_units(self):
        for x,w in [([-1,0,1],[.5,5e-324,.5]),([0,1,2,1024],[.125,.25,.125,.5]),([2**40,2**40+.125,2**40+2],[.25,.5,.25]),([-1e100,0,1e100],[1e-100,1,1e-100])]:
            d=WeightedDraw(x,w);compare(d,.9,[0,.1,math.inf]);compare(d,.5,[0,.25,math.inf],True)

    def test_open_boundary_and_single_atom(self):
        for w in [[.5,.25,.25],[.9,.05,.05],[.25,.5,.25]]:
            d=WeightedDraw([-1,0,1],w);a,b=compare(d,.5,[0,.5,math.inf]);self.assertEqual(b[0]['tied_support_ids'],[list(s) for s in support_oracle(d,.5,0)])

    def test_fixed_shift(self):
        d=WeightedDraw([-3,-1,2,7],[1,3,2,1]);r=IntegerSweep(d).fixed_shift(0.);self.assertEqual(r['displacement'],0.);self.assertEqual(r['tied_support_ids'],IntegerSweep(d).path([0])[0]['tied_support_ids'])
        with self.assertRaises(ArithmeticError):IntegerSweep(d).fixed_shift(1e6)

    def test_affine_reflection(self):
        d=WeightedDraw([-3,0,1,4],[1,3,2,1]);r=IntegerSweep(d).path([.1,math.inf]);t=IntegerSweep(WeightedDraw(8+2*d.x,d.w)).path([.1,math.inf])
        for a,b in zip(r,t):self.assertEqual(a['support_ids'],b['support_ids']);self.assertEqual(2*a['width'],b['width'])
        compare(WeightedDraw(-d.x,d.w),.9,[0,.1,math.inf])

    def test_resume_corrupt_stale_and_grouping(self):
        import tempfile
        from unittest.mock import patch
        from . import shards
        from .resources import directory
        with tempfile.TemporaryDirectory(dir=directory()) as tmp:
            from pathlib import Path
            root=Path(tmp);fit=root/'fit.npz';np.savez(fit,support=np.tile([-2.,0.,1.,3.],4),weights=np.tile([.125,.25,.5,.125],4),offsets=np.arange(5)*4)
            jobs=shards.schedule(fit,4,2);etas=[0,.1,math.inf]
            for j in reversed(jobs):shards.execute(j,fit,root/'out',etas)
            a=shards.aggregate(jobs,root/'out',etas)
            for chunk in [1,2,4]:
                plan=shards.schedule(fit,4,chunk)
                for j in plan:shards.execute(j,fit,root/f'g{chunk}',etas)
                self.assertEqual(a,shards.aggregate(plan,root/f'g{chunk}',etas))
            dest=root/'out'/jobs[0]['key'];payload=dest/'rows.json'
            original=payload.read_bytes();payload.write_bytes(original+b' ')
            with self.assertRaises(RuntimeError):shards.aggregate(jobs,root/'out',etas)
            payload.write_bytes(original)
            with patch.object(shards,'sources',return_value={'different':'hash'}):
                with self.assertRaises(RuntimeError):shards.aggregate(jobs,root/'out',etas)
            with self.assertRaises(RuntimeError):shards.aggregate([jobs[0],jobs[0]],root/'out',etas)
            incomplete=root/'resume'/jobs[0]['key'];incomplete.mkdir(parents=True);(incomplete/'partial').write_text('unfinished')
            with self.assertRaises(RuntimeError):shards.execute(jobs[0],fit,root/'resume',etas)
            shards.execute(jobs[0],fit,root/'resume',etas,resume=True)
            self.assertEqual(len(list((root/'resume').glob('interrupted-*'))),1)
            with self.assertRaises(RuntimeError):shards.execute(jobs[0],fit,root/'resume',etas,workers=2)

    def test_no_truth_predictor_and_cli_dry_run(self):
        import inspect,subprocess,sys
        from . import prediction
        self.assertNotIn('populations',inspect.getsource(prediction));self.assertNotIn('truth',inspect.signature(prediction.predict).parameters)
        result=subprocess.run([sys.executable,'-m','research.bayesian_population.population_validation_v2.runner','pilot-operational'],capture_output=True,text=True,check=True)
        self.assertIn('dry run',result.stdout)

    def test_tiny_concentration_log_residual(self):
        d=group_draw([],1e-6,Base(),902,0)
        self.assertGreater(d.metadata['residual_mass'],0)
        self.assertLess(d.metadata['log_residual_mass'],-700)
        self.assertLess(d.metadata['first_moment_bound'],1e-8)
        self.assertEqual(d.metadata['stick_method'],'log-complement')
        with self.assertRaises(ArithmeticError):content([1,2],100,101)

    def test_same_draw_joint_not_marginal_product(self):
        from ..decisions import joint_probability
        a=WeightedDraw([-1,1,100],[.45,.45,.1]);b=WeightedDraw([-2,0,2],[.2,.6,.2]);r=joint_probability([a,b],[-1,1])
        self.assertEqual(r['joint_upper'][0],0);self.assertGreater(r['content'][0]*r['mean'][0],0)

    def test_fixed_global_conditional_integration(self):
        from ..engines import Prior,component_posterior
        from scipy.stats import invgamma
        p=Prior(global_sd=0,mean_precision=2,variance_max=1);x=np.array([-.1,.2])
        n,k,m,a,b=component_posterior(x,np.zeros(2,int),1,0,p)
        ratios=[]
        for v in [.04,.1,.5]:
            integral=quad(lambda loc:np.prod(norm.pdf(x,loc,math.sqrt(v)))*norm.pdf(loc,0,math.sqrt(v/2)),-5,5,epsabs=1e-12)[0]
            ratios.append(integral*invgamma.pdf(v,3,scale=.25)/invgamma.pdf(v,float(a[0]),scale=float(b[0])))
        self.assertLess(np.ptp(ratios)/np.mean(ratios),1e-9)

    def test_closed_exact_moment_enclosure(self):
        from .closed import ClosedBounds
        d=WeightedDraw([-2.,0.,2.],[.2,.6,.2]);b=ClosedBounds(d)
        self.assertEqual(b.event(-2,2),(True,True));self.assertEqual(b.event(0,0),(False,False))
        d=sample(np.linspace(-2,2,20),1,101)[0];coarse=ClosedBounds(d);fine=ClosedBounds(sample(np.linspace(-2,2,20),1,101,fine=True)[0])
        for L,U in [(-2,2),(-1,1),(5,6)]:
            lo,hi=coarse.event(L,U);lf,hf=fine.event(L,U);self.assertTrue(lo<=hf and lf<=hi)

    def test_validation(self):
        s=IntegerSweep(WeightedDraw([0,1],[1,1]))
        for e in [[],[-1],[float('nan')]]:
            with self.assertRaises(ValueError):s.path(e)
        with self.assertRaises(ValueError):Base('positive',offset=1)
        with self.assertRaises(ValueError):sample([1,2],0)

    def test_restricted_base_integrals(self):
        for domain,sd in [('real',2),('positive',1)]:
            base=Base(domain,sd);dist=norm(scale=sd) if domain=='real' else __import__('scipy').stats.lognorm(s=sd)
            for L,U in [(-1,1),(.5,3),(8,12)]:
                for inside in [True,False]:
                    if domain=='positive' and U<=0:continue
                    b=base.restrict(L,U,inside)
                    for k in [0,1,2,4]:
                        exact=sum(quad(lambda x:x**k*dist.pdf(x),a,z,epsabs=1e-9)[0] for a,z in b.regions)
                        self.assertAlmostEqual(b.raw(k),exact,delta=1e-7*max(1,abs(exact)))
                    x=b.sample(np.random.default_rng(8),128);self.assertTrue(np.all((x>=L)&(x<=U)) if inside else np.all((x<=L)|(x>=U)))

    def test_coupling_prefix_schedule(self):
        x=np.linspace(-1,1,20);a=sample(x,8,456);b=sample(x,8,456,fine=True);bb=sample(x,8,456,model='BB')
        for i in reversed(range(8)):
            r=group_draw(x,1,Base(),456,i);self.assertTrue(np.array_equal(r.x,a[i].x));self.assertTrue(np.array_equal(r.w,a[i].w));self.assertEqual(r.metadata['base_coefficient'],b[i].metadata['base_coefficient'])
            self.assertTrue(set(r.x).issubset(set(b[i].x)))
            self.assertEqual(bb[i].metadata['model'],'BB')

    def test_beta_and_covariance_limit(self):
        x=np.arange(10.);s=content(x,1,8);self.assertAlmostEqual(s['a'],8+Base().region_mass(1,8))
        for mi,mo,vi,vo in [(0,8,1,2),(1,2,0,0),(1,1,2,0)]:
            h=conditional(9,2,mi,mo,vi,vo,eta=.5);self.assertAlmostEqual(h['lower'],beta.sf(.9,9,2),places=13)

    def test_partition_independent_quadrature(self):
        g=np.random.default_rng(987)
        for i in range(40):
            mi,mo=g.normal(size=2);vi,vo=g.exponential(size=2);eta=[0,.1,.5][i%3];a,b=g.uniform(.2,20,2);h=conditional(a,b,mi,mo,vi,vo,eta=eta)
            root=h['threshold'];q=quad(lambda p:beta.pdf(p,a,b),max(.9,root[1]),1,epsabs=1e-10)[0]
            self.assertAlmostEqual(q,h['lower'],delta=1e-7)
            # Independent dense event evaluation brackets the threshold.
            p=np.linspace(.9,1,10001);D=mi-mo;v=p*vi+(1-p)*vo+p*(1-p)*D*D;valid=(1-p)**2*D*D<=eta*eta*v
            if valid.any():self.assertLessEqual(abs(p[np.flatnonzero(valid)[0]]-root[1]),1.1e-5)

    def test_two_point_closed_form(self):
        for eta in [0,.1,.4]:
            threshold=max(.9,1/(1+eta*eta));r=conditional(10,1,0,1,0,0,eta=eta);self.assertAlmostEqual(r['lower'],beta.sf(threshold,10,1),delta=1e-12)
        self.assertEqual(conditional(10,1,0,2,0,0,eta=.1,absolute=True)['threshold'][0],.95)

    def test_residual_bounds_refined_groups(self):
        a=group_draw([0.,.5],.5,Base().restrict(0,1),77,0);b=group_draw([-2,2],.5,Base().restrict(0,1,False),77,1)
        lo,hi,r=bounded_h(2.5,2.5,a,b);q=conditional(2.5,2.5,a.mu,b.mu,a.sigma**2,b.sigma**2)['lower'];self.assertLessEqual(lo,q+1e-12);self.assertLessEqual(q,hi+1e-12)

    def test_precision_and_all_successes(self):
        lo,hi=bernoulli_bounds(np.ones(768),np.ones(768),.01);self.assertLess(lo,1);self.assertGreater(lo,.95)
        with self.assertRaises(ValueError):bernoulli_bounds([.5],[1],.01)
        with self.assertRaises(ValueError):adaptive_check([1]*768,[1]*768,search_seed=1,check_seed=1,residual_risk=0)
        r=adaptive_check([1]*768,[1]*768,search_seed=1,check_seed=2,residual_risk=1e-5);self.assertEqual(r['status'],'accepted');self.assertLessEqual(r['acceptance_risk_bound'],.02)
        with self.assertRaises(RuntimeError):adaptive_check([1]*768,[1]*768,search_seed=1,check_seed=2,residual_risk=0,kind='RB')
        self.assertLess(bounded_mean_bounds([1]*768,[1]*768,.01)[0],1)

    def test_order_statistics_ties(self):
        self.assertEqual(quantile_bracket([0]*1000,.025),[0,0])
        self.assertLessEqual(quantile_bracket(np.arange(1000),.5)[0],500)

    def test_fixed_global_component_algebra(self):
        from ..engines import Prior,component_posterior
        p=Prior(global_sd=0,mean_precision=2,variance_max=1)
        n,k,m,a,b=component_posterior(np.array([-1.,2.,3.]),np.array([0,0,1]),2,0,p)
        self.assertTrue(np.allclose(k,[4,3]));self.assertTrue(np.allclose(m,[.25,1]));self.assertTrue(np.allclose(a,[4,3.5]));self.assertTrue(np.all(b>0))

if __name__=='__main__':unittest.main(verbosity=2)
