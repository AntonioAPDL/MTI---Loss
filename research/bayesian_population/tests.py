"""Independent numerical and regression checks. Run with python -m ...tests."""
import unittest
import tempfile
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog, minimize_scalar
from scipy.stats import norm, lognorm, invgamma, beta
from .distributions import WeightedDraw, MixtureDraw, normal_mass
from .engines import bb, direct_dp, dp_content_probability, dpm, Prior, truncated_ig, component_posterior, generator
from .functional import optimum, fixed_shift, path
from .decisions import observed_menu, joint_probability, common_decision, batch_mcse
from .native import build, profile


class PopulationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):build()

    def test_input_validation(self):
        for x in [[],[1],[1,1],[1,np.nan],[1,np.inf]]:
            with self.assertRaises(ValueError):bb(x,2)
        with self.assertRaises(ValueError):dpm([-1,1],draws=2,domain='positive')
        with self.assertRaises(ValueError):MixtureDraw([1],[0],[0])
        with self.assertRaises(ValueError):Prior(variance_max=.0001)
        d=MixtureDraw([1],[0],[1])
        for args in [dict(c=0),dict(c=1),dict(eta=-1),dict(eta=.1,epsilon=1)]:
            with self.assertRaises(ValueError):optimum(d,**args)
        with self.assertRaises(ValueError):d.quantile([-1,.5])

    def test_atoms_closed_ties(self):
        d=WeightedDraw([0,1,1,2],[1,1,2,1])
        self.assertAlmostEqual(float(d.closed_interval_stats(1,1)['mass']),.6)
        self.assertAlmostEqual(float(d.closed_interval_stats(0,1)['mass']),.8)
        self.assertEqual(float(d.closed_interval_stats(3,4)['mass']),0)
        np.testing.assert_allclose(d.w,[.2,.6,.2])
        self.assertEqual(float(d.quantile(.2)),0)
        self.assertEqual(float(d.cdf(1)),.8)

    def test_mixture_moments_independent_quadrature(self):
        for domain in ['real','positive']:
            d=MixtureDraw([.4,.6],[-.5,1.],[.2,.7],domain,offset=.3,scale=1.7)
            lower=.3 if domain=='positive' else -np.inf
            for k in [0,1,2]:
                for upper in [1.,3.,np.inf]:
                    reference=quad(lambda y:y**k*float(d.density(y)),lower,upper,
                                   epsabs=2e-9,epsrel=2e-9,limit=200)[0]
                    np.testing.assert_allclose(d.partial_moment(upper,k),reference,rtol=2e-8,atol=2e-9)
            self.assertAlmostEqual(float(d.partial_moment(np.inf,1)),d.mu,places=11)
            self.assertAlmostEqual(float(d.partial_moment(np.inf,2)),d.mu*d.mu+d.sigma*d.sigma,places=9)
            probabilities=np.r_[1e-10,.001,.05,.5,.95,.999,1-1e-10]
            np.testing.assert_allclose(d.cdf(d.quantile(probabilities)),probabilities,atol=2e-14)

    def test_tail_subtraction(self):
        self.assertGreater(float(normal_mass(10,11)),0)
        reference=quad(norm.pdf,10,11,epsabs=1e-35,epsrel=1e-12)[0]
        np.testing.assert_allclose(normal_mass(10,11),reference,rtol=1e-12)
        d=MixtureDraw([1],[0],[1])
        self.assertEqual(float(d.partial_moment(-np.inf,1)),0)
        self.assertEqual(float(d.partial_moment(np.inf,0)),1)
        np.testing.assert_allclose(d.survival(10),norm.sf(10),rtol=1e-13)

    def test_fractional_vs_closed_and_lp(self):
        g=generator(351123)
        for n in [5,8,15]:
            for c in [.5,.73,.9]:
                x=np.sort(g.normal(size=n));w=g.exponential(size=n);d=WeightedDraw(x,w)
                for eta in [0,.1,np.inf]:
                    result=optimum(d,c,eta)
                    brute=[]
                    for i in range(n):
                        for j in range(i,n):
                            # LP selects full interior, boundary fractions and zero exterior.
                            bounds=[(0,0)]*i+[(0,1)]+[(1,1)]*max(0,j-i-1)
                            if j>i:bounds += [(0,1)]
                            bounds += [(0,0)]*(n-j-1)
                            if len(bounds)!=n:continue
                            moment=d.w*x;mass=d.w
                            a=[];b=[]
                            if np.isfinite(eta):
                                a=[moment,-moment];b=[c*(d.mu+eta*d.sigma),-c*(d.mu-eta*d.sigma)]
                            r=linprog(np.zeros(n),A_ub=a or None,b_ub=b or None,
                                      A_eq=mass[None,:],b_eq=[c],bounds=bounds,method='highs',options={'threads':1})
                            if r.success:brute.append(x[j]-x[i])
                    self.assertTrue(brute)
                    self.assertAlmostEqual(result['width'],min(brute),places=8)
                    self.assertGreaterEqual(result['closed_mass'],c-1e-12)
        d=WeightedDraw([0,1,5],[2,3,1]);s=fixed_shift(d,0,.7)
        self.assertAlmostEqual(s['mass'],.7)
        self.assertNotAlmostEqual(float(d.closed_interval_stats(s['L'],s['U'])['mass']),.7)

    def test_loss_gradient_and_sliding_mean(self):
        d=MixtureDraw([1],[.4],[1.7])
        s=fixed_shift(d,.1,.8);L,U=s['L'],s['U'];c=.8
        # Independent integration of the product-loss risk with finite differences.
        def risk(ss,v):
            def f(y):
                z=y*y-ss*y+v
                return (c*z+max(-z,0)-c*y*y-c*.1*(ss-2*y))*float(d.density(y))
            return sum(quad(f,a,b,epsabs=1e-10)[0] for a,b in [(-np.inf,L),(L,U),(U,np.inf)])
        ss=L+U;v=L*U;h=1e-5
        self.assertLess(abs((risk(ss+h,v)-risk(ss-h,v))/(2*h)),2e-6)
        self.assertLess(abs((risk(ss,v+h)-risk(ss,v-h))/(2*h)),2e-6)
        u=s['start'];h=1e-5
        def sliding(t):
            a,b=d.quantile(t),d.quantile(t+c)
            return float(d.interval_raw(a,b,1))/c
        self.assertAlmostEqual((sliding(u+h)-sliding(u-h))/(2*h),(U-L)/c,places=6)
        with self.assertRaises(ValueError):fixed_shift(d,100,.8)

    def test_continuous_global_multimode(self):
        from .functional import window
        for d,c in [(MixtureDraw([1],[0],[1]),.9),
                    (MixtureDraw([.44,.12,.44],[-4,0,4],[.002,.05,.002]),.4),
                    (MixtureDraw([.6,.4],[-1,1],[.03,.1],'positive'),.7)]:
            s=optimum(d,c,np.inf,max_evaluations=16384,relative_gap=2e-5)
            u=np.linspace(1e-7,1-c-1e-7,10001)
            L,U,_=window(d,u,c);width=U-L
            # Independent dense grid plus local reference in each basin.
            ids=np.flatnonzero((width[1:-1]<=width[:-2])&(width[1:-1]<=width[2:]))+1
            refs=[minimize_scalar(lambda t:float(np.diff(d.quantile([t,t+c]))[0]),
                   bounds=(u[i-1],u[i+1]),method='bounded',options={'xatol':1e-14}).fun for i in ids]
            self.assertTrue(refs)
            self.assertLessEqual(abs(s['width']-min(refs)),max(s['numerical_gap'],1e-6*d.sigma))
            self.assertNotEqual(s['status'],'unresolved_global_gap')
        self.assertAlmostEqual(optimum(MixtureDraw([1],[0],[1]),eta=np.inf)['width'],2*norm.ppf(.95),places=6)

    def test_solver_cap_and_affine(self):
        d=MixtureDraw([.5,.5],[-2,2],[.3,.3])
        s=optimum(d,eta=np.inf,max_evaluations=65,grid=65)
        self.assertEqual(s['status'],'unresolved_global_gap')
        for eta in [0,.1]:
            a=optimum(d,eta=eta);b=optimum(MixtureDraw([.5,.5],[-2,2],[.3,.3],offset=7,scale=3),eta=eta)
            np.testing.assert_allclose([b['L'],b['U']],[7+3*a['L'],7+3*a['U']],atol=2e-5)
            absolute=optimum(d,eta=None,epsilon=eta*d.sigma)
            self.assertAlmostEqual(a['width'],absolute['width'],places=8)
        p=Prior();pp=p.transformed(7,3)
        self.assertEqual(pp.offset,7);self.assertEqual(pp.anchor,3)

    def test_bb_replay_and_rng(self):
        x=np.linspace(-2,3,20);expected=generator(551).exponential(size=20)
        d=bb(x,2,551)[0]
        np.testing.assert_allclose(d.w,expected/expected.sum(),rtol=1e-14)
        np.random.seed(551);before=np.random.get_state();bb(x,2,552);after=np.random.get_state()
        np.testing.assert_array_equal(before[1],after[1])
        self.assertEqual(float(joint_probability(bb(x,50,1),[x[0],x[-1]])['joint_lower'][0]),1)

    def test_dp_exact_beta_and_moment_identities(self):
        x=np.linspace(-1,1,15);B=3000;ds=direct_dp(x,B,77)
        info=dp_content_probability(x,-.6,.6,.5)
        mass=np.array([d.interval_raw(-.6,.6) for d in ds]);mu=np.array([d.mu for d in ds])
        self.assertLess(abs(mass.mean()-info['mean']),6*np.sqrt(info['variance']/B))
        self.assertLess(abs(mass.var()-info['variance']),.002)
        self.assertLess(abs((mass>=.5).mean()-info['probability']),6*np.sqrt(.25/B))
        expected_mu=x.sum()/(len(x)+1)
        expected_raw2=(4+np.sum(x*x))/(len(x)+1)
        mean_variance=(expected_raw2-expected_mu**2)/(len(x)+2)
        self.assertLess(abs(mu.mean()-expected_mu),6*np.sqrt(mean_variance/B))
        self.assertLess(abs(mu.var()-mean_variance),.01)
        self.assertLess(max(d.metadata['first_moment_bound'] for d in ds),1e-8)
        self.assertLess(max(d.metadata['second_moment_bound'] for d in ds),1e-8)
        # The proper DP can place positive mass outside a BB-certain range.
        prob=dp_content_probability([.99,1,1.01],.99,1.01,.9,domain='positive')['probability']
        self.assertLess(prob,.5)

    def test_truncated_ig_independent_density(self):
        g=generator(1)
        for a,b,lo,hi in [(3.,.25,.0009,4.),(20.,40.,.1,.3),(3.,1e-5,3.,4.),(.5,1e-5,3.,4.)]:
            v=truncated_ig(g,np.full(8000,a),np.full(8000,b),lo,hi)
            self.assertTrue(((v>=lo)&(v<=hi)).all())
            # Integrate a rescaled density to avoid underflow of its normalizer.
            mode=np.clip(b/(a+1),lo,hi);top=invgamma.logpdf(mode,a,scale=b)
            f=lambda y:np.exp(invgamma.logpdf(y,a,scale=b)-top)
            den=quad(f,lo,hi,epsabs=1e-11)[0]
            mean=quad(lambda y:y*f(y),lo,hi,epsabs=1e-11)[0]/den
            second=quad(lambda y:y*y*f(y),lo,hi,epsabs=1e-11)[0]/den
            self.assertLess(abs(v.mean()-mean),6*np.sqrt(max(0,second-mean**2)/len(v))+1e-7)

    def test_component_conditional_and_one_component_posterior(self):
        p=Prior(global_sd=0);x=np.array([-.7,.2,.8,1.3])
        n,k,m,a,b=component_posterior(x,np.zeros(len(x),int),1,0,p)
        self.assertEqual(k[0],4.25)
        self.assertAlmostEqual(m[0],x.sum()/4.25)
        fit=dpm(x,draws=1500,warmup=0,chains=4,K=1,prior=p,seed=991)
        self.assertLess(abs(fit['location'].mean()-m[0]),.025)
        v=fit['variance'].ravel();means=fit['location'].ravel()
        standardized=(means-m[0])/np.sqrt(v/k[0])
        self.assertLess(abs(standardized.mean()),.05)
        self.assertLess(abs(standardized.var()-1),.08)
        probs=(invgamma.cdf(v,a[0],scale=b[0])-invgamma.cdf(p.variance_min,a[0],scale=b[0]))/(invgamma.cdf(p.variance_max,a[0],scale=b[0])-invgamma.cdf(p.variance_min,a[0],scale=b[0]))
        self.assertLess(abs(probs.mean()-.5),.02)

    def test_menu_joint_checks_fallback(self):
        x=np.linspace(.1,3,500)
        self.assertEqual(len(observed_menu(x)),595)
        self.assertLess(len(observed_menu(np.repeat(np.arange(10),50))),595)
        a,b=bb(x,768,9991),bb(x,768,9992)
        r=common_decision(x,a,b)
        self.assertIsNotNone(r['interval'])
        with self.assertRaises(ValueError):common_decision(x,a,a)
        # Certifier must refuse to trust undiagnosed dependent draws.
        r=common_decision(x,a,b,chains=4,quality={'passed':False})
        self.assertFalse(r['posterior_approved']);self.assertTrue(r['fallback'])
        v=np.tile(np.arange(16),4)[:,None]
        self.assertTrue(np.isfinite(batch_mcse(v,4)).all())
        with self.assertRaises(ValueError):
            joint_probability([MixtureDraw([1],[0],[1],metadata={'model':'DPM'})],[0,1])

    def test_joint_is_not_product_of_marginals_and_dp_limit(self):
        a=WeightedDraw([.1,100],[.99,.01])
        b=WeightedDraw([-5,.1,5.2],[.1,.8,.1])
        q=joint_probability([a,b],[0,.2])
        self.assertEqual(float(q['joint_lower'][0]),0)
        self.assertEqual(float(q['content'][0]),.5)
        self.assertEqual(float(q['mean'][0]),.5)
        x=np.linspace(-1,1,20);k=int(((x>=-.5)&(x<=.5)).sum())
        tiny=dp_content_probability(x,-.5,.5,.5,concentration=1e-8)
        np.testing.assert_allclose(tiny['probability'],beta.sf(.5,k,len(x)-k),atol=1e-8)


class InfrastructureTests(unittest.TestCase):
    def test_terminal_mass_gate_and_stale_scoring(self):
        import json
        from unittest.mock import patch
        from .inference import functional_prediction
        from .pipeline import score_only
        from .storage import write_json,seal
        c=json.loads(Path(__file__).with_name('config.json').read_text());c['etas']=[.1]
        draws=bb(np.linspace(-1,2,21),4,991)
        fit=dict(draws=draws,metadata={'model':'DPM'},weights=np.ones((4,1,1)),trace=np.zeros((4,1,3)))
        with tempfile.TemporaryDirectory() as temp:
            # Isolate the terminal guard from diagnostics: this stub supplies
            # a passing state gate only for this guard's unit test.
            with patch('research.bayesian_population.inference.assess',return_value={'passed':True}):
                result=functional_prediction(fit,c,Path(temp)/'diagnostics')
            self.assertFalse(result['quality']['terminal_mass_passed'])
            self.assertFalse(result['quality']['passed'])
            d=Path(temp)/'shard';write_json(d/'fixture.json',{})
            seal(d,dict(job={'phase':'development'},source_hashes={},config_sha256='stale'))
            with self.assertRaisesRegex(RuntimeError,'stale source/config'):
                score_only(d,c)

    def test_study_gate_and_missing_aggregation_never_fit(self):
        import os,json
        from unittest.mock import patch
        from .pipeline import fit_only,aggregate
        c=json.loads(Path(__file__).with_name('config.json').read_text())
        with tempfile.TemporaryDirectory() as temp,patch.dict(os.environ,{'MTI_BP_WORK':temp}):
            with self.assertRaises(RuntimeError):fit_only({},c)
            self.assertEqual(list(Path(temp).iterdir()),[])
            result=aggregate(c)
            self.assertFalse(result['complete'])
            self.assertEqual(result['recorded'],0)
            self.assertEqual(result['expected'],1536)
            self.assertEqual(list(Path(temp).iterdir()),[])

    def test_atomic_corrupt_missing_and_stale_lock(self):
        from .storage import write_json,seal,verify,require_confirmation_lock
        with tempfile.TemporaryDirectory() as temp:
            d=Path(temp);write_json(d/'a.json',{'x':1});seal(d,{'status':'fixture'})
            self.assertEqual(verify(d)['metadata']['status'],'fixture')
            with self.assertRaises(RuntimeError):write_json(d/'a.json',{'x':2})
            (d/'a.json').write_text('corrupt')
            with self.assertRaises(RuntimeError):verify(d)
            with self.assertRaises(FileNotFoundError):require_confirmation_lock(d,{})

    def test_analysis_bounds(self):
        from .analysis import kl_lower,coverage_interval,paired_limit,design_power
        self.assertEqual(kl_lower(0,100),0)
        self.assertLess(kl_lower(1,100),1)
        self.assertLess(kl_lower(.95,3000),.95)
        self.assertAlmostEqual(kl_lower(1,100),(.025/42)**.01)
        z=coverage_interval(95,100);self.assertLess(z['lower'],.95);self.assertGreater(z['upper'],.95)
        a=paired_limit(np.full(100,-.2),.01);self.assertAlmostEqual(a['limit'],-.2)
        for R in [1500,3000]:
            d=design_power(R)
            self.assertGreaterEqual(kl_lower(d['rate'],R),.95)
            self.assertLess(kl_lower((d['cutoff']-1)/R,R),.95)

    def test_generator_and_oracles(self):
        from .populations import FUNCTIONAL,OPERATIONAL,generate,truth,oracle,quantile,contact_constant
        self.assertAlmostEqual(contact_constant(),.184240745485511,places=12)
        for law in FUNCTIONAL+OPERATIONAL:
            x,meta=generate(law,100,0,9000001)
            y,m=generate(law,100,0,9000001)
            np.testing.assert_array_equal(x,y)
            F,M,mu,sd=truth(law,np.array([-np.inf,np.inf]))
            np.testing.assert_allclose(F,[0,1],atol=1e-13)
            np.testing.assert_allclose(M,[0,mu],atol=1e-11)
            self.assertGreater(sd,0)
            if law in FUNCTIONAL:
                last=np.inf
                for eta in [0,.05,.1,.25,1,np.inf]:
                    o=oracle(law,eta);self.assertLessEqual(o['W'],last+1e-10);last=o['W']
                    p,h,_,_=truth(law,np.array([o['L'],o['U']]))
                    self.assertAlmostEqual(float(np.diff(p)[0]),.9,places=11)
                    self.assertLessEqual(abs(float(np.diff(h)[0]/.9-mu)),eta*sd+1e-10)
        self.assertTrue(oracle('box',.1)['tie'])
        self.assertTrue(oracle('split',.25)['tie'])

    def test_frozen_path_compatibility_and_actions(self):
        from .legacy_adapter import frozen_prediction
        from .native import workdir
        x=np.linspace(-1,2,21);seed=441923;B=8
        d=workdir()/'compatibility-path'
        old=np.load(frozen_prediction(x,seed,d,B))
        ds=bb(x,B,seed)
        for i,draw in enumerate(ds):
            for j,eta in enumerate([0,.1,1]):
                s=optimum(draw,eta=eta)
                np.testing.assert_allclose([s['L'],s['U'],s['width']],old['draws'][i,j,:3],atol=1e-12)
        x=np.exp(np.linspace(-2,2,500))
        import json
        rows=json.loads(frozen_prediction(x,seed,workdir()/'compatibility-actions',operational=True).read_text())
        self.assertEqual(set(r[0] for r in rows),{'Dense','Strict','Trim1','Range'})
        for method in set(r[0] for r in rows):
            self.assertAlmostEqual(sum(r[3] for r in rows if r[0]==method),1)
        self.assertTrue(all(r[1]<=r[2] for r in rows))

    def test_transformed_prior_fit_and_predictor_boundary(self):
        import inspect
        from .inference import fit_population
        self.assertEqual(list(inspect.signature(fit_population).parameters),['data','support','config','seed','model'])
        # Log transform with transformed anchor yields identical kernel data
        # and parameter streams, as distinct from hidden unit robustness.
        p=Prior(global_sd=0);x=np.exp(np.linspace(-.7,.7,15));q=p.transformed(0,3)
        a=dpm(x,draws=8,warmup=5,chains=4,K=1,seed=562,domain='positive',prior=p)
        b=dpm(3*x,draws=8,warmup=5,chains=4,K=1,seed=562,domain='positive',prior=q)
        np.testing.assert_allclose(a['location'],b['location'],atol=1e-13)
        np.testing.assert_allclose([d.mu*3 for d in a['draws']],[d.mu for d in b['draws']],rtol=1e-12)


if __name__=='__main__':unittest.main(verbosity=2)
