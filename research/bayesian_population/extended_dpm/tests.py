"""Independent finite partition and integration oracles, not implementation mirrors."""
import itertools, json, tempfile, unittest
import subprocess
from unittest.mock import patch
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import logsumexp
from scipy.stats import invgamma, norm
from ..engines import generator, truncated_ig
from .core import prior, log_marginal, log_z, partition_log_target, split_proposal, Collapsed, Blocked
from .moments import variance_rule


def partitions(n):
    def rec(a):
        if len(a)==n:yield tuple(a);return
        for k in range(max(a)+2):yield from rec(a+[k])
    return list(rec([0]))


def canonical(z):
    seen={};return tuple(seen.setdefault(int(k),len(seen)) for k in z)


class Tests(unittest.TestCase):
    def test_exploratory_constant_contrasts_are_not_equivalence(self):
        import pandas as pd
        from .comparison_report import export
        from .worker import OUT
        with tempfile.TemporaryDirectory(dir=str(OUT)) as tmp:
            root=Path(tmp);source=root/'source';dest=root/'report';source.mkdir();dest.mkdir();rows=[]
            for case in range(16):
                for model in ['DPM','BB','Dense']:
                    rows.append(dict(case=str(case),law='toy',n=100,model=model,status='software fixture',available=True,latent_count=-1,joint_success=1. if model!='Dense' else .75,content_success=1.,mean_success=1.,normalized_width=2.))
            (source/'rows.json').write_text(json.dumps(rows));export(source,dest)
            paired=pd.read_csv(dest/'scientific_paired.csv');q=paired[(paired.contrast=='DPM-BB')&(paired.target=='joint_success')].iloc[0]
            self.assertEqual(q['mean'],0.);self.assertLess(q.lower,0.);self.assertGreater(q.upper,0.)
            w=paired[(paired.contrast=='DPM-BB')&(paired.target=='normalized_width')].iloc[0];self.assertTrue(pd.isna(w.lower));self.assertIn('unresolved',w.uncertainty)
            cell=pd.read_csv(dest/'scientific_cells.csv');self.assertIn('Hoeffding',cell[cell.model=='Dense'].iloc[0].joint_success_uncertainty)

    def test_scientific_coupled_replay(self):
        from . import comparison_fit as cf
        from .worker import OUT,unpack
        from .fast import build
        from ..comp_validation.native import build as numerical_build
        build();numerical_build();x=np.array([.2,.5,1.,2.]);p=prior('fixed','real');controls=dict(sampler='collapsed',K=20)
        with tempfile.TemporaryDirectory(dir=str(OUT)) as tmp:
            dest=Path(tmp);z,metadata=cf.chain(x,'real',p,'collapsed',20,4,2000,715,991,0,dest)
            for i in [0,3]:
                coarse,fine=cf.replay_pair(x,'real',p,controls,715,dest,0,i);saved=unpack(z,i,'real',p,metadata[i]['population'])
                np.testing.assert_array_equal(coarse.weights,saved.weights);np.testing.assert_array_equal(coarse.loc,saved.loc);np.testing.assert_array_equal(coarse.variance,saved.variance)
                self.assertLessEqual(fine.metadata['residual_mass'],coarse.metadata['residual_mass'])

    def test_exploratory_exact_interval_zero_successes(self):
        from .comparison_report import binary_interval
        lo,hi=binary_interval(0,16)
        self.assertEqual(lo,0.);self.assertAlmostEqual(hi,1-.025**(1/16))
        self.assertEqual(binary_interval(16,16)[1],1.)

    def test_scientific_chain_failure_resume_prefix(self):
        from . import comparison_fit as cf
        from .worker import OUT
        from .fast import build
        build();x=np.array([.2,.5,1.,2.]);p=prior('fixed','real')
        with tempfile.TemporaryDirectory(dir=str(OUT)) as tmp:
            root=Path(tmp);original=Collapsed.step;counter=[0]
            def interrupted(s):
                counter[0]+=1
                if counter[0]==260:raise ArithmeticError('injected checkpoint interruption')
                return original(s)
            with patch.object(Collapsed,'step',interrupted):
                with self.assertRaises(ArithmeticError):cf.chain(x,'real',p,'collapsed',20,300,2,715,991,0,root/'resumed')
            a,am=cf.chain(x,'real',p,'collapsed',20,300,2,715,991,0,root/'resumed')
            b,bm=cf.chain(x,'real',p,'collapsed',20,300,2,715,991,0,root/'reference')
            for key in ['weights','location','variance','values','draw_ids']:np.testing.assert_array_equal(a[key],b[key])
            self.assertEqual(am,bm);self.assertTrue(list((root/'quarantine').glob('*/failure.json')))

    def test_scientific_fit_refuses_truth_metadata(self):
        from .comparison_fit import run
        with self.assertRaisesRegex(ValueError,'scoring/generating'):
            run(dict(law='Below',true_scale=3.))

    def test_random_global_slice_independent_gaussian_variance_oracle(self):
        x=np.array([-.4,.1,.3,.8]);p=prior('original','real');n=len(x)
        def density(v):
            cov=v*np.eye(n)+(v/p.mean_precision+p.global_sd**2)*np.ones((n,n))
            sign,det=np.linalg.slogdet(cov);diff=x-p.center
            return np.exp(-n/2*np.log(2*np.pi)-det/2-diff@np.linalg.solve(cov,diff)/2)*invgamma.pdf(v,p.variance_shape,scale=p.variance_scale)
        def conditional(v):
            precision=1/p.global_sd**2+p.mean_precision*n/(p.mean_precision+n)/v
            mean=(p.center/p.global_sd**2+p.mean_precision*x.sum()/(p.mean_precision+n)/v)/precision
            return mean,1/precision
        Z=quad(density,p.variance_min,p.variance_max,epsabs=1e-12)[0]
        mean=quad(lambda v:density(v)*conditional(v)[0],p.variance_min,p.variance_max,epsabs=1e-12)[0]/Z
        second=quad(lambda v:density(v)*(conditional(v)[0]**2+conditional(v)[1]),p.variance_min,p.variance_max,epsabs=1e-12)[0]/Z
        s=Collapsed(x,'real',p,173291,0);s.labels[:]=0;s._stats();draws=[]
        for i in range(4000):
            s.slice_global()
            if i>=500:draws.append(s.g)
        self.assertLess(abs(np.mean(draws)-mean),.06);self.assertLess(abs(np.mean(np.square(draws))-second),.1)

    def test_reconstructed_population_posterior_moment_oracle(self):
        p=prior('fixed','real');x=np.array([-2.,-1.,0.,2.]);s=Collapsed(x,'real',p,13,0);s.labels=np.array([0,0,0,1]);s._stats()
        def EV(a,b):
            z=invgamma.cdf(p.variance_max,a,scale=b)-invgamma.cdf(p.variance_min,a,scale=b)
            return quad(lambda v:v*invgamma.pdf(v,a,scale=b),p.variance_min,p.variance_max,epsabs=1e-12)[0]/z
        ids=np.flatnonzero(s.n);n=s.n[ids];means=s.s[ids]/n;k=p.mean_precision+n;m=s.s[ids]/k
        a=p.variance_shape+n/2;b=p.variance_scale+(s.t[ids]-s.s[ids]*means)/2+p.mean_precision*n*means**2/(2*k)
        ev=np.array([EV(aa,bb) for aa,bb in zip(a,b)]);ev0=EV(p.variance_shape,p.variance_scale);A=len(x)+p.alpha
        expected=float(n@m/A);hm2=(p.alpha*ev0/p.mean_precision+np.dot(n,m*m+ev/k))/A
        theta_var=np.dot(n*n,ev/k)/A**2;variance=(hm2-expected**2)/(A+1)+A/(A+1)*theta_var
        second=(p.alpha*(1+1/p.mean_precision)*ev0+np.dot(n,m*m+(1+1/k)*ev))/A
        values=[]
        for i in range(2048):
            d,_=s.population(38117,i);values.append([d.mu,d.mu*d.mu+d.sigma*d.sigma])
        v=np.asarray(values)
        self.assertLess(abs(v[:,0].mean()-expected),6*np.sqrt(variance/len(v)))
        self.assertLess(abs(v[:,0].var(ddof=1)-variance),.2*variance)
        self.assertLess(abs(v[:,1].mean()-second),6*v[:,1].std(ddof=1)/np.sqrt(len(v)))

    def test_diagnostic_units_and_true_constants(self):
        import pandas as pd
        from .worker import OUT
        x=generator(11933).normal(size=(4,256))
        with tempfile.TemporaryDirectory(dir=str(OUT)) as tmp:
            root=Path(tmp);factor=float(2.**-80);d=pd.DataFrame(dict(chain=np.repeat(np.arange(4),256),iteration=np.tile(np.arange(1,257),4),ordinary=x.ravel(),tiny=np.ldexp(x.ravel(),-80),constant=np.ones(1024)))
            d.to_csv(root/'input.csv',index=False)
            subprocess.run(['Rscript',str(Path(__file__).with_name('diagnostic_units.R')),str(root/'input.csv'),str(root/'output.csv')],check=True,capture_output=True,text=True)
            result=pd.read_csv(root/'output.csv').set_index('variable')
            self.assertTrue(result.quantile_indicators_preserved.all())
            for k in ['rhat','ess_bulk','ess_tail']:self.assertAlmostEqual(result.loc['ordinary',k],result.loc['tiny',k],places=8)
            self.assertAlmostEqual(result.loc['ordinary','mcse_mean'],result.loc['tiny','mcse_mean']/factor,places=12)
            self.assertTrue(result.loc['constant','exact_constant']);self.assertTrue(np.isnan(result.loc['constant','rhat']))

    def test_closed_moment_residual_bounds(self):
        from ..distributions import MixtureDraw
        from ..comp_validation.native import build
        from .closed_decision import bounds
        build()
        for domain in ['real','positive']:
            for offset,scale in [(0.,1.),(-2.,3.)]:
                r=1e-5;m=np.array([-.4,.8,3.]);v=np.array([.2,.4,.7])
                tail_second=m[-1]**2+v[-1] if domain=='real' else np.exp(2*m[-1]+2*v[-1])
                tail_first=np.sqrt(tail_second) if domain=='real' else np.exp(m[-1]+v[-1]/2)
                coarse=MixtureDraw([.6,.4],m[:2],v[:2],domain,offset,scale,dict(residual_mass=r,first_moment_bound=r*tail_first,second_moment_bound=r*tail_second))
                true=MixtureDraw([.6*(1-r),.4*(1-r),r],m,v,domain,offset,scale)
                I=offset+scale*np.array([[-10,10],[-1,2],[0,5],[.2,2],[1,100]])
                for c,eta in itertools.product([.2,.9],[0,.1,1.]):
                    lo,hi=bounds(coarse,I,c,eta);s=true.closed_interval_stats(I[:,0],I[:,1]);event=(s['mass']>=c)&(np.abs(s['displacement'])<=eta*true.sigma)
                    self.assertTrue(np.all(~lo|event));self.assertTrue(np.all(~event|hi))

    def test_native_target_and_proposal_parity(self):
        from .fast import build,library,parameters,proposal
        build();h,callbacks=library();rng=generator(142)
        for pname,domain in itertools.product(['fixed','original'],['real','positive']):
            p=prior(pname,domain)
            for n in [0,1,2,20,100,500]:
                x=rng.normal(size=max(n,1));s=x[:n].sum();t=x[:n]@x[:n]
                a=float(log_marginal(n,s,t,.4,p));b=h.edpm_logm(n,s,t,.4,parameters(p),*callbacks)
                self.assertAlmostEqual(a,b,places=9)
        x=np.array([-1.,-.2,.4,1.1]);p=prior('fixed','real')
        for bits in itertools.product([0,1],repeat=2):
            forced={1:bits[0],2:bits[1]}
            a=split_proposal(x,range(4),0,3,0,p,forced=forced)
            b=proposal(x,range(4),0,3,0,p,forced=forced)
            self.assertEqual(a[0],b[0]);self.assertAlmostEqual(a[1],b[1],places=12)
        # Native deterministic Gibbs sweep and Python reference use identical
        # pre-generated permutation/uniform coordinates, not merely same seeds.
        a=Collapsed(x,'real',p,184,0);b=Collapsed(x,'real',p,184,0,native=True)
        for _ in range(20):
            a.step();b.step();np.testing.assert_array_equal(a.labels,b.labels)
            np.testing.assert_allclose(a.n,b.n,atol=0);np.testing.assert_allclose(a.s,b.s,atol=1e-14)

    def test_long_allocation_statistics_and_native_resume(self):
        from .fast import build
        build();x=np.sort(generator(591).normal(size=100)*2)
        for chain in range(4):
            p=prior('original','real');a=Collapsed(x,'real',p,712901,chain,True,native=True)
            for _ in range(128):a.step()
            b=Collapsed(x,'real',p,712901,chain,True,native=True);b.restore(json.loads(json.dumps(a.state())))
            for _ in range(128):a.step();b.step()
            self.assertEqual(a.state(),b.state())

    def test_marginal_quadrature(self):
        for pname,domain in itertools.product(['fixed','original'],['real','positive']):
            p=prior(pname,domain);x=np.array([-.4,.2,1.3]);g=.3
            for n in [0,1,3]:
                y=x[:n];kn=p.mean_precision+n
                def integrand(v):
                    # Integrate m analytically as a multivariate normal using
                    # determinant lemma, then v by independent scalar quad.
                    cov=v*(np.eye(n)+np.ones((n,n))/p.mean_precision)
                    if n:
                        sign,det=np.linalg.slogdet(cov);d=y-g
                        likelihood=np.exp(-n/2*np.log(2*np.pi)-det/2-d@np.linalg.solve(cov,d)/2)
                    else:likelihood=1.
                    return likelihood*invgamma.pdf(v,p.variance_shape,scale=p.variance_scale)
                den=invgamma.cdf(p.variance_max,p.variance_shape,scale=p.variance_scale)-invgamma.cdf(p.variance_min,p.variance_shape,scale=p.variance_scale)
                expected=quad(integrand,p.variance_min,p.variance_max,epsabs=1e-12)[0]/den
                self.assertAlmostEqual(float(log_marginal(n,y.sum(),y@y,g,p)),np.log(expected),places=8)

    def test_gibbs_exact_partition_stationarity(self):
        x=np.array([-1.2,-.8,.5,1.]);p=prior('fixed','real');states=partitions(4);index={z:i for i,z in enumerate(states)}
        lp=np.array([partition_log_target(x,z,0,p) for z in states]);pi=np.exp(lp-logsumexp(lp));P=np.zeros((len(states),len(states)))
        # Brute posterior enumeration conditional on all other allocations,
        # independent of the optimized sufficient-statistic Gibbs implementation.
        for a,z in enumerate(states):
            for i in range(4):
                others=[k for k in range(4) if k!=i]
                compatible=[j for j,s in enumerate(states) if canonical([s[k] for k in others])==canonical([z[k] for k in others])]
                q=pi[compatible]/pi[compatible].sum()
                P[a,compatible]+=q/4
        np.testing.assert_allclose(pi@P,pi,atol=2e-16)
        np.testing.assert_allclose(pi[:,None]*P,pi[None,:]*P.T,atol=2e-16)

    def test_split_merge_exhaustive_detailed_balance(self):
        x=np.array([-1.,-.2,.4,1.1]);p=prior('fixed','real');states=partitions(4);index={z:i for i,z in enumerate(states)}
        lp=np.array([partition_log_target(x,z,0,p) for z in states]);pi=np.exp(lp-logsumexp(lp));P=np.zeros((len(states),len(states)))
        for a,z0 in enumerate(states):
            z=np.array(z0)
            for i,j in itertools.permutations(range(4),2):
                aa,bb=z[[i,j]];members=np.flatnonzero((z==aa)|(z==bb))
                if aa==bb:
                    rest=sorted(set(members)-{i,j});proposals=[]
                    for bits in itertools.product([0,1],repeat=len(rest)):
                        forced=dict(zip(rest,bits));sides,q=split_proposal(x,members,i,j,0,p,forced=forced)
                        cand=z.copy()
                        for k,side in sides.items():cand[k]=aa if side==0 else max(z)+1
                        proposals.append((cand,np.exp(q),-q))
                    self.assertAlmostEqual(sum(q for _,q,_ in proposals),1.)
                else:
                    forced={int(k):int(z[k]==bb) for k in members};_,q=split_proposal(x,members,i,j,0,p,forced=forced)
                    cand=z.copy();cand[z==bb]=aa;proposals=[(cand,1.,q)]
                for cand,q,corr in proposals:
                    b=index[canonical(cand)];accept=min(1.,np.exp(lp[b]-lp[a]+corr));mass=q*accept/12
                    P[a,b]+=mass;P[a,a]+=q/12-mass
        np.testing.assert_allclose(P.sum(axis=1),1,atol=1e-15)
        np.testing.assert_allclose(pi[:,None]*P,pi[None,:]*P.T,atol=3e-16)

    def test_empirical_partition_oracle(self):
        x=np.array([-1.,-.6,.8,1.]);p=prior('fixed','real');states=partitions(4)
        lp=np.array([partition_log_target(x,z,0,p) for z in states]);pi=np.exp(lp-logsumexp(lp))
        expected=np.array([sum(pi[j] for j,z in enumerate(states) if len(set(z))==k) for k in range(1,5)])
        for sm in [False,True]:
            c=Collapsed(x,'real',p,31279,0,sm);counts=np.zeros(4)
            for i in range(3000):
                c.step()
                if i>=500:counts[int(np.count_nonzero(c.n))-1]+=1
            self.assertLess(np.max(abs(counts/counts.sum()-expected)),.07)

    def test_k1_conditional_oracle(self):
        p=prior('fixed','real');x=np.array([-.3,.2,.7]);c=Blocked(x,'real',p,18,0,K=1)
        # K1 is a direct independent NIG draw each sweep; global fixed.
        v=[];m=[]
        for _ in range(2000):c.step();v.append(c.v[0]);m.append(c.m[0])
        kn=p.mean_precision+3;expected=x.sum()/kn
        self.assertLess(abs(np.mean(m)-expected),.015)
        self.assertTrue(np.all((np.array(v)>=p.variance_min)&(np.array(v)<=p.variance_max)))

    def test_checkpoint_prefix(self):
        for cls in [Collapsed,Blocked]:
            for domain in ['real','positive']:
                x=np.array([.2,.5,1,2]);p=prior('original',domain);a=cls(x,domain,p,13,0);b=cls(x,domain,p,13,0)
                for _ in range(10):a.step()
                b.restore(json.loads(json.dumps(a.state())))
                for _ in range(10):a.step();b.step()
                self.assertEqual(a.state(),b.state())

    def test_sealed_population_exact_restoration(self):
        from .worker import pack,unpack
        for domain in ['real','positive']:
            p=prior('fixed',domain);c=Collapsed(np.array([.2,.5,1.,2.]),domain,p,13,0)
            for i in range(20):
                d,_=c.population(119,i);restored=unpack(pack([d]),0,domain,p,d.metadata)
                np.testing.assert_array_equal(d.weights,restored.weights)
                self.assertEqual((d.mu,d.sigma,d.metadata),(restored.mu,restored.sigma,restored.metadata))

    def test_independent_diagnostic_quantile_repair(self):
        from .numerics import quantiles
        from ..distributions import MixtureDraw
        from scipy.special import ndtri
        probs=np.array([.05,.5,.95])
        for domain in ['real','positive']:
            sd=.1 if domain=='positive' else .001
            d=MixtureDraw([1.],[.001],[sd*sd],domain)
            with patch('research.bayesian_population.extended_dpm.numerics.native_quantiles',side_effect=ArithmeticError('forced guard test')):
                q=quantiles(d,probs)[:,0]
            target=.001+sd*ndtri(probs)
            if domain=='positive':target=np.exp(target)
            np.testing.assert_allclose(q,target,rtol=1e-13,atol=1e-16)
            np.testing.assert_allclose(d.cdf(q),probs,atol=2e-14)

    def test_reconstruction_stream_refinement(self):
        for domain in ['real','positive']:
            c=Collapsed(np.array([.2,.8,1,2]),domain,prior('fixed',domain),18,0);c.step();before=c.state()
            a,_=c.population(13,10);b,_=c.population(13,10,True)
            self.assertEqual(c.state(),before)
            np.testing.assert_array_equal(a.loc,b.loc[:len(a.loc)])
            np.testing.assert_array_equal(a.variance,b.variance[:len(a.loc)])
            self.assertLess(a.metadata['second_moment_bound'],1e-8)
            self.assertLess(b.metadata['second_moment_bound'],1e-10)
            self.assertLess(abs(a.mu-b.mu),1e-8)

    def test_prior_quadrature(self):
        for name,domain in itertools.product(['fixed','original'],['real','positive']):
            p=prior(name,domain);v,w=variance_rule(p)
            self.assertAlmostEqual(w.sum(),1,places=8)
            for k in [1,2]:
                den=np.exp(log_z(p.variance_shape,p.variance_scale,p))
                oracle=quad(lambda t:t**k*invgamma.pdf(t,p.variance_shape,scale=p.variance_scale),p.variance_min,p.variance_max,epsabs=1e-12)[0]/den
                self.assertAlmostEqual(np.dot(w,v**k),oracle,places=8)

    def test_worker_chunk_resume_and_corruption(self):
        from . import worker
        from ..storage import verify
        from .fast import build
        build();x=np.array([.2,.5,1.,2.]);c=worker.config();c['warmup']=2
        with tempfile.TemporaryDirectory(dir=str(worker.OUT)) as tmp:
            root=Path(tmp);job=dict(kind='chain',key='tiny',fixture='normal100',prior='fixed',sampler='collapsed',chain=0,draws=4,phase='diagnosis')
            with patch.object(worker,'OUT',root),patch.object(worker,'config',lambda:c),patch.object(worker,'fixture',lambda _: (x,'real','testinput')):
                worker.chain(job);first,_,_=worker.load_chain('tiny');job['draws']=8;worker.chain(job);second,_,_=worker.load_chain('tiny')
                np.testing.assert_array_equal(first['values'],second['values'][:4]);self.assertEqual(len(second['draw_ids']),8)
                part=next((root/'chains/tiny').glob('chunk-*/parameters.npz'))
                with part.open('ab') as f:f.write(b'corrupt')
                with self.assertRaises(RuntimeError):worker.load_chain('tiny')

    def test_resource_reservation_and_failed_job(self):
        from . import controller,worker
        with tempfile.TemporaryDirectory(dir=str(worker.OUT)) as tmp:
            root=Path(tmp)
            with patch.object(controller,'OUT',root):
                with self.assertRaisesRegex(RuntimeError,'reservation'):
                    controller.batch([dict(key='overbudget',kind='benchmark',cpu_reserve=controller.config()['cpu_cap_seconds'])],1)
                with self.assertRaisesRegex(RuntimeError,'failed jobs'):
                    controller.batch([dict(key='intentional-bad-job',kind='invalid-kind',cpu_reserve=10)],1)
                r=[a for a in controller.records() if a['key']=='intentional-bad-job'];self.assertEqual(len(r),1);self.assertNotEqual(r[0]['exit_code'],0);self.assertGreater(r[0]['CPU_seconds'],0);self.assertLessEqual(r[0]['CPU_seconds'],10)

    def test_small_partition_simulation_based_calibration(self):
        from scipy.stats import chisquare
        rng=generator(18379305412760689117,1,19);p=prior('fixed','real');states=partitions(4);ranks=[]
        for trial in range(96):
            z=[];params=[];counts=[];x=[]
            for i in range(4):
                q=np.r_[counts,p.alpha];q=q/q.sum();j=int(rng.choice(len(q),p=q))
                if j==len(params):
                    v=float(truncated_ig(rng,p.variance_shape,p.variance_scale,p.variance_min,p.variance_max));m=np.sqrt(v/p.mean_precision)*rng.normal();params.append((m,v));counts.append(0)
                counts[j]+=1;z.append(j);m,v=params[j];x.append(m+np.sqrt(v)*rng.normal())
            x=np.array(x);lp=np.array([partition_log_target(x,s,0,p) for s in states]);prob=np.exp(lp-logsumexp(lp));posterior=rng.choice(len(states),size=31,p=prob)
            true=len(params);drawn=np.array([len(set(states[j])) for j in posterior]);less=np.count_nonzero(drawn<true);equal=np.count_nonzero(drawn==true)
            ranks.append(less+int(rng.integers(equal+1)))
        counts=np.bincount(np.asarray(ranks)//4,minlength=8)
        self.assertGreater(chisquare(counts).pvalue,1e-4)


if __name__=='__main__':unittest.main(verbosity=2)
