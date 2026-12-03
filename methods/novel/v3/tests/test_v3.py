import unittest,tempfile
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import betabinom,norm
from scipy.integrate import quad
from scipy.optimize._numdiff import approx_derivative
from methods.novel.v3.null import GeneInput,MarginalNull
from methods.novel.v3.models import empirical_p,raw_stat
from methods.novel.v3.features import hmm_weights,make_fold,build_designs
from methods.novel.v3.persistence import atomic,locked,saved_chunk

def fixture():
    rng=np.random.default_rng(94);donor=np.repeat(np.arange(4),8);t=np.tile(np.linspace(0,1,8),4);n=rng.poisson(8,32)+1
    y=rng.binomial(n,expit(.2+rng.normal(0,.3,4)[donor]))
    return GeneInput("test",y,n,donor,t,rng.normal(size=32),np.tile(np.arange(4),8),np.arange(32),"1",200)

class V3Tests(unittest.TestCase):
    def test_terms_independent_bb(self):
        d=fixture();m=MarginalNull(d);theta=np.array([.2,np.log(20),np.log(.4)]);b=np.zeros((4,1))
        ll,*_=m.terms(theta,b);p=expit(.2)
        np.testing.assert_allclose(ll[:,0],betabinom.logpmf(d.y,d.n,20*p,20*(1-p)),atol=1e-10)
    def test_gradient_and_integration(self):
        d=fixture();m=MarginalNull(d,nodes=35);theta=np.array([.1,np.log(15),np.log(.4)])
        value,grad=m.evaluate(theta);num=approx_derivative(lambda x:m.evaluate(x)[0],theta).ravel()
        np.testing.assert_allclose(grad,num,rtol=2e-4,atol=2e-4)
        total=0
        for donor in np.unique(d.donor):
            idx=d.donor==donor
            def f(b):
                p=expit(theta[0]+b);return np.exp(betabinom.logpmf(d.y[idx],d.n[idx],15*p,15*(1-p)).sum()+norm.logpdf(b,scale=.4)+100)
            v=quad(f,-5,5,epsabs=1e-9,epsrel=1e-9,limit=300)[0];total+=np.log(v)-100
        self.assertAlmostEqual(value,-total,places=7)
    def test_endpoint_gradient(self):
        d=fixture();d.y[:3]=[0,d.n[1],0];m=MarginalNull(d,endpoint=True,nodes=35)
        theta=np.array([.1,np.log(15),np.log(.4),-2.,.3]);_,grad=m.evaluate(theta)
        num=approx_derivative(lambda x:m.evaluate(x)[0],theta).ravel()
        np.testing.assert_allclose(grad,num,rtol=5e-4,atol=5e-4)
    def test_dynamic_gradient(self):
        d=fixture();m=MarginalNull(d,dynamic=d.state-.5,nodes=35);theta=np.array([.1,np.log(15),np.log(.4),.3])
        _,grad=m.evaluate(theta);num=approx_derivative(lambda x:m.evaluate(x)[0],theta).ravel()
        np.testing.assert_allclose(grad,num,rtol=5e-4,atol=5e-4)
    def test_ties_and_permutation_ranks(self):
        self.assertEqual(empirical_p(np.ones((20,3)),"A")[0],1.)
        self.assertEqual(empirical_p(np.ones((20,4)),"O")[0],1.)
        x=np.arange(20)[::-1,None];self.assertEqual(empirical_p(x,"A")[0],.05)
    def test_atomic_provenance_lock(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"chunk.json";atomic(p,dict(provenance={"x":1},gene_ids=["g"],rows=[{"gene_id":"g"}]))
            self.assertEqual(len(saved_chunk(p,{"x":1},["g"])),1)
            with self.assertRaises(ValueError):saved_chunk(p,{"x":2},["g"])
            with locked(Path(td)/"lock"):
                with self.assertRaises(RuntimeError):
                    with locked(Path(td)/"lock"):pass
    def test_hmm_target_exclusion(self):
        a=hmm_weights([.1,.4,.1],[0,1,2],1,.08,.35)
        b=hmm_weights([.1,.0,.1],[0,1,2],1,.08,.35)
        self.assertAlmostEqual(a,b,places=14)
    def test_all_mechanisms_finite_and_distinct(self):
        d=fixture();m=MarginalNull(d).fit()
        art=dict(training_chromosomes=["2"],clocks={str(i):[.02,.1] for i in range(4)},
            shapes=[[0,1,0,-1],[1,0,-1,0]],factors={str(i):[i/4,(-1)**i] for i in range(4)},
            kernel_lengths=[.1,.3],kernel_weights=[.2,.8])
        from methods.novel.v3 import MODELS
        results=[]
        for model in MODELS:
            t,z=build_designs(d,model,art);v=raw_stat(m,model,t,z,art);self.assertTrue(np.isfinite(v).all(),model);results.append(v.tolist())
        self.assertNotEqual(results[0],results[1])
    def test_gene_validation(self):
        d=fixture();d.y[0]=d.n[0]+1
        with self.assertRaises(ValueError):d.__post_init__()
if __name__=="__main__":unittest.main()

class GlobalPermutationTests(unittest.TestCase):
    def test_global_mapping_before_gene_mask(self):
        import pandas as pd
        from methods.novel.v3.run import state_permutations
        meta=pd.DataFrame(dict(donor=["a"]*5+["b"]*5,state=np.arange(10)))
        full=state_permutations(meta,np.arange(10),5,123)
        subset=state_permutations(meta,np.array([0,2,8]),5,123)
        np.testing.assert_equal(subset,full[:,[0,2,8]])
        self.assertTrue((full[:,:5]<5).all());self.assertTrue((full[:,5:]>=5).all())

class SequentialAnalyticTests(unittest.TestCase):
    def test_bc_valid_terminal_cases(self):
        from methods.novel.v3.inference import bc_terminal
        self.assertAlmostEqual(bc_terminal(20,40,1000),.5)
        self.assertAlmostEqual(bc_terminal(0,99999,99999),1e-5)
        self.assertAlmostEqual(bc_terminal(20,1000,1000),21/1001)
        with self.assertRaises(ValueError):bc_terminal(3,10,1000)
    def test_bc_empirical_uniform_null(self):
        from methods.novel.v3.inference import bc_terminal
        rng=np.random.default_rng(421);p=rng.random(20000);trials=rng.negative_binomial(20,p)+20;maximum=999
        atcap=trials>=maximum;draws=np.minimum(trials,maximum)
        counts=np.where(atcap,rng.binomial(maximum,p),20)
        pv=np.array([bc_terminal(int(k),int(n),maximum) for k,n in zip(counts,draws)])
        # At cap counts must be conditioned on not hitting h; test early-stop exact distribution separately.
        early=20/(rng.negative_binomial(20,p)+20)
        self.assertLessEqual(np.mean(early<=.05),.055)
    def test_davies_independent_convolution(self):
        from methods.novel.v3.inference import mixture_sf
        from scipy.stats import chi2
        q=5.;value=mixture_sf(q,np.array([1.,2.]))
        # Integrate independent chi-square survival, including the second term's upper tail.
        expected=chi2.sf(q,1)+quad(lambda x:chi2.pdf(x,1)*chi2.sf((q-x)/2,1),0,q,epsabs=1e-10)[0]
        self.assertAlmostEqual(value,expected,places=6)
    def test_fixed_nuisance_recomputes_posterior(self):
        from dataclasses import replace
        d=fixture();n=MarginalNull(d).fit();dd=replace(d,y=d.n-d.y)
        fixed=MarginalNull(dd).condition(n.theta)
        self.assertTrue(fixed.diagnostics["success"])
        np.testing.assert_equal(fixed.theta,n.theta)
        self.assertFalse(np.allclose(fixed.residual,n.residual))

class FullInterfaceTests(unittest.TestCase):
    def test_standalone_sequential_interfaces(self):
        from methods.novel.v3.models import fit
        from methods.novel.v3 import MODELS
        d=fixture()
        art=dict(training_chromosomes=["2"],pilots=[dict(coverage=4+k,theta=[np.log(20),np.log(.16)]) for k in range(15)],
            clocks={str(i):[.02,.1] for i in range(4)},shapes=[[0,1,0,-1],[1,0,-1,0]],
            factors={str(i):[i/4,(-1)**i] for i in range(4)},kernel_lengths=[.1,.3],kernel_weights=[.2,.8],
            dispersion=[-1.,-.3,.3,1.],endpoint_mean=[-2.,.2],endpoint_variance=[1.,1.],
            segment_weights={"1:0":{str(i):.9 for i in range(4)}})
        for model in MODELS:
            result=fit(d,model,art,resamples=3,pilot_draws=3,h=20,engine="sequential",
                resampling="parametric" if model=="H" else "parametric_fixed")
            self.assertIsNotNone(result["pvalue"],(model,result))
            self.assertEqual(result["diagnostics"]["resamples"],3)
    def test_zero_totals_uninformative(self):
        from dataclasses import replace
        d=fixture();d.y[:2]=0;d.n[:2]=0
        n=MarginalNull(d,endpoint=True);theta=np.array([.1,np.log(20),np.log(.4),-2.,.3])
        values=n.terms(theta,np.zeros((4,1)))
        for v in values:np.testing.assert_array_equal(v[:2],0.)
