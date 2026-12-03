import unittest
import numpy as np
from scipy.stats import chi2
from methods.novel.v3.jo_fast import (cauchy_combine,haar_dictionary,omnibus_dictionary,nuisance_gradient,
    efficient_moments,conditional_quasi_moments,mean_pvalue,quadratic_pvalue,fit)
from methods.novel.v3.null import MarginalNull
from methods.novel.v3.tests.test_v3 import fixture
from methods.novel.v3.inference import analytic_score

class FastJOTests(unittest.TestCase):
    def test_acat_equal_inputs_and_extreme_tails(self):
        for p in (1e-200,1e-12,.01,.25,.5,.9,.999):
            self.assertAlmostEqual(cauchy_combine([p]*4)/p,1.,places=10)
        self.assertAlmostEqual(cauchy_combine([1e-100,.2,.3,.4])/4e-100,1.,places=10)
    def test_tree_is_orthogonal_and_weights_control_union(self):
        z,paths,w,nodes=haar_dictionary((np.arange(16)+.5)/16)
        self.assertEqual(z.shape,(16,15));self.assertAlmostEqual(w.sum(),1.)
        np.testing.assert_allclose(z.T@z,np.diag(np.diag(z.T@z)),atol=1e-12)
        self.assertEqual(paths[14],[0,2,6,14])
        rng=np.random.default_rng(734)
        # Independently uniform local p-values: weighted min has size at most alpha.
        pp=rng.random((100000,15));combined=np.minimum(1,(pp/w).min(axis=1))
        self.assertLess(np.mean(combined<.05),.052)
    def test_chisquare_and_davies_reference(self):
        u=np.array([1.,2.]);v=np.diag([2.,2.])
        self.assertAlmostEqual(mean_pvalue(u,v),chi2.sf(2.5,2),places=12)
        self.assertAlmostEqual(quadratic_pvalue(u,v),chi2.sf(2.5,2),places=12)
    def test_combined_nuisance_gradient_matches_original_likelihood(self):
        n=MarginalNull(fixture(),dict(mean=[3.,-2.],variance=[.5,2.])).fit()
        theta=n.theta+np.array([.01,.02,-.01]);_,post,b,sg,hg,sk,ds=n.posterior(theta)
        np.testing.assert_allclose(nuisance_gradient(n,theta,post,b,sg,sk),n.evaluate(theta)[1],atol=1e-12)
    def test_batched_score_matches_existing_analytic_mean(self):
        d=fixture();n=MarginalNull(d).fit();z=np.column_stack([d.state,d.state**2])
        m=efficient_moments(n,z);ours=mean_pvalue(m['u'],m['covariance'])
        original=analytic_score(n,z,'A')['fixed_pvalue']
        self.assertAlmostEqual(ours,original,places=6)

    def test_quasi_information_matches_beta_binomial_simulation(self):
        from types import SimpleNamespace
        from scipy.special import logit
        d=fixture();mu=np.array([.15,.35,.65,.85]);kappa=20.
        null=SimpleNamespace(d=d,nd=4,ids=d.donor,theta=np.array([0.,np.log(kappa),0.]),b=logit(mu)[:,None],post=np.ones((4,1)))
        z=d.state[:,None];m=conditional_quasi_moments(null,z)
        rng=np.random.default_rng(1823);p=rng.beta(kappa*mu[d.donor],kappa*(1-mu[d.donor]),size=(40000,len(d.n)))
        y=rng.binomial(d.n,p);phi=1+(d.n-1)/(kappa+1);centered=z.copy()
        for i in range(4):
            ix=d.donor==i;centered[ix]-=np.average(z[ix],axis=0,weights=d.n[ix]/phi[ix])
        scores=(y-d.n*mu[d.donor])/phi@centered
        self.assertLess(abs(float(scores.mean()))/np.sqrt(m['covariance'][0,0]),.02)
        self.assertAlmostEqual(float(scores.var())/m['covariance'][0,0],1.,delta=.03)
        self.assertGreaterEqual(np.linalg.eigvalsh(m['covariance']).min(),0.)

    def test_both_interfaces_and_no_permutation_fallback(self):
        d=fixture();art=dict(training_chromosomes=['2'],pilots=[dict(coverage=4+k,theta=[np.log(20),np.log(.16)]) for k in range(15)])
        for model in ('J','O'):
            r=fit(d,model,art,resamples=99999)
            self.assertEqual(r['diagnostics']['resamples'],0)
            if model=='J':self.assertIsNotNone(r['pvalue'])
            self.assertIn(r['status'],('requires_calibration','invalid_analytic','invalid_null'))
            if r['pvalue'] is not None:self.assertTrue(0<=r['pvalue']<=1)

if __name__=='__main__':unittest.main()
