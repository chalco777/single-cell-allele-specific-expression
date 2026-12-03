"""Mathematical score identities and bootstrap calibration, independent of real outcomes."""
import unittest
import numpy as np
from scipy.special import expit,gammaln,logsumexp
from methods.novel.v3.h_score import multiplier_test,_moments,_penalty_gradient
from methods.novel.v3.models import donor_center
from methods.novel.v3.null import MarginalNull
from methods.novel.v3.simulation import generate,metadata

class ScoreTests(unittest.TestCase):
    def test_fixed_draw_reproducibility_and_resolution(self):
        a=np.random.default_rng(44).normal(size=(20,4))
        x=multiplier_test(a,draws=9999,seed=11,batch=333)
        y=multiplier_test(a,draws=9999,seed=11,batch=2048)
        self.assertEqual(x,y)
        self.assertGreaterEqual(x["pvalue"],.0001)
        self.assertLessEqual(x["pvalue"],1.)
    def test_gaussian_cluster_null(self):
        rng=np.random.default_rng(43)
        vals=[multiplier_test(rng.normal(size=(20,4)),draws=1999,seed=i)["pvalue"] for i in range(3000)]
        rate=np.mean(np.asarray(vals)<.05)
        self.assertGreater(rate,.025)
        self.assertLess(rate,.065)
    def test_mean_and_variance_scores_are_likelihood_derivatives(self):
        meta=metadata(45,donors=12,cells=8)
        d=generate("H",5,0.,46,meta)
        null=MarginalNull(d,dynamic=d.state-.5).fit()
        self.assertTrue(null.diagnostics["success"])
        z=donor_center(d.state[:,None],null.ids,null.info)
        target,nuisance=_moments(null,null.theta,z)
        grad=null.evaluate(null.theta)[1]
        np.testing.assert_allclose(nuisance.sum(axis=0),_penalty_gradient(null,null.theta)-grad,atol=1e-8)
        def ll(p,y,n,k):
            aa=k*p;bb=k*(1-p)
            return gammaln(y+aa)+gammaln(n-y+bb)-gammaln(n+k)+gammaln(k)-gammaln(aa)-gammaln(bb)
        def shifted(beta,i):
            keep=null.ids==i
            pp=expit(null.theta[0]+null.b[i][None,:])
            kk=np.exp(null.theta[1]+null.theta[-1]*null.dynamic[keep,None])
            yy=d.y[keep,None];nn=d.n[keep,None]
            alt=expit(null.theta[0]+null.b[i][None,:]+beta*z[keep])
            delta=(ll(alt,yy,nn,kk)-ll(pp,yy,nn,kk)).sum(axis=0)
            return logsumexp(np.log(null.post[i])+delta)
        eps=1e-5;tau=1e-5
        for i in range(null.nd):
            mean=(shifted(eps,i)-shifted(-eps,i))/(2*eps)
            var=logsumexp(np.log([1/6,2/3,1/6])+np.array([shifted(-np.sqrt(3*tau),i),shifted(0,i),shifted(np.sqrt(3*tau),i)]))/tau
            self.assertAlmostEqual(mean,target[i,0],places=5)
            self.assertAlmostEqual(var,target[i,1],places=3)
    def test_positive_signal_and_too_few_donors(self):
        a=np.random.default_rng(47).normal(size=(30,4))
        a[:,:3]+=2
        self.assertLess(multiplier_test(a,draws=9999,seed=4)["pvalue"],.001)
        with self.assertRaises(ArithmeticError):
            multiplier_test(a[:5],draws=999,seed=4)

if __name__=="__main__":unittest.main()
