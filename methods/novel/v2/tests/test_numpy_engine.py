import unittest
import numpy as np
import torch
from methods.novel.v1 import Counts,simulate
from methods.novel.v2 import AdaptiveModel
from methods.novel.v2.numpy_engine import NumpyAdaptiveModel
torch.set_num_threads(1)

class AnalyticTests(unittest.TestCase):
    def test_analytic_gradient_matches_autodiff(self):
        d,_=simulate(seed=901,donors=20,cells=25,coverage=10,effect=0,bias=0,ambient=0)
        a=AdaptiveModel(d,nodes=15);b=NumpyAdaptiveModel(d,nodes=15)
        rng=np.random.default_rng(733);base=np.array([.1,.6,np.log(20),np.log(.4),-2.,.6])
        for _ in range(12):
            theta=base+rng.normal(0,.2,6);va,ga=a.evaluate(theta);vb,gb=b.evaluate(theta)
            self.assertLess(abs(va-vb),1e-5)
            np.testing.assert_allclose(ga,gb,atol=1e-4,rtol=1e-4)

    def test_high_depth_boundary(self):
        rng=np.random.default_rng(71);n=np.full(80,5000);y=rng.binomial(n,.5)
        d=Counts(y,n,np.ones((80,1)),np.repeat(np.arange(4),20),capture=np.tile(np.linspace(-1,1,20),4))
        theta=np.array([-8.,9.2,1.1,-12.,4.])
        a=AdaptiveModel(d,nodes=25);b=NumpyAdaptiveModel(d,nodes=25)
        va,ga=a.evaluate(theta);vb,gb=b.evaluate(theta)
        self.assertTrue(np.isfinite(vb) and np.isfinite(gb).all())
        self.assertLess(abs(va-vb),1e-5)
        np.testing.assert_allclose(ga,gb,atol=1e-3,rtol=1e-4)

if __name__=='__main__':unittest.main()
