import unittest
import numpy as np
import torch
from methods.novel.v1 import simulate,Fit
from methods.novel.v2 import AdaptiveModel,likelihood_ratio_test
from simulations.check_quadrature import adaptive_loglik

torch.set_num_threads(1)

class AdaptiveTests(unittest.TestCase):
    def test_high_variance_likelihood_and_gradient(self):
        d,_=simulate(seed=904,donors=20,cells=100,coverage=30,effect=.8,donor_sd=.9)
        theta=np.array([.1,.8,np.log(20),np.log(.9),-2.,.6])
        f=Fit(theta,theta[:2],20.,.9,theta[4:],0.,0.,True,"test",0.,[],0.,[])
        ref,_=adaptive_loglik(d,f);m=AdaptiveModel(d,nodes=25)
        value,gradient=m.evaluate(theta)
        self.assertLess(abs(-value-ref),1e-6)
        eps=1e-5
        numeric=np.array([(m.evaluate(theta+eps*np.eye(6)[i])[0]-m.evaluate(theta-eps*np.eye(6)[i])[0])/(2*eps) for i in range(6)])
        np.testing.assert_allclose(gradient,numeric,rtol=1e-4,atol=1e-4)

    def test_uncertain_phase_likelihood(self):
        d,_=simulate(seed=708,donors=5,cells=25,coverage=12,phase_prob=.8)
        theta=np.array([.2,.8,np.log(12),np.log(.6),-2.,.4])
        f=Fit(theta,theta[:2],12.,.6,theta[4:],0.,0.,True,"test",0.,[],0.,[])
        ref,_=adaptive_loglik(d,f)
        ll=float(AdaptiveModel(d,nodes=25).loglik_tensor(torch.tensor(theta)).detach())
        self.assertLess(abs(ll-ref),1e-5)

    def test_lrt_diagnostics_and_null(self):
        d,_=simulate(seed=901,donors=20,cells=25,coverage=10,effect=0)
        r=likelihood_ratio_test(AdaptiveModel(d,nodes=15),[1],starts=2,check_nodes=25)
        self.assertEqual(r['status'],'requires_calibration')
        self.assertGreaterEqual(r['pvalue'],0);self.assertLessEqual(r['pvalue'],1)
        self.assertLess(r['quadrature_max_loglik_difference'],.01)

if __name__=='__main__':unittest.main()
