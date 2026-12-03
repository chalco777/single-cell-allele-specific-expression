import unittest
from dataclasses import replace
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from scipy.stats import betabinom, norm
import torch

from methods.novel.v1.model import Counts, Model, endpoint_logpmf, simulate, bootstrap_test

torch.set_num_threads(1)


class ProbabilityTests(unittest.TestCase):
    def test_high_depth_interior_log_probability_has_finite_second_derivative(self):
        eta=torch.tensor(-8.,dtype=torch.float64,requires_grad=True)
        ll=endpoint_logpmf(torch.tensor(2500.),torch.tensor(5000.),torch.sigmoid(eta),
                          torch.tensor(9897.),torch.tensor(.02))
        g,=torch.autograd.grad(ll,eta,create_graph=True)
        h,=torch.autograd.grad(g,eta)
        self.assertTrue(torch.isfinite(ll) and torch.isfinite(g) and torch.isfinite(h))
        expected=np.log(.98)+betabinom.logpmf(2500,5000,9897*expit(-8),9897*(1-expit(-8)))
        self.assertAlmostEqual(float(ll.detach()),expected,places=7)

    def test_normalization_and_mean_including_zero_coverage(self):
        for n in (0, 1, 2, 7, 25):
            for p in (.08, .5, .87):
                y = torch.arange(n+1, dtype=torch.float64)
                mass = torch.exp(endpoint_logpmf(y, torch.tensor(float(n)), torch.tensor(p, dtype=torch.float64),
                                                torch.tensor(4.), torch.tensor(.3))).numpy()
                self.assertAlmostEqual(float(mass.sum()), 1., places=7)
                self.assertAlmostEqual(float(mass @ np.arange(n+1)), n*p, places=6)

    def test_structural_zero_dropout_matches_scipy(self):
        y = np.arange(11)
        mass = endpoint_logpmf(torch.tensor(y), torch.tensor(10.), torch.tensor(.3, dtype=torch.float64),
                               torch.tensor(5.), torch.tensor(0.)).numpy()
        np.testing.assert_allclose(mass, betabinom.logpmf(y, 10, 1.5, 3.5), atol=1e-7)

    def test_single_molecule_cannot_identify_dropout_or_dispersion(self):
        for k in (.3, 20., 100.):
            for delta in (.01, .8):
                p = torch.exp(endpoint_logpmf(torch.tensor([0.,1.], dtype=torch.float64), torch.tensor(1.),
                                              torch.tensor(.3, dtype=torch.float64), torch.tensor(k), torch.tensor(delta))).numpy()
                np.testing.assert_allclose(p, [.7,.3], atol=1e-7)

    def test_donor_integral_against_independent_adaptive_quadrature(self):
        data = Counts(np.array([1,3]), np.array([5,4]), np.array([[1.,0],[1.,1]]), np.array(["a","a"]),
                      phase_prob=np.array([.7]))
        model = Model(data, nodes=55, fit_dropout=False, fixed_dropout=.2)
        theta = np.array([.2, .4, np.log(7), np.log(.3)])
        def integrand(b, sign):
            p = expit(sign*(data.X @ theta[:2]+b))
            probs = .8*betabinom.pmf(data.y, data.n, 7*p, 7*(1-p))
            return norm.pdf(b, scale=.3)*np.prod(probs)
        expected = .7*quad(integrand, -4, 4, args=(1,))[0] + .3*quad(integrand, -4, 4, args=(-1,))[0]
        actual = float(model.loglik_tensor(torch.tensor(theta)))
        self.assertAlmostEqual(actual, np.log(expected), places=8)

    def test_observed_allele_exchange_invariance_with_technical_anchors(self):
        data, _ = simulate(donors=4, cells=12, phase_prob=.8)
        model = Model(data)
        theta = torch.tensor([.2, .5, np.log(10), np.log(.4), -2., .3])
        # Swap observed REF/ALT, reverse reference bias/ambient pool and orientation probability.
        swapped = replace(data, y=data.n-data.y, bias=-data.bias, ambient_alt=1-data.ambient_alt, phase_prob=1-data.phase_prob)
        self.assertAlmostEqual(float(model.loglik_tensor(theta)), float(Model(swapped).loglik_tensor(theta)), places=8)

    def test_zero_total_cells_do_not_change_likelihood(self):
        data, _ = simulate(donors=3, cells=12)
        zero_n = data.n.copy(); zero_n[0] = 0
        zero_y = data.y.copy(); zero_y[0] = 0
        data = replace(data, y=zero_y, n=zero_n)
        keep = np.arange(len(data.y)) != 0
        trimmed = Counts(data.y[keep],data.n[keep],data.X[keep],data.donor[keep],
                         capture=data.capture[keep],bias=data.bias[keep],ambient=data.ambient[keep])
        theta = torch.tensor([.1,.4,np.log(12),np.log(.3),-2.,.5])
        self.assertAlmostEqual(float(Model(data).loglik_tensor(theta)), float(Model(trimmed).loglik_tensor(theta)), places=8)

    def test_autodiff_agrees_with_numerical_derivative(self):
        data, _ = simulate(donors=4, cells=10)
        model = Model(data, graph=np.array([[0.,1.]]), penalty=.2)
        theta = np.array([.1,.4,np.log(12),np.log(.3),-2.,.5])
        _, grad = model.evaluate(theta)
        eps = 1e-5
        numeric = np.array([(model.evaluate(theta+eps*np.eye(len(theta))[i])[0] - model.evaluate(theta-eps*np.eye(len(theta))[i])[0])/(2*eps) for i in range(len(theta))])
        np.testing.assert_allclose(grad, numeric, rtol=1e-4, atol=1e-5)


class ValidationTests(unittest.TestCase):
    def test_fractional_or_impossible_counts_rejected(self):
        for y,n in [([.5],[1]),([2],[1]),([-1],[2])]:
            with self.assertRaises(ValueError):
                Counts(y,n,[[1]], ["d"])

    def test_rank_deficient_and_unidentifiable_dropout_rejected(self):
        d = Counts([0,1,1],[1,1,1],np.ones((3,2)),[0,0,1])
        with self.assertRaises(ValueError):
            Model(d,fit_dropout=False).fit()
        d = Counts([0,1,1],[1,1,1],np.ones((3,1)),[0,0,1],capture=[-1,0,1])
        with self.assertRaises(ValueError):
            Model(d).fit()

    def test_known_synthetic_effect_recovery(self):
        d, truth = simulate(seed=843, donors=25, cells=50, coverage=15, effect=.9)
        fit = Model(d, nodes=35).fit(starts=2)
        self.assertTrue(fit.success, fit.to_dict())
        self.assertLess(abs(fit.beta[1]-truth["effect"]), .25)

    def test_invalid_observed_fit_cannot_produce_significance(self):
        d,_ = simulate(donors=5,cells=15)
        result = bootstrap_test(Model(d), [1], draws=2, starts=1, maxiter=1)
        self.assertEqual(result["status"], "invalid_fit")
        self.assertIsNone(result["pvalue"])


if __name__ == "__main__":
    unittest.main()
