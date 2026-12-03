"""Experimental donor-integrated endpoint-mixture ASE regression.

See MODEL.md for assumptions and identifiability limits. float64 CPU only.
Author baseline methods are never emulated here.
"""
from dataclasses import dataclass, replace
import time

import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import minimize
from scipy.special import expit, logit
import torch


@dataclass(frozen=True)
class Counts:
    y: np.ndarray
    n: np.ndarray
    X: np.ndarray
    donor: np.ndarray
    capture: np.ndarray | None = None
    bias: np.ndarray | None = None
    ambient: np.ndarray | None = None
    ambient_alt: np.ndarray | None = None
    phase_prob: np.ndarray | None = None

    def __post_init__(self):
        y, n, X = (np.array(v, dtype=float, copy=True) for v in (self.y, self.n, self.X))
        donor = np.array(self.donor, copy=True)
        if y.ndim != 1 or n.shape != y.shape or donor.shape != y.shape or X.ndim != 2 or X.shape[0] != len(y) or not len(y):
            raise ValueError("Expected matched nonempty y/n/donor vectors and cell-by-coefficient X")
        if not np.isfinite(X).all() or not np.isfinite(y).all() or not np.isfinite(n).all():
            raise ValueError("Counts and design must be finite")
        if (n < 0).any() or (y < 0).any() or (y > n).any() or (y != np.floor(y)).any() or (n != np.floor(n)).any():
            raise ValueError("Require integer 0 <= y <= n")
        if any(v is None or str(v) in {"", "nan", "None"} for v in donor):
            raise ValueError("Missing donor labels")
        object.__setattr__(self, "y", y.astype(np.int64))
        object.__setattr__(self, "n", n.astype(np.int64))
        object.__setattr__(self, "X", X)
        object.__setattr__(self, "donor", donor)
        for name, default in [("capture", 0.), ("bias", 0.), ("ambient", 0.), ("ambient_alt", .5)]:
            value = getattr(self, name)
            arr = np.full(len(y), default) if value is None else np.broadcast_to(np.asarray(value, dtype=float), y.shape).copy()
            if not np.isfinite(arr).all():
                raise ValueError(f"{name} must be finite")
            if name in {"ambient", "ambient_alt"} and ((arr < 0).any() or (arr > 1).any()):
                raise ValueError(f"{name} outside [0,1]")
            object.__setattr__(self, name, arr)
        nd = len(np.unique(donor))
        phase = np.ones(nd) if self.phase_prob is None else np.asarray(self.phase_prob, dtype=float).copy()
        if phase.shape != (nd,) or not np.isfinite(phase).all() or ((phase < 0) | (phase > 1)).any():
            raise ValueError("phase_prob must give one probability per sorted unique donor, in [0,1]")
        object.__setattr__(self, "phase_prob", phase)


def endpoint_logpmf(y, n, probability, concentration, dropout):
    """Normalized conditional BB plus mean-preserving mass at both endpoints.

    n=0 is exactly uninformative. Tensors may broadcast over quadrature nodes.
    """
    probability = torch.as_tensor(probability, dtype=torch.float64)
    y, n, concentration, dropout = [torch.as_tensor(v, dtype=torch.float64, device=probability.device)
                                     for v in (y, n, concentration, dropout)]
    p = torch.clamp(probability, 1e-10, 1 - 1e-10)
    a, b = p * concentration, (1 - p) * concentration
    bb = (torch.lgamma(n + 1) - torch.lgamma(y + 1) - torch.lgamma(n - y + 1)
          + torch.lgamma(y + a) + torch.lgamma(n - y + b) - torch.lgamma(n + concentration)
          + torch.lgamma(concentration) - torch.lgamma(a) - torch.lgamma(b))
    # logaddexp's higher derivatives overflow for very separated components.
    # Interior observations have exactly zero endpoint mass: use their BB term
    # directly, rather than inserting a floating-point probability floor.
    delta = torch.clamp(dropout, min=0., max=1-1e-12)
    central = torch.log1p(-delta) + bb
    weight = torch.where(y == 0, 1-p, p)
    endpoint = torch.log(torch.clamp(delta,min=1e-100)) + torch.log(weight)
    combined = torch.logsumexp(torch.stack(torch.broadcast_tensors(central,endpoint)),dim=0)
    out = torch.where((y == 0) | (y == n),combined,central)
    out = torch.where(delta == 0,bb,out)
    return torch.where(n == 0, torch.zeros_like(out), out)


@dataclass
class Fit:
    theta: np.ndarray
    beta: np.ndarray
    concentration: float
    donor_sd: float
    dropout_coef: np.ndarray | None
    loglik: float
    objective: float
    success: bool
    message: str
    gradient_max: float
    boundary_parameters: list[int]
    seconds: float
    attempts: list[dict]

    def to_dict(self):
        return {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in vars(self).items()}


class Model:
    def __init__(self, data, *, nodes=25, fit_dropout=True, fixed_dropout=0., graph=None, penalty=0.):
        if nodes < 5:
            raise ValueError("Use at least five quadrature nodes")
        if not 0 <= fixed_dropout < 1 or penalty < 0:
            raise ValueError("Invalid dropout or graph penalty")
        self.data, self.nodes = data, nodes
        self.fit_dropout, self.fixed_dropout = fit_dropout, fixed_dropout
        self.p = data.X.shape[1]
        self.levels, ids = np.unique(data.donor, return_inverse=True)
        self.ids = torch.tensor(ids, dtype=torch.long)
        self.t = {name: torch.tensor(getattr(data, name), dtype=torch.float64)
                  for name in ["y", "n", "X", "capture", "bias", "ambient", "ambient_alt", "phase_prob"]}
        points, weights = hermgauss(nodes)
        self.points = torch.tensor(np.sqrt(2) * points, dtype=torch.float64)
        self.logweights = torch.tensor(np.log(weights / np.sqrt(np.pi)), dtype=torch.float64)
        self.graph = np.zeros((0, self.p)) if graph is None else np.asarray(graph, dtype=float)
        if self.graph.ndim != 2 or self.graph.shape[1] != self.p or not np.isfinite(self.graph).all():
            raise ValueError("graph must be finite edge-by-coefficient contrast matrix")
        self.D = torch.tensor(self.graph, dtype=torch.float64)
        self.penalty = penalty

    def components(self, theta):
        beta = theta[:self.p]
        k, sd = torch.exp(theta[self.p]), torch.exp(theta[self.p + 1])
        if self.fit_dropout:
            delta = torch.sigmoid(theta[self.p + 2] + theta[self.p + 3] * self.t["capture"])
        else:
            delta = torch.full_like(self.t["y"], self.fixed_dropout)
        return beta, k, sd, delta

    def loglik_tensor(self, theta):
        beta, k, sd, delta = self.components(theta)
        eta = (self.t["X"] @ beta)[:, None] + sd * self.points[None, :]
        orientation_ll = []
        for sign in (1., -1.):
            bio = torch.sigmoid(sign * eta)
            mixed = ((1 - self.t["ambient"][:, None]) * bio
                     + self.t["ambient"][:, None] * self.t["ambient_alt"][:, None])
            mixed = torch.clamp(mixed, 1e-10, 1-1e-10)
            obs_p = torch.sigmoid(torch.logit(mixed) + self.t["bias"][:, None])
            cell_ll = endpoint_logpmf(self.t["y"][:, None], self.t["n"][:, None], obs_p, k, delta[:, None])
            joint = torch.zeros((len(self.levels), self.nodes), dtype=torch.float64).index_add(0, self.ids, cell_ll)
            orientation_ll.append(torch.logsumexp(joint + self.logweights[None, :], dim=1))
        q = self.t["phase_prob"]
        positive = torch.where(q > 0, torch.log(torch.clamp(q, min=1e-300)), -torch.inf)
        negative = torch.where(q < 1, torch.log(torch.clamp(1-q, min=1e-300)), -torch.inf)
        return torch.logaddexp(positive + orientation_ll[0], negative + orientation_ll[1]).sum()

    def objective_tensor(self, theta):
        beta = theta[:self.p]
        edge = self.D @ beta
        # Smooth L1 graph penalty is fixed before testing; no claim of exact fusions.
        regularization = self.penalty * (torch.sqrt(edge.square() + 1e-8) - 1e-4).sum()
        return -self.loglik_tensor(theta) + regularization

    def evaluate(self, theta):
        value = torch.tensor(theta, dtype=torch.float64, requires_grad=True)
        out = self.objective_tensor(value)
        gradient, = torch.autograd.grad(out, value)
        return float(out.detach()), gradient.detach().numpy()

    def fit(self, *, starts=3, initial=None, maxiter=400):
        informative = self.data.n > 0
        if starts < 1 or maxiter < 1:
            raise ValueError("starts and maxiter must be positive")
        if not informative.any() or self.p == 0 or np.linalg.matrix_rank(self.data.X[informative]) != self.p:
            raise ValueError("Design must have full column rank on positive-total cells")
        if self.fit_dropout and (np.count_nonzero(self.data.n >= 3) < 20 or np.ptp(self.data.capture[informative]) < 1e-8):
            raise ValueError("Estimating capture-linked endpoint mass needs >=20 cells with n>=3 and variable independent capture; otherwise fix dropout")
        began = time.perf_counter()
        bounds = [(-8., 8.)] * self.p + [(-2.3, 9.2), (-5., 1.1)]
        if self.fit_dropout:
            bounds += [(-12., 3.), (-4., 4.)]
        size = len(bounds)
        base = np.zeros(size)
        base[self.p:self.p+2] = [np.log(20), np.log(.3)]
        if self.fit_dropout:
            base[self.p+2:] = [-3., 0.]
        if np.allclose(self.data.X[:, 0], 1):
            base[0] = logit(np.clip((self.data.y.sum()+.5)/(self.data.n.sum()+1), .02, .98))
        candidates = []
        for i in range(starts):
            start = base.copy()
            if i == 0 and initial is not None:
                start = np.asarray(initial, dtype=float).copy()
                if start.shape != (size,):
                    raise ValueError("Initial parameter size mismatch")
            elif i:
                start[self.p+1] = np.log([.15, .6, 1.][(i-1) % 3])
                if self.p > 1:
                    start[1:self.p] = .25 * (-1 if i % 2 else 1)
                if self.fit_dropout:
                    start[self.p+2] = [-4., -1.5][(i-1) % 2]
            opt = minimize(self.evaluate, start, jac=True, method="L-BFGS-B", bounds=bounds,
                           options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-5, "maxls": 40})
            candidates.append(opt)
        finite = [r for r in candidates if np.isfinite(r.fun) and np.isfinite(r.x).all()]
        if not finite:
            raise RuntimeError("No finite optimization attempt")
        best = min(finite, key=lambda r: r.fun)
        value, grad = self.evaluate(best.x)
        # L-BFGS-B uses projected gradients; a bounded optimum need not have zero raw gradient.
        projected = grad.copy()
        boundary = []
        for j, (lo, hi) in enumerate(bounds):
            if min(abs(best.x[j]-lo), abs(best.x[j]-hi)) < 1e-5:
                boundary.append(j)
            if (best.x[j] <= lo+1e-5 and grad[j] > 0) or (best.x[j] >= hi-1e-5 and grad[j] < 0):
                projected[j] = 0
        gradmax = float(np.max(np.abs(projected)))
        valid = bool(best.success and gradmax < 1e-2)
        return Fit(best.x.copy(), best.x[:self.p].copy(), float(np.exp(best.x[self.p])),
                   float(np.exp(best.x[self.p+1])), best.x[self.p+2:].copy() if self.fit_dropout else None,
                   float(self.loglik_tensor(torch.tensor(best.x)).detach()), value, valid, str(best.message),
                   gradmax, boundary, time.perf_counter()-began,
                   [{"success": bool(r.success), "objective": float(r.fun), "iterations": int(r.nit), "message": str(r.message)} for r in candidates])

    def with_data(self, data):
        return Model(data, nodes=self.nodes, fit_dropout=self.fit_dropout, fixed_dropout=self.fixed_dropout,
                     graph=self.graph, penalty=self.penalty)

    def simulate(self, fit, rng):
        d = self.data
        _, ids = np.unique(d.donor, return_inverse=True)
        signs = np.where(rng.random(len(self.levels)) < d.phase_prob, 1., -1.)
        effect = rng.normal(0, fit.donor_sd, len(self.levels))[ids]
        bio = expit(signs[ids] * (d.X @ fit.beta + effect))
        mixed = (1-d.ambient)*bio + d.ambient*d.ambient_alt
        prob = expit(logit(np.clip(mixed, 1e-10, 1-1e-10)) + d.bias)
        delta = expit(fit.dropout_coef[0] + fit.dropout_coef[1]*d.capture) if self.fit_dropout else np.full(len(d.y), self.fixed_dropout)
        latent = rng.beta(np.maximum(prob*fit.concentration, 1e-10), np.maximum((1-prob)*fit.concentration, 1e-10))
        y = rng.binomial(d.n, latent)
        endpoint = rng.random(len(y)) < delta
        y[endpoint] = (rng.random(endpoint.sum()) < prob[endpoint]) * d.n[endpoint]
        return replace(d, y=y)


def simulate(*, seed=20261029, donors=20, cells=40, coverage=10, effect=.8,
             concentration=20., donor_sd=.4, dropout=.15, dropout_slope=.6,
             bias=.2, ambient=.1, phase_prob=1., trajectory="discrete", burst=False):
    """Small reproducible development generator, with optional non-BB stress data."""
    if donors < 2 or cells < 4 or coverage <= 0 or concentration <= 0 or donor_sd < 0 or not 0 <= dropout < 1:
        raise ValueError("Invalid simulation settings")
    rng = np.random.default_rng(seed)
    m = donors*cells
    donor = np.repeat(np.arange(donors), cells)
    state = rng.uniform(-1, 1, m)
    context = (state > 0).astype(float) if trajectory == "discrete" else state
    X = np.column_stack([np.ones(m), context])
    capture = rng.normal(size=m)
    n = rng.poisson(coverage*np.exp(-.25*capture))
    data = Counts(np.zeros(m), n, X, donor, capture=capture, bias=bias,
                  ambient=ambient, phase_prob=np.full(donors, phase_prob))
    coef = np.array([logit(dropout), dropout_slope]) if dropout > 0 else None
    truth = Fit(np.array([]), np.array([0., effect]), concentration, donor_sd, coef,
                np.nan, np.nan, True, "generating truth", 0., [], 0., [])
    model = Model(data, fit_dropout=dropout > 0)
    result = model.simulate(truth, rng)
    if burst:
        # Independent overdispersed allele production, then condition on the resulting total.
        # This differs from the fitted mean-preserving endpoint mixture.
        base = rng.gamma(1.5, coverage/3, m)
        donor_effect = rng.normal(0, donor_sd, donors)[donor]
        bio = expit(effect*context + donor_effect)
        a = rng.poisson(rng.gamma(.5, 2*base*bio))
        b = rng.poisson(rng.gamma(.5, 2*base*(1-bio)))
        result = replace(data, y=a, n=a+b, bias=0., ambient=0.)
    return result, {"effect": effect, "concentration": concentration, "donor_sd": donor_sd,
                    "dropout": dropout, "dropout_slope": dropout_slope, "trajectory": trajectory,
                    "generator": "gamma-Poisson allele stress" if burst else "endpoint BB", "seed": seed}


def bootstrap_test(model, tested, *, draws=99, seed=20261029, starts=3, maxiter=400):
    """Nuisance-refitted parametric bootstrap; invalid fits never become p-values."""
    tested = np.asarray(tested, dtype=int)
    if draws < 1 or tested.ndim != 1 or not len(tested) or len(set(tested)) != len(tested) or (tested < 0).any() or (tested >= model.p).any():
        raise ValueError("Invalid tested columns or bootstrap draw count")
    keep = np.array([i for i in range(model.p) if i not in tested])
    if not len(keep):
        raise ValueError("Keep intercept/nuisance columns under the null")
    # Null fixes tested coefficients at zero; all nuisance/dispersion parameters are refitted.
    null_data = replace(model.data, X=model.data.X[:, keep])
    null = Model(null_data, nodes=model.nodes, fit_dropout=model.fit_dropout,
                 fixed_dropout=model.fixed_dropout, graph=model.graph[:, keep], penalty=model.penalty)

    def paired(full_model, null_model):
        nf = null_model.fit(starts=starts, maxiter=maxiter)
        initial = np.zeros(full_model.p + len(nf.theta) - null_model.p)
        initial[keep] = nf.beta
        initial[full_model.p:] = nf.theta[null_model.p:]
        af = full_model.fit(starts=starts, initial=initial, maxiter=maxiter)
        stat = 2 * (nf.objective - af.objective)
        return nf, af, float(max(stat, 0.)), stat >= -1e-5

    began = time.perf_counter()
    nf, af, observed, nested = paired(model, null)
    result = {"status": "invalid_fit", "pvalue": None, "statistic": observed,
              "null": nf.to_dict(), "full": af.to_dict(), "draws": draws, "seed": seed,
              "minimum_pvalue": 1/(draws+1), "bootstrap_statistics": [], "failed_draws": 0}
    if not (nf.success and af.success and nested):
        result["seconds"] = time.perf_counter()-began
        return result
    rng = np.random.default_rng(seed)
    for _ in range(draws):
        null_draw = null.simulate(nf, rng)
        full_draw = replace(null_draw, X=model.data.X)
        try:
            nfb, afb, stat, ok = paired(model.with_data(full_draw), null.with_data(null_draw))
            if not (nfb.success and afb.success and ok):
                result["failed_draws"] += 1
            result["bootstrap_statistics"].append(stat)
        except (ValueError, RuntimeError, FloatingPointError):
            result["failed_draws"] += 1
            result["bootstrap_statistics"].append(None)
    if result["failed_draws"] == 0:
        exceed = int(np.count_nonzero(np.array(result["bootstrap_statistics"]) >= observed))
        result.update(status="development_only" if draws < 9999 else "requires_external_calibration",
                      pvalue=(exceed+1)/(draws+1), exceedances=exceed)
    result["seconds"] = time.perf_counter()-began
    return result
