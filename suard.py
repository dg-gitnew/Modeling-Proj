"""Coupled SUAR counts, reduced equilibria, and individual SUARD probabilities."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

from SUAR_Model import param_names

S, U, A, R, D = range(5)
GROUPS = ("Low", "Medium", "High")
WEIGHTS = np.array([.3, .5, .2])
# Columns represent independent initiation, exposure/susceptibility and progression.
RISKS = np.array([[.5, .5, .65], [1., 1., 1.], [1.75, 1.75, 1.525]])
TOL = 2e-9


def integrate(rhs, span, initial, tol=TOL):
    sol = solve_ivp(rhs, span, np.asarray(initial).ravel(), dense_output=True,
                    rtol=tol, atol=tol / 100)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


@dataclass
class College:
    rates: np.ndarray
    initial: np.ndarray
    groups: tuple

    @classmethod
    def build(cls, info, risks=RISKS, fixed=False):
        weights = WEIGHTS if len(risks) == 3 else np.ones(1)
        rates = np.tile([info["params"][key] for key in param_names], (len(risks), 1))
        rates[:, 1:5] *= risks[:, [0, 1, 1, 2]]
        if fixed:
            rates[:, 0] = 0
        return cls(rates, weights[:, None] * info["y0"], GROUPS if len(risks) == 3 else ("All",))

    @property
    def sizes(self):
        return self.initial.sum(axis=1)

    def initiation(self, counts):
        u, a = counts.sum(axis=0)[1:3] / self.sizes.sum()
        return self.rates[:, 1] + self.rates[:, 2] * u + self.rates[:, 3] * a

    def rhs(self, _, flat):
        counts = flat.reshape(-1, 4)
        s, u, a, r = counts.T
        mu, _, _, _, gamma, delta1, delta2, rho = self.rates.T
        starts = self.initiation(counts) * s
        return np.column_stack((
            mu * (self.sizes - s) - starts,
            starts + rho * r - (mu + gamma + delta1) * u,
            gamma * u - (mu + delta2) * a,
            delta1 * u + delta2 * a - (mu + rho) * r,
        )).ravel()

    def solve(self, end=4, tol=TOL):
        return integrate(self.rhs, (0, end), self.initial, tol)

    def complete(self, reduced):
        ura = reduced.reshape(-1, 3)
        return np.column_stack((self.sizes - ura.sum(axis=1), ura))

    def reduced_rhs(self, reduced):
        return self.rhs(0, self.complete(reduced).ravel()).reshape(-1, 4)[:, 1:].ravel()

    def jacobian(self, counts):
        mu, _, bu, ba, gamma, delta1, delta2, rho = self.rates.T
        lam = self.initiation(counts)
        j = np.zeros((3 * len(mu),) * 2)
        for g in range(len(mu)):
            i = 3 * g
            j[i, 0::3] = counts[g, S] * bu[g] / self.sizes.sum()
            j[i, 1::3] = counts[g, S] * ba[g] / self.sizes.sum()
            j[i:i+3, i:i+3] += [
                [-lam[g] - mu[g] - gamma[g] - delta1[g], -lam[g], rho[g] - lam[g]],
                [gamma[g], -mu[g] - delta2[g], 0],
                [delta1[g], delta2[g], -mu[g] - rho[g]],
            ]
        return j

    def coefficients(self):
        mu, _, _, _, gamma, d1, d2, rho = self.rates.T
        k = gamma / (mu + d2)
        ell = (d1 + d2 * k) / (mu + rho)
        return k, ell, mu + gamma + d1 - rho * ell

    def threshold(self):
        k, _, loss = self.coefficients()
        _, _, bu, ba, *_ = self.rates.T
        # Common beta_A / beta_U ratio across recipient groups.
        return np.sum(self.sizes * (bu + k * ba) / loss) / self.sizes.sum()

    def equilibrium(self):
        """Physical equilibrium with maximal active use (if a positive branch exists)."""
        k, ell, loss = self.coefficients()
        _, alpha, bu, ba, *_ = self.rates.T
        nonzero = bu > 0
        ratio = ba[nonzero][0] / bu[nonzero][0] if nonzero.any() else 0
        h = 1 + k + ell
        weights = self.sizes / self.sizes.sum() * (1 + ratio * k)

        def share(pressure):
            lam = alpha + bu * pressure
            return lam / (loss + h * lam)

        upper = 1 + ratio * k.max()
        if not alpha.any():
            if self.threshold() <= 1:
                pressure = 0.
            else:
                pressure = brentq(
                    lambda x: weights @ (bu / (loss + h * bu * x)) - 1, 0, upper)
        else:
            pressure = brentq(lambda x: weights @ share(x) - x, 0, upper)
        u = self.sizes * share(pressure)
        return self.complete(np.column_stack((u, k * u, ell * u)).ravel())

    def homogeneous_branches(self):
        """All physical roots and the local signed continuation when alpha=0."""
        k, ell, loss = (v.item() for v in self.coefficients())
        _, alpha, bu, ba, *_ = self.rates[0]
        b = bu + k * ba
        h = 1 + k + ell
        if alpha == 0:
            fractions = {"Substance-free": 0.}
            if b > 0:
                fractions["Nonzero branch"] = (b - loss) / (h * b)
        else:
            roots = np.roots([h * b, loss + h * alpha - b, -alpha])
            fractions = {"Positive initiation": float(x) for x in roots if 0 < x < 1 / h}
        return {key: self.complete(self.sizes[0] * u * np.array([1, k, ell]))
                for key, u in fractions.items()}


def generator(rates, lam, target=None, replacement=False):
    mu, _, _, _, gamma, d1, d2, rho = rates
    q = np.zeros((5, 5))
    q[S, U], q[U, A], q[U, R], q[A, R], q[R, U] = lam, gamma, d1, d2, rho
    q[:4, S if replacement else D] += mu
    q -= np.diag(q.sum(axis=1))
    if target is not None:
        q[target] = 0
    return q


def individual(model, population, group, start=0, end=4, tol=TOL):
    """P and three occupancy/first-hit rows, using the same force as the counts."""
    rates = model.rates[group]
    initial = np.r_[np.eye(5).ravel(), np.eye(5)[[S, S, U]].ravel(), 0.]

    def rhs(t, state):
        lam = model.initiation(population.sol(t).reshape(-1, 4))[group]
        q = generator(rates, lam)
        p = state[:25].reshape(5, 5)
        hits = state[25:40].reshape(3, 5)
        hit_u = q.copy()
        hit_a = q.copy()
        hit_u[U] = 0
        hit_a[A] = 0
        return np.r_[(p @ q).ravel(), hits[0] @ hit_u,
                     (hits[1:] @ hit_a).ravel(), p[S, A]]

    return integrate(rhs, (start, end), initial, tol)


def fundamental(rates, lam, target=D):
    q = generator(rates, lam, target)
    absorbing = [D] if target == D else [target, D]
    transient = [i for i in range(4) if i != target]
    h = q[np.ix_(transient, transient)]
    k = q[np.ix_(transient, absorbing)]
    f = np.linalg.solve(-h, np.eye(len(transient)))
    return transient, f, f @ k


def discrete_fundamental(rates, lam, target, step=1):
    """Sample the continuously absorbing chain, preserving within-step hits."""
    transient = [i for i in range(4) if i != target]
    p = expm(step * generator(rates, lam, target))
    t = p[np.ix_(transient, transient)]
    n = np.linalg.solve(np.eye(len(t)) - t, np.eye(len(t)))
    return n, n @ p[np.ix_(transient, [target, D])]
