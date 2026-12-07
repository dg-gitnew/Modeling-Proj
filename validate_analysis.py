"""Numerical cross-checks for the full analysis."""
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from scipy.optimize import root

from SUAR_Model import calculate_R0, simulate, substances
from suard import A, D, R, S, U, College, discrete_fundamental, fundamental, generator, individual

YEARS = np.linspace(0, 4, 17)


def validate():
    lines = []
    prior = pd.read_csv(Path(__file__).with_name("Sens Tables") / "03_Four_Year_Summary.csv")
    for name, info in substances.items():
        homogeneous = College.build(info, np.ones((1, 3)))
        uniform = College.build(info, np.ones((3, 3)))
        legacy = simulate(info["params"], info["y0"], times=YEARS).y
        assert_allclose(homogeneous.solve().sol(YEARS), legacy, atol=2e-5)
        assert_allclose(uniform.solve().sol(YEARS).reshape(3, 4, -1).sum(axis=0), legacy, atol=2e-5)
        old_counts = prior.loc[prior.Substance == name, ["End S", "End U", "End A", "End R"]]
        assert_allclose(legacy[:, -1], old_counts.to_numpy()[0], atol=1e-7)
        original_r0 = calculate_R0(**{key: value for key, value in info["params"].items() if key != "alpha"})
        assert_allclose(homogeneous.threshold(), original_r0)

        for model in (homogeneous, College.build(info), College.build(info, fixed=True)):
            pop = model.solve()
            assert_allclose(pop.sol(0), model.initial.ravel(), atol=1e-12)
            counts = pop.sol(YEARS).reshape(len(model.sizes), 4, -1)
            assert counts.min() >= 0
            assert_allclose(counts.sum(axis=1), np.broadcast_to(model.sizes[:, None], counts[:, 0].shape))
            assert_allclose(pop.sol(YEARS), model.solve(tol=2e-11).sol(YEARS), atol=3e-5)
            if model.rates[0, 0] > 0:
                check_equilibrium(model)
            for g in range(len(model.sizes)):
                check_individual(model, pop, g)

        for risks in (np.ones((1, 3)), np.ones((3, 3)), None):
            model = College.build(info) if risks is None else College.build(info, risks)
            critical = 1 / model.threshold()
            for scale, sign in ((.95*critical, -1), (critical, 0), (1.05*critical, 1)):
                shifted = College(model.rates.copy(), model.initial, model.groups)
                shifted.rates[:, 1] = 0
                shifted.rates[:, 2:4] *= scale
                zero = shifted.complete(np.zeros(3*len(model.sizes)))
                eig = np.sort(np.linalg.eigvals(shifted.jacobian(zero)).real)
                assert eig[-2] < 0
                if sign == 0:
                    assert abs(eig[-1]) < 1e-10
                    continue
                assert sign * eig[-1] > 0
                if sign > 0:
                    check_equilibrium(shifted, years=3500)
                if len(model.sizes) == 1:
                    signed = shifted.homogeneous_branches()["Nonzero branch"]
                    assert sign * signed[0, U] > 0
                    assert sign * np.linalg.eigvals(shifted.jacobian(signed)).real.max() < 0
                    assert_allclose(shifted.rhs(0, signed.ravel()), 0, atol=1e-8)
        lines.append(f"{name}: population, legacy agreement, generator, Markov, first passage, "
                     "equilibria, Jacobian, threshold and tolerance checks passed.")
    return "\n".join(lines) + "\n"


def check_equilibrium(model, years=450):
    eq = model.equilibrium()
    assert eq.min() >= 0
    assert_allclose(model.rhs(0, eq.ravel()), 0, atol=2e-8)
    integrated = model.solve(years).sol(years)
    assert_allclose(eq.ravel(), integrated, atol=2e-5)
    z = eq[:, 1:].ravel()
    numerical = root(model.reduced_rhs, model.solve(15).sol(15).reshape(-1, 4)[:, 1:].ravel())
    assert numerical.success
    assert_allclose(model.reduced_rhs(numerical.x), 0, atol=2e-7)
    assert_allclose(z, numerical.x, atol=2e-5)
    if len(model.sizes) == 1:
        branch = "Positive initiation" if model.rates[0, 1] else "Nonzero branch"
        assert_allclose(model.homogeneous_branches()[branch], eq, atol=1e-8)
    j = model.jacobian(eq)
    step = 1e-3 * np.eye(len(z))
    fd = np.column_stack([(model.reduced_rhs(z + h) - model.reduced_rhs(z - h)) / .002 for h in step])
    assert_allclose(j, fd, atol=1e-9)
    assert_allclose(np.sort_complex(np.linalg.eigvals(j)), np.sort_complex(np.linalg.eigvals(fd)), atol=2e-8)
    assert np.linalg.eigvals(j).real.max() < 0


def check_individual(model, pop, g):
    rates = model.rates[g]
    mu, _, _, _, gamma, d1, d2, rho = rates
    lam = model.initiation(model.initial)[g]
    q = generator(rates, lam)
    assert_allclose(q, [[-lam-mu, lam, 0, 0, mu], [0, -gamma-d1-mu, gamma, d1, mu],
                        [0, 0, -d2-mu, d2, mu], [0, rho, 0, -rho-mu, mu], [0]*5])
    assert_allclose(q.sum(axis=1), 0, atol=1e-14)
    markov = individual(model, pop, g)
    assert_allclose(markov.sol(0)[:25].reshape(5, 5), np.eye(5))
    states = markov.sol(YEARS)
    p = states[:25].reshape(5, 5, -1)
    assert_allclose(p.sum(axis=1), 1, atol=1e-12)
    assert p.min() >= -1e-12
    assert_allclose(p[:4, D], np.tile(1 - np.exp(-mu*YEARS), (4, 1)), atol=2e-10)
    assert_allclose(markov.sol(2)[:25].reshape(5, 5) @
                    individual(model, pop, g, 2, 4).sol(4)[:25].reshape(5, 5),
                    p[:, :, -1], atol=3e-9)
    assert_allclose(states, individual(model, model.solve(tol=2e-11), g, tol=2e-11).sol(YEARS), atol=1e-8)
    hits = states[25:40].reshape(3, 5, -1)
    assert hits.min() >= -1e-12
    assert_allclose(hits.sum(axis=1), 1, atol=1e-12)
    assert (np.diff(hits[[0, 1, 2], [U, A, A]], axis=1) >= -1e-12).all()
    assert (hits[1, A] >= p[S, A] - 1e-12).all()
    assert ((states[40] >= 0) & (states[40] <= YEARS)).all()

    # Replacement-track CTMC with reset-to-S uses the same force as the population.
    from suard import integrate
    def replacement_rhs(t, p):
        force = model.initiation(pop.sol(t).reshape(-1, 4))[g]
        return p @ generator(rates, force, replacement=True)[:4, :4]
    expected = integrate(replacement_rhs, (0, 4), model.initial[g]).sol(YEARS)
    assert_allclose(expected, pop.sol(YEARS).reshape(-1, 4, len(YEARS))[g], atol=1e-5)
    if mu == 0:
        assert_allclose(model.initial[g] @ p[:4, :4, -1], expected[:, -1], atol=1e-5)
    else:
        equilibrium = model.equilibrium()
        force = model.initiation(equilibrium)[g]
        assert_allclose(equilibrium[g] @ generator(rates, force, replacement=True)[:4, :4], 0, atol=1e-8)
        for target in (U, A):
            _, f, b = fundamental(rates, force, target)
            assert f.min() >= 0 and b.min() >= 0 and b.max() <= 1 + 1e-12
            assert_allclose(b.sum(axis=1), 1)
            _, annual = discrete_fundamental(rates, force, target)
            assert_allclose(annual, b, atol=1e-12)
        _, f, _ = fundamental(rates, force, D)
        assert_allclose(f.sum(axis=1), 1/mu)


if __name__ == "__main__":
    print(validate(), end="")
