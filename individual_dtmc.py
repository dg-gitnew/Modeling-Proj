"""Four-state monthly model for students enrolled through graduation."""
import numpy as np
from scipy.linalg import expm

from suard import A, R, S, U, generator

STATES = ("S", "U", "A", "R")


def transition(rates, peer, step=1/12):
    """Use the campus peer proportions as a fixed external environment."""
    local = rates.copy()
    local[0] = 0
    lam = local[1] + local[2:4] @ peer
    q = generator(local, lam)[:4, :4]
    p = expm(step*q)
    if p.min() < -1e-14 or not np.allclose(p.sum(axis=1), 1, atol=1e-13, rtol=0):
        raise ArithmeticError("Transition matrix is not stochastic")
    return p, q


def absorb(p, target):
    stopped = p.copy()
    stopped[target] = np.eye(4)[target]
    return stopped


def exact(matrices, step=1/12):
    """Metrics by starting state, with occupation counted at interval starts."""
    distribution = np.eye(4)
    occupation = np.zeros_like(distribution)
    hits = [np.eye(4) for _ in STATES]
    episodes = np.zeros(4)
    for p in matrices:
        occupation += 12*step*distribution
        episodes += distribution[:, [S, U, R]] @ p[[S, U, R], A]
        distribution = distribution @ p
        for target in (U, A, R):
            hits[target] = hits[target] @ absorb(p, target)
    return {
        **{f"End{state}": distribution[:, i] for i, state in enumerate(STATES)},
        "EndActive": distribution[:, U]+distribution[:, A],
        "EverA": hits[A][:, A], "HitU": hits[U][:, U], "HitR": hits[R][:, R],
        "LeftS": 1-distribution[:, S],
        **{f"Months{state}": occupation[:, i] for i, state in enumerate(STATES)},
        "MonthsActive": occupation[:, U]+occupation[:, A], "EntriesA": episodes,
    }


def sample(p, starts, uniforms):
    """Rows of uniforms belong to students, columns to successive months."""
    paths = np.empty((len(starts), uniforms.shape[1]+1), dtype=np.uint8)
    paths[:, 0] = starts
    cumulative = p.cumsum(axis=1)
    cumulative[:, -1] = 1
    for month, draws in enumerate(uniforms.T):
        paths[:, month+1] = (draws[:, None] >= cumulative[paths[:, month]]).sum(axis=1)
    return paths


def wilson(values):
    estimate = np.mean(values)
    n = len(values)
    z = 1.95996398454005
    scale = 1 + z*z/n
    center = (estimate + z*z/(2*n))/scale
    radius = z*np.sqrt(estimate*(1-estimate)/n + z*z/(4*n*n))/scale
    return estimate, np.sqrt(estimate*(1-estimate)/n), max(0, center-radius), min(1, center+radius)
