"""Check the hand-written statistics against independent calculations."""
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import linprog, minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'members/plots/velocity_substructure_tests'))
import substructure_stats as ss


def dip_by_linear_programming(x):
    """Dip from its definition: best unimodal CDF (value just before/at each point), any mode."""
    x = np.sort(x)
    n = len(x)
    best = 1
    for m in range(n):
        # Unknowns: CDF left of/at each point (an atom is allowed only at the mode), and distance d
        # g[0..m] = left limits up to the mode; g[m+1..n] = values from the mode onwards.
        size = n + 2
        px = np.r_[x[:m+1], x[m:]]
        low = np.r_[np.arange(m + 1), np.arange(m, n)] / n
        high = np.r_[np.arange(1, m + 2), np.arange(m + 1, n + 1)] / n
        low[m + 1], high[m] = (m + 1) / n, m / n     # at the mode the jump is free
        rows, rhs = [], []
        for j in range(n + 1):
            for sign, bound in ((-1, high[j]), (1, low[j])):
                r = np.zeros(size); r[j] = sign; r[-1] = -1
                rows.append(r); rhs.append(sign * bound)
            if j < n:
                r = np.zeros(size); r[j], r[j+1] = 1, -1
                rows.append(r); rhs.append(0)
        for a, b, sign in ((0, m + 1, 1), (m + 1, n + 1, -1)):
            for j in range(a, b - 2):
                r = np.zeros(size)
                h1, h2 = px[j+1] - px[j], px[j+2] - px[j+1]
                r[j], r[j+1], r[j+2] = -sign / h1, sign * (1/h1 + 1/h2), -sign / h2
                rows.append(r); rhs.append(0)
        cost = np.zeros(size); cost[-1] = 1
        fit = linprog(cost, np.array(rows), rhs, bounds=[(0, 1)] * (n + 1) + [(0, 1)])
        best = min(best, fit.fun)
    return max(best, 1 / (2 * n))


def test_dip_matches_definition():
    rng = np.random.default_rng(1)
    for i in range(12):
        x = rng.normal(size=14) + (i % 3) * 2 * (np.arange(14) % 2)
        assert np.isclose(ss.dip(x), dip_by_linear_programming(x), atol=1e-6)


def test_dip_limits():
    assert np.isclose(ss.dip(np.arange(20.)), 1 / 40)
    two_spikes = np.r_[np.linspace(0, .001, 50), np.linspace(1, 1.001, 50)]
    assert ss.dip(two_spikes) > 0.23          # the maximum possible is 0.25


def test_anderson_darling_matches_scipy():
    x = np.random.default_rng(2).normal(size=36)
    assert np.isclose(ss.anderson_darling(x)[0], stats.anderson(x).statistic)


def test_mixture_matches_direct_optimizer():
    rng = np.random.default_rng(3)
    v = np.r_[rng.normal(-1500, 500, 20), rng.normal(1500, 700, 16)]
    err = rng.uniform(70, 400, 36)

    def negative_logl(p):
        w = 1 / (1 + np.exp(-p[0]))
        s = np.maximum(np.abs(p[3:]), ss.SIGMA_FLOOR)
        return -np.log(w * stats.norm.pdf(v, p[1], np.hypot(s[0], err))
                       + (1 - w) * stats.norm.pdf(v, p[2], np.hypot(s[1], err))).sum()
    direct = minimize(negative_logl, [0, -1500, 1500, 500, 500], method='Nelder-Mead',
                      options=dict(maxiter=20000, maxfev=20000, xatol=1e-4, fatol=1e-8))
    assert np.isclose(ss.fit_mixture(v, err, 2)[0][0], -direct.fun, atol=0.01)


def test_ds_finds_planted_group():
    rng = np.random.default_rng(4)
    x, y, v = rng.normal(size=(3, 40)) * np.array([[1], [1], [1000]])
    x[:8] = 5 + .1 * x[:8]
    v[:8] = 3000 + .1 * v[:8]
    groups = ss.neighbor_groups(x, y, 6)
    null = ss.ds_delta(ss.permutations(v, 999, rng), groups).sum(-1)
    assert ss.p_upper(ss.ds_delta(v, groups).sum(), null) < 0.01
