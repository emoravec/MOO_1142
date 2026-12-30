"""Statistics used by run_substructure_tests.py to look for more than one velocity population.

Velocities are in km/s throughout. All p-values come from simulations or permutations, computed
as (1 + number at least as extreme) / (1 + number of simulations), so they are never exactly zero.
"""
import numpy as np
from scipy import stats

# Smallest intrinsic dispersion a mixture component may have. Without a floor, a component can
# shrink onto one galaxy and make the likelihood meaninglessly large.
SIGMA_FLOOR = 200.0


def p_upper(observed, simulated):
    """One-sided p-value: how often is a simulated value >= the observed one?"""
    simulated = np.asarray(simulated)
    return (1 + np.sum(simulated >= observed - 1e-12)) / (1 + simulated.size)


# ---------------------------------- one-dimensional tests ------------------------------------- #
def anderson_darling(v):
    """Anderson-Darling A^2 against a Gaussian with the sample mean and sigma. v: (..., N)."""
    v = np.sort(np.atleast_2d(v), axis=-1)
    n = v.shape[-1]
    z = (v - v.mean(-1, keepdims=True)) / v.std(-1, ddof=1, keepdims=True)
    i = np.arange(1, n + 1)
    return -n - np.mean((2 * i - 1) * (stats.norm.logcdf(z) + stats.norm.logsf(z[:, ::-1])), -1)


def _convex_minorant(x, y):
    """Indices of the points on the greatest convex minorant of (x, y)."""
    hull = []
    for m in range(len(x)):
        while len(hull) >= 2:
            a, b = hull[-2], hull[-1]
            if (y[b] - y[a]) * (x[m] - x[a]) < (y[m] - y[a]) * (x[b] - x[a]):
                break
            hull.pop()
        hull.append(m)
    return np.array(hull)


def dip(v):
    """Hartigan & Hartigan (1985) dip: the smallest sup-distance between the data CDF and any
    unimodal CDF. Shrinks the candidate modal interval until its hulls agree within the dip.
    """
    x, counts = np.unique(v, return_counts=True)
    n = counts.sum()
    upper = np.cumsum(counts) / n
    lower = upper - counts / n
    lo, hi, d = 0, len(x) - 1, 1 / n
    while hi > lo:
        s = slice(lo, hi + 1)
        g = lo + _convex_minorant(x[s], lower[s])
        l = lo + _convex_minorant(x[s], -upper[s])
        points = np.arange(lo, hi + 1)
        gcm = np.interp(x[s], x[g], lower[g])
        lcm = np.interp(x[s], x[l], upper[l])
        touch = np.union1d(g, l)
        gap = (lcm - gcm)[touch - lo]
        at = touch[gap.argmax()]
        if gap.max() <= d:
            break
        # New modal interval: from the last minorant to the next majorant contact point
        new_lo, new_hi = g[g <= at].max(), l[l >= at].min()
        d = max(d, (upper[s] - gcm)[points <= new_lo].max(), (lcm - lower[s])[points >= new_hi].max())
        if (new_lo, new_hi) == (lo, hi):
            break
        lo, hi = new_lo, new_hi
    return d / 2


def fit_mixture(v, err, k, equal_sigma=False, n_screen=60, n_iter=300, seed=0,
                n_random=12):
    """Maximum-likelihood k-Gaussian mixture, with each galaxy's error added to the dispersion.

    v: (B, N) stack of data sets, fitted together. Returns (logL, weights, means, sigmas), where
    sigmas are intrinsic (measurement error removed). Every EM start gets n_screen
    steps; the best three then continue to n_iter, and the best of those is kept.
    """
    v = np.atleast_2d(np.asarray(v, float))
    b, n = v.shape
    s2 = np.broadcast_to(np.asarray(err, float)**2, v.shape)[:, None, :, None]
    rng = np.random.default_rng(seed)
    if k == 1:
        q = np.array([[0.5]])
    else:
        # Deterministic starts at quantiles, including lopsided ones, plus random starts.
        base = {2: [[.25, .75], [.1, .6], [.4, .9], [.03, .5], [.5, .97]],
                3: [[.15, .5, .85], [.05, .4, .8], [.2, .6, .95]]}[k]
        q = np.vstack([base, np.sort(rng.uniform(0, 1, (n_random, k)), 1)])
    m = np.stack([np.quantile(v, qq, axis=1) for qq in q])                # starts, k, B
    m = np.moveaxis(m, -1, 0)                                              # B, starts, k
    total = v.var(1)[:, None, None]
    var = np.broadcast_to(total / k**2, m.shape).copy()
    w = np.full(m.shape, 1 / k)
    x = v[:, None, :, None]
    for step in range(n_iter + 1):
        t = var[:, :, None] + s2
        logp = np.log(w[:, :, None]) - .5 * (np.log(2 * np.pi * t) + (x - m[:, :, None])**2 / t)
        top = logp.max(-1, keepdims=True)
        ratio = np.exp(logp - top)
        norm = ratio.sum(-1, keepdims=True)
        logl = (top + np.log(norm))[..., 0].sum(-1)
        if step == n_iter:
            break
        if step == n_screen and m.shape[1] > 3:
            keep = np.argsort(-logl, axis=1)[:, :3]
            pick = lambda a: np.take_along_axis(a, keep[:, :, None], 1)
            w, m, var = pick(w), pick(m), pick(var)
            continue
        r = ratio / norm
        shrink = var[:, :, None] / t
        mean_true = m[:, :, None] + shrink * (x - m[:, :, None])
        nk = r.sum(2) + 1e-12
        w = nk / nk.sum(-1, keepdims=True)
        m = (r * mean_true).sum(2) / nk
        scatter = (r * ((mean_true - m[:, :, None])**2 + shrink * s2)).sum(2)
        var = (scatter.sum(-1, keepdims=True) / n * np.ones(k)) if equal_sigma else scatter / nk
        var = np.maximum(var, SIGMA_FLOOR**2)
    best = logl.argmax(1)
    i = np.arange(b)
    return logl[i, best], w[i, best], m[i, best], np.sqrt(var[i, best])


def _lrt_chunk(args):
    v, err, equal_sigma, k = args
    return 2 * (fit_mixture(v, err, k, equal_sigma)[0] - fit_mixture(v, err, 1)[0])


def mixture_lrt(v, err, equal_sigma=False, k=2, chunk=100, pool=None):
    """Likelihood ratio 2(logL_k - logL_1) for every data set in the stack."""
    v = np.atleast_2d(v)
    err = np.broadcast_to(err, v.shape)
    jobs = [(v[i:i+chunk], err[i:i+chunk], equal_sigma, k) for i in range(0, len(v), chunk)]
    return np.concatenate(list((pool.map if pool and len(jobs) > 1 else map)(_lrt_chunk, jobs)))


def n_modes(v, h, grid=600):
    """Number of peaks in a Gaussian kernel density estimate with bandwidth h."""
    g = np.linspace(v.min() - 3 * h, v.max() + 3 * h, grid)
    f = np.exp(-.5 * ((g[:, None] - v) / h)**2).sum(1)
    return int(np.sum((f[1:-1] > f[:-2]) & (f[1:-1] >= f[2:])))


def critical_bandwidth(v, k=1):
    """Smallest kernel width for which the density has at most k peaks (Silverman 1981)."""
    lo, hi = 1.0, np.ptp(v)
    for _ in range(25):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if n_modes(v, mid) <= k else (mid, hi)
    return hi


def largest_weighted_gap(v):
    """Largest normalised weighted gap (Beers+1990) in the middle of the sorted velocities."""
    v = np.sort(v)
    n = len(v)
    i = np.arange(1, n)
    g = np.sqrt(i * (n - i) * np.diff(v))
    return (g / stats.trim_mean(g, .25)).max()


# -------------------------------- position-velocity tests ------------------------------------- #
def neighbor_groups(x, y, n_neighbors):
    """Row i lists galaxy i and its n_neighbors nearest neighbours on the sky."""
    d = np.hypot(x[:, None] - x, y[:, None] - y)
    return np.argsort(d, axis=1, kind='stable')[:, :n_neighbors + 1]


def ds_delta(v, groups):
    """Dressler & Shectman (1988) delta for each galaxy. v: (..., N)."""
    local = v[..., groups]
    mean, sigma = v.mean(-1)[..., None], v.std(-1, ddof=1)[..., None]
    return np.sqrt(groups.shape[1] / sigma**2
                   * ((local.mean(-1) - mean)**2 + (local.std(-1, ddof=1) - sigma)**2))


def permutations(v, n, rng):
    """n random reshuffles of the velocities among the fixed galaxy positions."""
    return rng.permuted(np.tile(v, (n, 1)), axis=1)


def mean_difference(v, mask):
    return v[..., mask].mean(-1) - v[..., ~mask].mean(-1)


def biweight_location(v, c=6.0):
    med = np.median(v)
    u = (v - med) / (c * np.median(np.abs(v - med)))
    k = np.abs(u) < 1
    return med + np.sum((v[k] - med) * (1 - u[k]**2)**2) / np.sum((1 - u[k]**2)**2)
