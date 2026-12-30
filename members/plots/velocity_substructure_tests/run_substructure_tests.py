"""Test whether the MOO J1142+1527 spec-z members contain more than one velocity population.

Five primary tests were chosen before looking at any result and are Holm-corrected together; all
other tests are secondary (exploratory). See REPORT.md for the explanation and conclusions.

Usage: python run_substructure_tests.py          (a few minutes on 6 cores)
Writes results.json, which make_figures.py and the report use.
"""
import json
import os
from multiprocessing import Pool
from pathlib import Path

# One math thread per process; the parallelism comes from the pool below.
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
from astropy.table import Table
from scipy import stats

import substructure_stats as ss

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
PYRO = BASE / 'members/specz/pyrostat'
SUBGROUPS = BASE / 'members/plots/velocity/subgroups/catalogs'
C = 299792.458
Z_REF = 1.1926                       # good-quality biweight redshift
VCOL = 'delta_v_pec_nonrel_biweight'
N_SIM = 5000                         # simulated single-Gaussian data sets
N_PERM = 20000                       # velocity reshuffles
N_POWER = 400                        # mocks per injected merger
DS_NEIGHBORS = 6                     # sqrt(36)
SEED = 1142
N_CORES = 6
POOL = None                          # set when the script runs
# XMM clump centers (J2000), from profile_fitting/XMM/XMM_fit_paper_coords.csv
MAIN = (15 * (11 + 42 / 60 + 47.4384 / 3600), 15 + 27 / 60 + 12.96 / 3600)
WEST = (15 * (11 + 42 / 60 + 45.216 / 3600), 15 + 27 / 60 + 20.16 / 3600)
CLOSE_PAIR_ID = 'J114246.0p152725'   # 1.50" from the JWST member J114245.9p152725
REMOVED_DUPLICATE = (15 * (11 + 42 / 60 + 43.4 / 3600), 15 + 27 / 60 + 6 / 3600, 1.1900, 0.003)


def lrt(*args):
    return ss.mixture_lrt(*args, pool=POOL)


def load(name='goodQ', z_ref=Z_REF):
    """Positions in arcsec from the Main X-ray clump, plus velocities and errors in km/s."""
    t = Table.read(PYRO / f'MOO_1142+1527.speczs.{name}.members.fits')
    t['ID'] = np.asarray(t['ID']).astype(str)
    d = dict(table=t, v=np.asarray(t[VCOL], float), ra=np.asarray(t['RA']), dec=np.asarray(t['Dec']))
    d['err'] = C * (np.asarray(t['Spec-z_err_hi']) + np.asarray(t['Spec-z_err_lo'])) / 2 / (1 + z_ref)
    return add_xy(d)


def add_xy(d):
    cosd = np.cos(np.radians(MAIN[1]))
    d['x'] = (d['ra'] - MAIN[0]) * cosd * 3600
    d['y'] = (d['dec'] - MAIN[1]) * 3600
    wx, wy = (WEST[0] - MAIN[0]) * cosd * 3600, (WEST[1] - MAIN[1]) * 3600
    d['west'] = np.hypot(d['x'] - wx, d['y'] - wy) < np.hypot(d['x'], d['y'])
    return d


def subset(d, keep):
    return add_xy({k: d[k][keep] for k in ('v', 'err', 'ra', 'dec')})


def null_mocks(v, err, n, rng):
    """Single-Gaussian data sets with the fitted mean and dispersion and the real errors."""
    _, _, m, s = ss.fit_mixture(v, err, 1)
    return rng.normal(m[0, 0], np.hypot(s[0, 0], err), (n, len(v)))


def primary(d, rng, n_sim=N_SIM, n_perm=N_PERM, keep_null=False):
    """The five primary tests on one sample."""
    v, err = d['v'], d['err']
    mocks = null_mocks(v, err, n_sim, rng)
    null = dict(AD=ss.anderson_darling(mocks), LRT=lrt(mocks, err),
                dip=np.array([ss.dip(u) for u in rng.uniform(size=(n_sim, len(v)))]))
    obs = dict(AD=ss.anderson_darling(v)[0], LRT=lrt(v, err)[0], dip=ss.dip(v))
    perm = ss.permutations(v, n_perm, rng)
    groups = ss.neighbor_groups(d['x'], d['y'], DS_NEIGHBORS)
    obs['DS'] = ss.ds_delta(v, groups).sum()
    null['DS'] = ss.ds_delta(perm, groups).sum(-1)
    diff = ss.mean_difference(v, d['west'])
    obs['WestMain'], null['WestMain'] = abs(diff), np.abs(ss.mean_difference(perm, d['west']))
    p = {k: ss.p_upper(obs[k], null[k]) for k in ('AD', 'dip', 'LRT', 'DS', 'WestMain')}
    out = dict(n=len(v), n_west=int(d['west'].sum()), stat=obs, p=p, west_minus_main=diff)
    return (out, null, mocks) if keep_null else out


def holm(p):
    names = sorted(p, key=p.get)
    adjusted, running = {}, 0
    for i, k in enumerate(names):
        running = max(running, min(1, (len(names) - i) * p[k]))
        adjusted[k] = running
    return adjusted


def difference_summary(v, mask, perm, rng):
    """Mean and dispersion differences between two subsets, with bootstrap 95% interval."""
    a, b = v[mask], v[~mask]
    boot = (rng.choice(a, (20000, len(a))).mean(1) - rng.choice(b, (20000, len(b))).mean(1))
    ratio = lambda u: np.abs(np.log(u[..., mask].std(-1, ddof=1) / u[..., ~mask].std(-1, ddof=1)))
    return dict(n=[len(a), len(b)], mean=[a.mean(), b.mean()], sd=[a.std(ddof=1), b.std(ddof=1)],
                diff=a.mean() - b.mean(), ci95=np.quantile(boot, [.025, .975]).tolist(),
                p_mean=ss.p_upper(abs(ss.mean_difference(v, mask)),
                                  np.abs(ss.mean_difference(perm, mask))),
                p_dispersion=ss.p_upper(ratio(v), ratio(perm)),
                p_ks=stats.ks_2samp(a, b).pvalue)


def secondary(d, mocks, rng):
    v, err, t = d['v'], d['err'], d['table']
    n = len(v)
    out = {}
    for name, f in (('skewness', stats.skew), ('kurtosis', stats.kurtosis)):
        out[name] = dict(value=float(f(v)), p=ss.p_upper(abs(f(v)), np.abs(f(mocks, axis=1))))
    out['shapiro_p'] = float(stats.shapiro(v).pvalue)
    out['dip_p_gaussian_null'] = ss.p_upper(ss.dip(v), [ss.dip(m) for m in mocks])
    out['LRT_equal_sigma'] = dict(
        value=float(lrt(v, err, True)[0]),
        p=ss.p_upper(lrt(v, err, True)[0], lrt(mocks[:2000], err, True)))
    # Silverman: resample from the smoothed data, using the critical bandwidth
    h = ss.critical_bandwidth(v)
    shrink = 1 / np.sqrt(1 + h**2 / v.var())
    boot = rng.choice(v, (2000, n))
    boot = v.mean() + shrink * (boot - v.mean() + h * rng.normal(size=boot.shape))
    out['silverman'] = dict(h=h, p=float(np.mean([ss.n_modes(b, h) > 1 for b in boot])))
    out['largest_gap'] = dict(value=ss.largest_weighted_gap(v), p=ss.p_upper(
        ss.largest_weighted_gap(v), [ss.largest_weighted_gap(m) for m in mocks]))
    out['mixtures'] = []
    for k, equal in ((1, True), (2, True), (2, False), (3, False)):
        logl, w, m, s = ss.fit_mixture(v, err, k, equal)
        npar = 3 * k - 1 - (k - 1) * equal
        aic = 2 * npar - 2 * logl[0]
        order = np.argsort(m[0])
        out['mixtures'].append(dict(k=k, equal_sigma=equal, logL=logl[0], npar=npar,
                                    AICc=aic + 2 * npar * (npar + 1) / (n - npar - 1),
                                    BIC=npar * np.log(n) - 2 * logl[0], weights=w[0][order].tolist(),
                                    means=m[0][order].tolist(), sigmas=s[0][order].tolist()))

    perm = ss.permutations(v, N_PERM, rng)
    out['DS_by_neighbors'] = {}
    for k in range(4, 13):
        g = ss.neighbor_groups(d['x'], d['y'], k)
        out['DS_by_neighbors'][k] = ss.p_upper(ss.ds_delta(v, g).sum(), ss.ds_delta(perm, g).sum(-1))
    # Most extreme clump of 3-10 galaxies anywhere, judged against the most extreme in reshuffles
    best, best_null, who = 0, np.zeros(N_PERM), None
    for size in range(3, 11):
        g = ss.neighbor_groups(d['x'], d['y'], size - 1)
        scale = np.sqrt(size * (n - 1) / (n - size)) / v.std(ddof=1)
        z = np.abs(v[g].mean(-1) - v.mean()) * scale
        best_null = np.maximum(best_null,
                               (np.abs(perm[:, g].mean(-1) - v.mean()) * scale).max(-1))
        if z.max() > best:
            best, who = z.max(), g[z.argmax()]
    out['clump_scan'] = dict(z=best, p=ss.p_upper(best, best_null), size=len(who),
                             mean=v[who].mean(), ids=[str(i) for i in t['ID'][who]])
    # Planar velocity gradient
    design = np.linalg.pinv(np.c_[np.ones(n), d['x'], d['y']])
    hat = np.c_[np.ones(n), d['x'], d['y']] @ design
    r2 = lambda u: ((u @ hat - v.mean())**2).sum(-1) / ((u - v.mean())**2).sum(-1)
    slope = design @ v
    out['gradient'] = dict(R2=float(r2(v)), p=ss.p_upper(r2(v), r2(perm)),
                           km_s_per_arcmin=60 * float(np.hypot(*slope[1:])))

    out['west_vs_main'] = difference_summary(v, d['west'], perm, rng)
    inner = np.hypot(d['x'], d['y']) < 60
    pi = ss.permutations(v[inner], N_PERM, rng)
    out['west_vs_main_inner_1arcmin'] = difference_summary(v[inner], d['west'][inner], pi, rng)
    ids = {k: set(np.asarray(Table.read(SUBGROUPS / f'MOO_1142_{k}_speczs.fits')['ID']).astype(str))
           for k in ('Main', 'West', 'north', 'east')}
    out['circles'] = {}
    for k, s in ids.items():
        mask = np.isin(t['ID'], list(s))
        out['circles'][k] = dict(n=int(mask.sum()), mean=v[mask].mean(), velocities=v[mask].tolist(),
                                 p_vs_rest_uncorrected=ss.p_upper(abs(ss.mean_difference(v, mask)),
                                                      np.abs(ss.mean_difference(perm, mask))))
    both = np.isin(t['ID'], list(ids['Main'] | ids['West']))
    mask = np.isin(t['ID'][both], list(ids['West'] - ids['Main']))
    out['west_vs_main_circles'] = difference_summary(
        v[both], mask, ss.permutations(v[both], N_PERM, rng), rng)

    kind = np.asarray(t['Type']).astype(str)
    ground = kind != 'NA'
    emission = np.array(['E' in k for k in kind])[ground]
    out['emission_vs_absorption'] = difference_summary(
        v[ground], emission, ss.permutations(v[ground], N_PERM, rng), rng)
    out['JWST_vs_ground'] = difference_summary(v, ~ground, perm, rng)

    bcg = np.asarray(t['BCG']).astype(bool)
    rest = v[~bcg]
    center = ss.biweight_location(rest)
    boot = np.array([ss.biweight_location(b) for b in rng.choice(rest, (5000, len(rest)))])
    offset = v[bcg][0] - center
    sigma = np.hypot(boot.std(), err[bcg][0])
    out['BCG'] = dict(offset=offset, sigma=sigma, z=offset / sigma,
                      p=2 * stats.norm.sf(abs(offset / sigma)), offset_over_dispersion=offset / rest.std(ddof=1),
                      n_below=int((rest < v[bcg][0]).sum()))
    return out


def bin_sweep(v, err, mocks, rng):
    """How often does a histogram look multi-peaked, for the data and for single-Gaussian mocks?

    A histogram counts as multi-peaked if some bin between two higher bins is at least 2 lower
    than both. Ten bin offsets are tried for every bin width.
    """
    def fraction(sample, width):
        hits = 0
        for shift in np.arange(10) / 10 * width:
            h = np.bincount(np.floor((sample - sample.min() + shift) / width).astype(int))
            left, right = np.maximum.accumulate(h), np.maximum.accumulate(h[::-1])[::-1]
            hits += np.any(np.minimum(left, right) - h >= 2)
        return hits / 10
    widths = np.arange(100, 1501, 50)
    data = [fraction(v, w) for w in widths]
    sims = np.array([[fraction(m, w) for w in widths] for m in mocks[:1000]])
    return dict(widths=widths.tolist(), data=data, mock_mean=sims.mean(0).tolist())


def power(d, null, rng):
    """How often each test would find an injected two-population cluster at p < 0.05.

    The total dispersion is held at the observed value, so a larger separation means narrower
    components. Separations whose components would fall below 300 km/s are skipped.
    """
    v, err, n = d['v'], d['err'], len(d['v'])
    total = ss.fit_mixture(v, err, 1)[3][0, 0]
    cut = {k: np.quantile(null[k], .95) for k in ('AD', 'LRT', 'dip')}
    out = dict(total_sigma=total, one_dimensional=[], spatial=[], sample_size=[])
    for f in (.5, .7, .85):
        for sep in range(0, 5001, 500):
            s2 = total**2 - f * (1 - f) * sep**2
            if s2 < 300**2:
                break
            first = rng.uniform(size=(N_POWER, n)) < f
            mock = rng.normal(np.where(first, 0, sep), np.sqrt(s2 + err**2))
            out['one_dimensional'].append(dict(
                fraction=f, separation=sep, component_sigma=np.sqrt(s2),
                AD=np.mean(ss.anderson_darling(mock) > cut['AD']),
                LRT=np.mean(lrt(mock, err) > cut['LRT']),
                dip=np.mean([ss.dip(m) > cut['dip'] for m in mock])))
    # Spatial tests: the West side is shifted relative to the Main side at the real positions.
    # Each mock gets its own set of reshuffles.
    groups = ss.neighbor_groups(d['x'], d['y'], DS_NEIGHBORS)
    west = d['west']
    fw = west.mean()
    for sep in range(0, 3001, 250):
        s2 = total**2 - fw * (1 - fw) * sep**2
        if s2 < 300**2:
            break
        hits = np.zeros(2)
        for _ in range(N_POWER):
            mock = rng.normal(np.where(west, sep, 0), np.sqrt(s2 + err**2))
            perm = ss.permutations(mock, 499, rng)
            hits += [ss.p_upper(ss.ds_delta(mock, groups).sum(), ss.ds_delta(perm, groups).sum(-1)) <= .05,
                     ss.p_upper(abs(ss.mean_difference(mock, west)),
                                np.abs(ss.mean_difference(perm, west))) <= .05]
        out['spatial'].append(dict(separation=sep, DS=hits[0] / N_POWER, WestMain=hits[1] / N_POWER))
    # More redshifts: likelihood-ratio power for larger samples with the same error mix
    for size in (36, 75, 150, 300):
        e = rng.choice(err, size)
        crit = np.quantile(lrt(rng.normal(0, np.hypot(total, e), (600, size)), e), .95)
        for f, sep in ((.5, 2000), (.7, 2000), (.5, 2500), (.7, 2500)):
            s2 = total**2 - f * (1 - f) * sep**2
            mock = rng.normal(np.where(rng.uniform(size=(N_POWER, size)) < f, 0, sep), np.sqrt(s2 + e**2))
            out['sample_size'].append(dict(n=size, fraction=f, separation=sep,
                                           LRT=np.mean(lrt(mock, e) > crit)))
    return out


def calibration(d, null, rng):
    """False-positive rates on single Gaussians whose dispersion differs from the assumed one."""
    out = []
    for s in (1000, 1400, 1800):
        mock = rng.normal(0, np.hypot(s, d['err']), (2000, len(d['v'])))
        out.append(dict(sigma=s, AD=np.mean(ss.anderson_darling(mock) > np.quantile(null['AD'], .95)),
                        LRT=np.mean(lrt(mock, d['err']) > np.quantile(null['LRT'], .95)),
                        dip=np.mean([ss.dip(m) > np.quantile(null['dip'], .95) for m in mock])))
    return out


def alternates(d, null, rng):
    """Repeat the primary tests on other reasonable versions of the sample."""
    n_sim, n_perm = 2000, 5000
    run = lambda s: primary(s, rng, n_sim, n_perm)
    ids = d['table']['ID']
    out = {'without close pair': run(subset(d, ids != CLOSE_PAIR_ID))}
    out['all qualities (51)'] = run(load('all', 1.1937))
    ra, dec, z, dz = REMOVED_DUPLICATE
    out['duplicate put back (37)'] = run(add_xy(dict(
        v=np.append(d['v'], C * (z - Z_REF) / (1 + Z_REF)), err=np.append(d['err'], C * dz / (1 + Z_REF)),
        ra=np.append(d['ra'], ra), dec=np.append(d['dec'], dec))))
    old = add_xy({k: d[k] for k in ('ra', 'dec')})
    old['v'] = -np.asarray(d['table']['delta_v_literal_rel_biweight'], float)
    old['err'] = d['err'] * old['v'].std() / d['v'].std()
    out['old velocity formula'] = run(old)
    # The null distributions barely depend on which galaxy is dropped or on the jitter, so each of
    # these two checks shares one set of null distributions.
    def quick(s, null):
        v, n = s['v'], len(s['v'])
        obs = dict(AD=ss.anderson_darling(v)[0], dip=ss.dip(v), LRT=lrt(v, s['err'])[0])
        perm = ss.permutations(v, n_perm, rng)
        groups = ss.neighbor_groups(s['x'], s['y'], DS_NEIGHBORS)
        p = {k: ss.p_upper(obs[k], null[k]) for k in obs}
        p['DS'] = ss.p_upper(ss.ds_delta(v, groups).sum(), ss.ds_delta(perm, groups).sum(-1))
        p['WestMain'] = ss.p_upper(abs(ss.mean_difference(v, s['west'])),
                                   np.abs(ss.mean_difference(perm, s['west'])))
        return p
    out['redshift jitter'] = [quick(dict(d, v=d['v'] + rng.normal(0, d['err'])), null)
                              for _ in range(50)]
    n = len(ids)
    kept = np.argsort(rng.uniform(size=(n_sim, n)), axis=1)[:, 1:]
    mock, e = np.take_along_axis(null_mocks(d['v'], d['err'], n_sim, rng), kept, 1), d['err'][kept]
    null35 = dict(AD=ss.anderson_darling(mock), LRT=lrt(mock, e),
                  dip=np.array([ss.dip(u) for u in rng.uniform(size=(n_sim, n - 1))]))
    out['leave one out'] = [dict(id=str(ids[i]), **quick(subset(d, np.arange(n) != i), null35))
                            for i in range(n)]
    return out


if __name__ == '__main__':
    POOL = Pool(N_CORES)
    # Independent random streams, so changing one section does not alter the others
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(6)]
    data = load()
    result, null, mocks = primary(data, streams[0], keep_null=True)
    result['p_holm'] = holm(result['p'])
    print('primary', json.dumps(result, indent=1, default=float), flush=True)
    results = dict(primary=result)
    results['secondary'] = secondary(data, mocks, streams[1])
    print('secondary', json.dumps(results['secondary'], indent=1, default=float), flush=True)
    results['bins'] = bin_sweep(data['v'], data['err'], mocks, streams[2])
    results['calibration'] = calibration(data, null, streams[3])
    print('calibration', results['calibration'])
    results['alternates'] = alternates(data, null, streams[4])
    results['power'] = power(data, null, streams[5])
    (HERE / 'results.json').write_text(json.dumps(results, indent=1, default=float))
    POOL.close()
    print('Wrote results.json')
