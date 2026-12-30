"""Post-hoc check: do the central galaxies split into two velocity groups?

This was added AFTER seeing that members in the West X-ray circle avoid about -900 to +450 km/s, so
it is exploratory. To pay for choosing the radius, the most bimodal-looking set of innermost n
galaxies (n = 10-30) is compared with the most bimodal-looking set in each reshuffle of the
velocities among the galaxy positions.

Usage: python core_velocity_gap.py       (about a minute; writes core_gap.json)
"""
import json
from multiprocessing import Pool

import numpy as np

import run_substructure_tests as run
import substructure_stats as ss

SIZES = range(10, 31)
N_PERM = 3000
COS = np.cos(np.radians(run.MAIN[1]))
CENTERS = {'galaxy density center': (175.68728, 15.45493), 'West X-ray': run.WEST, 'Main X-ray': run.MAIN}


def scan(args):
    """Dip of the innermost n galaxies, divided by its typical size for that n (about n^-0.5)."""
    v, orders = args
    return [[ss.dip(v[o[:n]]) * np.sqrt(n) for n in SIZES] for o in orders]


def orders_for(d):
    radii = [np.hypot((d['ra'] - a) * COS, d['dec'] - b) * 3600 for a, b in CENTERS.values()]
    return radii, [np.argsort(r, kind='stable') for r in radii]


def corrected_p(d, pool, rng, n_perm):
    """p-value corrected for the choice of both radius and center."""
    _, orders = orders_for(d)
    null = pool.map(scan, [(p, orders) for p in ss.permutations(d['v'], n_perm, rng)], chunksize=50)
    return ss.p_upper(np.max(scan((d['v'], orders))), np.max(null, axis=(1, 2)))


if __name__ == '__main__':
    d = run.load()
    n_all = len(d['v'])
    rng = np.random.default_rng(run.SEED + 1)
    radii, orders = orders_for(d)
    data = np.array(scan((d['v'], orders)))
    out = {}
    with Pool(run.N_CORES) as pool:
        null = np.array(pool.map(scan, [(p, orders) for p in ss.permutations(d['v'], N_PERM, rng)],
                                 chunksize=50))
        for i, name in enumerate(CENTERS):
            best = data[i].argmax()
            out[name] = dict(best_n=SIZES[best], radius_arcsec=radii[i][orders[i]][SIZES[best] - 1],
                             p_at_best_n=ss.p_upper(data[i, best], null[:, i, best]),
                             p_corrected_for_radius=ss.p_upper(data[i].max(), null[:, i].max(-1)),
                             velocities=np.sort(d['v'][orders[i][:SIZES[best]]]).tolist())
        out['p_corrected_for_radius_and_center'] = ss.p_upper(data.max(), null.max((1, 2)))

        # Is the 23-galaxy Main core multimodal on its own? (No correction for picking the radius.)
        core = out['Main X-ray']
        inside = radii[2] <= core['radius_arcsec'] + 1e-6
        v, err = d['v'][inside], d['err'][inside]
        gauss = run.null_mocks(v, err, 3000, rng)
        core['dip_p_uniform_null'] = ss.p_upper(ss.dip(v), [ss.dip(u) for u in rng.uniform(size=gauss.shape)])
        core['dip_p_gaussian_null'] = ss.p_upper(ss.dip(v), [ss.dip(g) for g in gauss])
        core['LRT_p'] = ss.p_upper(ss.mixture_lrt(v, err)[0], ss.mixture_lrt(gauss[:1000], err, pool=pool))
        _, w, m, s = ss.fit_mixture(v, err, 2)
        core['mixture'] = dict(weights=w[0].tolist(), means=m[0].tolist(), sigmas=s[0].tolist())

        # Attempts to break it. Lower-quality (Q=1) members were not used to find the gap.
        full = run.load('all', 1.1937)
        good = np.isin(full['table']['ID'], d['table']['ID'])
        v_full = run.C * (np.asarray(full['table']['Spec-z']) - run.Z_REF) / (1 + run.Z_REF)
        r_full = np.hypot(full['x'], full['y'])
        q1 = ~good & (r_full <= core['radius_arcsec'] + 1e-6)
        out['Q1_core_velocities'] = np.sort(np.rint(v_full[q1])).tolist()
        checks = dict(all_qualities=corrected_p(dict(full, v=v_full), pool, rng, 1000))
        keep = d['table']['ID'] != run.CLOSE_PAIR_ID
        checks['without_close_pair'] = corrected_p(run.subset(d, keep), pool, rng, 1000)
        checks['redshift_jitter'] = [corrected_p(dict(d, v=d['v'] + rng.normal(0, d['err'])), pool, rng, 300)
                                     for _ in range(20)]
        checks['leave_one_out'] = [corrected_p(run.subset(d, np.arange(n_all) != i), pool, rng, 300)
                                   for i in range(n_all)]
        out['robustness'] = checks
    print(json.dumps(out, indent=1, default=float))
    (run.HERE / 'core_gap.json').write_text(json.dumps(out, indent=1, default=float))
