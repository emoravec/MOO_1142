"""Show how far the BCG velocity is from the other members and from the Main and West subclusters.

Groups never include the BCG itself:
  All others: the other good quality members
  Main, West: members in the 25" and 27" X-ray circles. A member in both goes to the nearer center.
The circles and the assignment rule come from ../subgroups/velocity_subclusters_spatial.py.

Question for each group: could the BCG be at rest at the group's true center? The p-values and 95%
ranges come from simulated Gaussian groups of the same size, analysed like the real one, with the
BCG redshift error included. The scatter is measured from each group, so small groups get suitably
wide ranges (for the mean this is equivalent to a t-test).

Writes beside this script:
  MOO_1142_BCG_velocity_offset.pdf    every velocity, group centers, and BCG offsets
  MOO_1142_BCG_velocity_radius.pdf    velocity against distance from the BCG
and prints Markdown tables of the results and checks.

Usage: python bcg_velocity_offset.py
"""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
from astropy import constants as const
from astropy.stats import biweight_location
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'subgroups'))
import velocity_subclusters_spatial as spatial  # noqa: E402

OFFSET_PATH = HERE / 'MOO_1142_BCG_velocity_offset.pdf'
RADIUS_PATH = HERE / 'MOO_1142_BCG_velocity_radius.pdf'
VELOCITY_COLUMN = 'delta_v_pec_nonrel_biweight'
COLORS = {'All others': 'gray', 'Main': 'magenta', 'West': 'limegreen'}
BCG_COLOR = 'tab:red'
CENTERS = {'mean': np.mean, 'median': np.median, 'biweight': biweight_location}
MARKERS = {'mean': ('D', 'white'), 'median': ('s', 'black'), 'biweight': ('o', 'gray')}
N_SIM = 100000
SEED = 1142


def compare(bcg, bcg_error, v, kind, rng, sigma=None):
    """BCG minus group center: value, 95% range, and p for the BCG being at rest there.

    With sigma=None the scatter is the group's own standard deviation. Passing sigma (km/s) treats
    the true scatter as known instead.
    """
    center = CENTERS[kind]
    scatter = v.std(ddof=1) if sigma is None else sigma
    offset = bcg - center(v)
    groups = rng.normal(size=(N_SIM, len(v)))
    noise = rng.normal(0, bcg_error / scatter, N_SIM)
    simulated = noise - center(groups, axis=1)
    if sigma is None:
        # The scatter of a small group is itself uncertain; this widens the ranges to allow for it
        simulated = simulated / groups.std(axis=1, ddof=1)
    half_width = np.quantile(np.abs(simulated), .95) * scatter
    p = (1 + np.sum(np.abs(simulated) >= abs(offset) / scatter)) / (1 + N_SIM)
    return dict(offset=offset, low=offset - half_width, high=offset + half_width, p=p)


def bootstrap_range(bcg, bcg_error, v, kind, rng):
    """95% range without assuming a Gaussian; only meaningful for the larger groups."""
    centers = CENTERS[kind](rng.choice(v, (N_SIM, len(v))), axis=1)
    return np.quantile(bcg + rng.normal(0, bcg_error, N_SIM) - centers, [.025, .975])


def plot_offsets(bcg, bcg_error, groups, results):
    """Every galaxy as a dot with the BCG line across all groups, and the BCG offsets."""
    fig, (ax, ax_diff) = plt.subplots(
        1, 2, figsize=(14, 6), width_ratios=[2, 1.15], layout='constrained')
    for a, x in ((ax, bcg), (ax_diff, 0)):
        a.axvline(x, color=BCG_COLOR, lw=2, zorder=1)
    ax.axvspan(bcg - bcg_error, bcg + bcg_error, color=BCG_COLOR, alpha=0.15, lw=0, zorder=0)
    for y, (name, v) in enumerate(groups.items()):
        v = np.sort(v)
        # Step close neighbors up and down so that they do not hide each other
        offset = np.array([-0.2, 0.21, -0.1])[np.arange(len(v)) % 3]
        ax.scatter(v, y + offset, s=70, color=COLORS[name], edgecolor='black', lw=0.6, alpha=0.8, zorder=3.5)
        ax.plot([np.median(v)] * 2, [y - 0.3, y + 0.3], color='black', lw=3.5, zorder=3)
        ax.plot(np.mean(v), y, 'D', color='white', mec='black', mew=2, ms=11, zorder=4)
        kinds = list(results[name])
        for shift, kind in zip(np.linspace(-0.27, 0.27, len(kinds)), kinds):
            r = results[name][kind]
            marker, face = MARKERS[kind]
            ax_diff.errorbar(r['offset'], y + shift, fmt=marker, color='black', mfc=face, ms=9, mew=1.6,
                             capsize=4, xerr=[[r['offset'] - r['low']], [r['high'] - r['offset']]])
            ax_diff.annotate(f'{kind}: {r["offset"]:+.0f}, p = {r["p"]:.2g}', (r['offset'], y + shift),
                             (0, 8), textcoords='offset points', ha='center', fontsize=10)
    ax.plot(bcg, -0.62, '*', color=BCG_COLOR, mec='black', ms=22, zorder=5, clip_on=False)
    ax.annotate(f'BCG ({bcg:.0f} km/s)', (bcg, -0.62), (-16, 0), textcoords='offset points', ha='right',
                va='center')
    ax.set_yticks(range(len(groups)), [f'{name} ({len(v)})' for name, v in groups.items()])
    ax_diff.set_yticks([])
    for a in (ax, ax_diff):
        a.set_ylim(len(groups) - 0.5, -0.8)
        a.spines[['top', 'right']].set_visible(False)
    ax.set_xlim(-3600, 3600)
    ax.set_xlabel(r'$\Delta v_{\rm biweight}$ (km/s)')
    ax_diff.set_xlabel('BCG minus group center (km/s)')
    ax.set_title('Member velocities (groups exclude the BCG)')
    ax_diff.set_title('BCG offset, with 95 percent ranges')
    ax.legend(handles=[
        Line2D([], [], marker='D', color='white', mec='black', mew=2, ms=9, ls='none', label='Mean'),
        Line2D([], [], color='black', lw=3.5, label='Median')], loc='upper right', ncols=2)
    fig.savefig(OFFSET_PATH, dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_radius(bcg, velocities, errors, distance, is_bcg, masks):
    """Velocity against distance from the BCG, with the center of the other members marked."""
    fig, ax = plt.subplots(figsize=(8.5, 5.5), layout='constrained')
    others = velocities[~is_bcg]
    ax.axhline(bcg, color=BCG_COLOR, lw=2, zorder=1)
    ax.axhline(np.mean(others), color='black', lw=1.8, ls='--', zorder=1)
    ax.axhline(np.median(others), color='black', lw=1.8, ls=':', zorder=1)
    in_circle = masks['Main'] | masks['West']
    for label, mask, color in (('Main circle', masks['Main'], COLORS['Main']),
                               ('West circle', masks['West'], COLORS['West']),
                               ('Other members', ~in_circle & ~is_bcg, 'lightgray')):
        ax.errorbar(distance[mask], velocities[mask], errors[mask], fmt='o', color=color, mec='black',
                    mew=0.6, ms=8, ecolor='gray', elinewidth=1, label=f'{label} ({mask.sum()})', zorder=3)
    ax.plot(0, bcg, '*', color=BCG_COLOR, mec='black', ms=22, zorder=5, clip_on=False, ls='none', label='BCG')
    ax.set_xlim(-7, 215)
    for y, text, va in ((bcg, f'BCG: {bcg:.0f}', 'top'), (np.mean(others), f'Mean: {np.mean(others):+.0f}', 'top'),
                        (np.median(others), f'Median: {np.median(others):+.0f}', 'bottom')):
        ax.annotate(text, (150, y), (0, 3 if va == 'bottom' else -3), textcoords='offset points', va=va)
    ax.set_xlabel('Projected distance from the BCG (arcsec)')
    ax.set_ylabel(r'$\Delta v_{\rm biweight}$ (km/s)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='upper right')
    fig.savefig(RADIUS_PATH, dpi=300, bbox_inches='tight')
    plt.close(fig)


def main():
    specz, coords = spatial.read_members()
    velocities = np.asarray(specz[VELOCITY_COLUMN], dtype=float)
    z_error = (np.asarray(specz['Spec-z_err_hi']) + np.asarray(specz['Spec-z_err_lo'])) / 2
    errors = const.c.to('km/s').value * z_error / (1 + specz.meta['Z_BIWT'])
    is_bcg = np.asarray(specz['BCG']).astype(bool)
    bcg, bcg_error = velocities[is_bcg][0], errors[is_bcg][0]
    circles = spatial.read_circles()
    assigned = spatial.assign_to_circles(coords, circles)
    masks = {name: (assigned == i) & ~is_bcg for i, (name, _, _) in enumerate(circles[:2])}
    groups = {'All others': velocities[~is_bcg], **{name: velocities[m] for name, m in masks.items()}}
    rng = np.random.default_rng(SEED)

    results = {name: {kind: compare(bcg, bcg_error, v, kind, rng)
                      for kind in (('mean', 'median', 'biweight') if name == 'All others' else ('mean', 'median'))}
               for name, v in groups.items()}
    # Holm correction over the four Main and West tests
    order = sorted(((g, k) for g in ('Main', 'West') for k in ('mean', 'median')),
                   key=lambda key: results[key[0]][key[1]]['p'])
    running = 0
    for i, (g, k) in enumerate(order):
        running = max(running, min(1, (4 - i) * results[g][k]['p']))
        results[g][k]['holm'] = running

    print(f'BCG {specz["ID"][is_bcg][0]}: {bcg:.0f} +/- {bcg_error:.0f} km/s\n')
    print('| Group (without the BCG) | N | Statistic | Group value | BCG minus group | 95% range | p | Corrected p |')
    print('|---|---|---|---|---|---|---|---|')
    for name, v in groups.items():
        for kind, r in results[name].items():
            holm = f'{r["holm"]:.2g}' if 'holm' in r else '-'
            print(f'| {name} | {len(v)} | {kind} | {CENTERS[kind](v):+.0f} | {r["offset"]:+.0f} | '
                  f'{r["low"]:+.0f} to {r["high"]:+.0f} | {r["p"]:.2g} | {holm} |')

    # Checks: other Main definitions, and the full sample's scatter in place of each group's own
    centers = {name: center for name, center, _ in circles}
    to_main = coords.separation(centers['Main']).arcsec
    to_west = coords.separation(centers['West']).arcsec
    full_sigma = groups['All others'].std(ddof=1)
    checks = [
        ('Main circle, as above', masks['Main']),
        ('Main circle, plus the galaxy also in the West circle', (to_main <= 25) & ~is_bcg),
        ("Nearer Main than West, within 1' of Main", (to_main < to_west) & (to_main < 60) & ~is_bcg),
        ('Nearer Main than West, all members', (to_main <= to_west) & ~is_bcg),
        ('West circle, as above', masks['West']),
        ('Everything within the two circles', masks['Main'] | masks['West']),
        ('All others', ~is_bcg),
    ]
    print(f'\nScatter of all other members: {full_sigma:.0f} km/s\n')
    print('| Group | N | Scatter | BCG minus mean | p (own scatter) | p (full-sample scatter) | '
          'BCG minus median | p (own scatter) | p (full-sample scatter) |')
    print('|---|---|---|---|---|---|---|---|---|')
    for name, mask in checks:
        v = velocities[mask]
        cells = []
        for kind in ('mean', 'median'):
            own = compare(bcg, bcg_error, v, kind, rng)
            full = compare(bcg, bcg_error, v, kind, rng, sigma=full_sigma)
            cells += [f'{own["offset"]:+.0f}', f'{own["p"]:.2g}', f'{full["p"]:.2g}']
        print(f'| {name} | {len(v)} | {v.std(ddof=1):.0f} | ' + ' | '.join(cells) + ' |')
    print('\nBootstrap 95% ranges:')
    for name in ('All others', 'West'):
        for kind in results[name]:
            low, high = bootstrap_range(bcg, bcg_error, groups[name], kind, rng)
            print(f'  {name}, {kind}: {low:+.0f} to {high:+.0f}')
    others = groups['All others']
    print(f'\nOther members with velocities below the BCG: {np.sum(others < bcg)} of {len(others)}')
    print(f'Offset from the mean / scatter: {(bcg - others.mean()) / full_sigma:.2f}')

    plot_offsets(bcg, bcg_error, groups, results)
    plot_radius(bcg, velocities, errors, coords.separation(coords[is_bcg][0]).arcsec, is_bcg, masks)
    print(f'\nSaved {OFFSET_PATH.name} and {RADIUS_PATH.name} to {HERE}')


if __name__ == '__main__':
    main()
