"""Draw the report figures from results.json and core_gap.json.

Usage: python make_figures.py      (after run_substructure_tests.py and core_velocity_gap.py)
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

import run_substructure_tests as run
import substructure_stats as ss

BLUE, ORANGE, GREEN = '#257de0', '#f47230', '#00b894'
INK, MUTED = '#222222', '#777777'
FIG = run.HERE / 'figures'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTED, 'legend.frameon': False, 'savefig.dpi': 180,
                     'savefig.bbox': 'tight', 'axes.titlesize': 10.5, 'axes.titlelocation': 'left'})
r = json.loads((run.HERE / 'results.json').read_text())
core = json.loads((run.HERE / 'core_gap.json').read_text())
d = run.load()
v, err = d['v'], d['err']
mean = r['secondary']['mixtures'][0]['means'][0]
sigma = r['secondary']['mixtures'][0]['sigmas'][0]

# 1. All 36 velocities without bins, beside the same data in different bins
fig = plt.figure(figsize=(10, 4.6), layout='constrained')
grid = fig.add_gridspec(2, 3, width_ratios=[1.5, 1, 1])
ax = fig.add_subplot(grid[:, 0])
x = np.linspace(-5000, 5000, 400)
ax.step(np.r_[-5000, np.sort(v), 5000], np.r_[0, np.arange(1, 37), 36] / 36, where='post', color=BLUE, lw=2,
        label='36 members')
ax.plot(x, np.mean([stats.norm.cdf(x, mean, np.hypot(sigma, e)) for e in err], 0), color=INK, lw=1.5,
        ls='--', label='Best single Gaussian')
ax.set(xlabel='Velocity offset (km/s)', ylabel='Fraction of members below this velocity',
       title='No bins: one Gaussian fits well')
ax.legend(loc='upper left')
for k, (width, shift) in enumerate(((400, 0), (400, 200), (600, 0), (600, 300))):
    a = fig.add_subplot(grid[k // 2, 1 + k % 2])
    a.hist(v, np.arange(-4800 + shift, 4801, width), color=BLUE, edgecolor='white', lw=1.5)
    a.set_title(f'{width} km/s bins' + (f', shifted by {shift}' if shift else ''))
    a.set(xlim=(-4200, 4200), xticks=[-3000, 0, 3000], ylim=(0, 10))
fig.savefig(FIG / 'velocity_distribution.png')

# 2. Bin sweep
b = r['bins']
fig, ax = plt.subplots(figsize=(6.4, 3.8), layout='constrained')
ax.plot(b['widths'], b['data'], color=BLUE, lw=2, label='MOO J1142+1527 members')
ax.plot(b['widths'], b['mock_mean'], color=INK, lw=1.5, ls='--', label='Simulated single-Gaussian clusters')
ax.set(xlabel='Bin width (km/s)', ylabel='Fraction of histograms that\nlook multi-peaked', ylim=(0, 1.05),
       title='The peaks come and go just as they do for one population')
ax.legend()
fig.savefig(FIG / 'bin_width_sweep.png')

# 3. Power
p = r['power']
fig, axes = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True, layout='constrained')
for f, color, marker, label in ((.5, BLUE, 'o', '50 : 50'), (.7, GREEN, 's', '70 : 30'), (.85, ORANGE, '^', '85 : 15')):
    rows = [q for q in p['one_dimensional'] if q['fraction'] == f]
    axes[0].plot([q['separation'] for q in rows], [q['LRT'] for q in rows], color=color, lw=2,
                 marker=marker, label=label)
axes[0].legend(title='Split of galaxies')
axes[0].set(xlabel='Velocity separation of the two groups (km/s)', ylabel='Chance of detection ($p<0.05$)',
            title='Velocities only (two-Gaussian fit)', xlim=(0, 3700), ylim=(0, 1.05))
for key, color, marker, label in (('WestMain', BLUE, 'o', 'West vs Main mean'), ('DS', GREEN, 's', 'Dressler-Shectman')):
    axes[1].plot([q['separation'] for q in p['spatial']], [q[key] for q in p['spatial']], color=color,
                 lw=2, marker=marker, label=label)
axes[1].legend(loc='lower right')
axes[1].set(xlabel='West minus Main velocity (km/s)', title='Velocities plus positions', xlim=(0, 3100))
for a in axes:
    a.axhline(.8, color=MUTED, lw=.8, ls=':')
fig.savefig(FIG / 'power.png')

# 4. Velocity against distance from the Main X-ray clump
fig, ax = plt.subplots(figsize=(7.2, 4.4), layout='constrained')
full = run.load('all', 1.1937)
q1 = ~np.isin(full['table']['ID'], d['table']['ID'])
vq = run.C * (np.asarray(full['table']['Spec-z']) - run.Z_REF) / (1 + run.Z_REF)
ax.axhspan(-902, 451, color='#eeeeee', zorder=0)
ax.axvline(core['Main X-ray']['radius_arcsec'], color=MUTED, lw=1, ls=':')
ax.errorbar(np.hypot(d['x'], d['y']), v, err, fmt='o', color=BLUE, ms=6, lw=1, mec='white', label='Good quality (36)')
ax.plot(np.hypot(full['x'], full['y'])[q1], vq[q1], 'D', mfc='none', color=ORANGE, ms=6, label='Q = 1, not used in main tests')
bcg = np.asarray(d['table']['BCG']).astype(bool)
ax.annotate('BCG', (np.hypot(d['x'], d['y'])[bcg][0], v[bcg][0]), (5, -13), textcoords='offset points', color=INK)
ax.set(xlabel='Distance from the Main X-ray clump (arcsec)', ylabel='Velocity offset (km/s)', xlim=(-4, 225), ylim=(-3500, 6300),
       title='Few central members have mid-range velocities (shaded)')
ax.legend(loc='upper right')
fig.savefig(FIG / 'core_gap.png')
far = np.hypot(full['x'], full['y'])[q1] > 225
print('Q=1 members beyond the plotted range:', far.sum())
