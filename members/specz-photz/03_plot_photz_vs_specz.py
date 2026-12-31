"""
Plot photo-z (y axis) vs. spec-z (x axis) for the sources in the matched spec-z/photometry
catalog made by 02_do_specz_photz_cross_match.py, with the 1:1 line as a red dashed line.

Marker shape and color = spectral type, as in plots/photz_specz/spectral_type:
    A -> red circle, E -> blue square, A+E -> purple diamond, star -> black star,
    no type ('NA' or '-', mostly JWST) -> green triangle
Marker fill = spec-z quality:
    filled -> good (Q = 2, 3, or A/B for JWST), open -> poor (Q = 1)
    The one SDSS source has no Q value. It is drawn as good, since the goodQ spec-z catalog
    also keeps everything except Q = 1.

Run with the MOO_1142 conda environment:
/Users/emoravec/opt/anaconda3/envs/MOO_1142/bin/python 03_plot_photz_vs_specz.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
# -------------------------------------------------------------------------------------------- #
out_dir = Path(__file__).resolve().parent
catalog_path = out_dir / '2026-12-31.MOO_1142+1527.specz.photz.fits'
pdf_path = out_dir / 'photz_vs_specz.pdf'

# legend label -> (Type values, marker, size, color)
TYPE_STYLES = {
    'A': (('A',), 'o', 55, 'red'),
    'E': (('E',), 's', 50, 'blue'),
    'A+E': (('A+E',), 'D', 45, 'purple'),
    'Star': (('star',), '*', 110, 'black'),
    'No type': (('NA', '-'), '^', 60, 'green'),
}
FILL_OPACITY = 0.5  # good quality markers; poor quality ones are open
LINEWIDTH = 1.2
AXIS_RANGE = (-0.05, 2.2)
# -------------------------------------------------------------------------------------------- #
cat = Table.read(catalog_path)
specz = np.asarray(cat['Spec-z'], dtype=float)
photz = np.asarray(cat['PHOTZ'], dtype=float)
types = np.array([str(t).strip() for t in cat['Type']])
poor = np.array([str(q).strip() in ('1', '1.0') for q in cat['Q']])

# Stop rather than silently leave out a source
unknown = set(types) - {t for values, *_ in TYPE_STYLES.values() for t in values}
if unknown:
    raise ValueError(f'No marker style in TYPE_STYLES for Type(s): {sorted(unknown)}')
if not np.all((np.r_[specz, photz] >= AXIS_RANGE[0]) & (np.r_[specz, photz] <= AXIS_RANGE[1])):
    raise ValueError('Some sources fall outside AXIS_RANGE')

fig, ax = plt.subplots(figsize=(6.5, 6.5))
ax.plot(AXIS_RANGE, AXIS_RANGE, color='red', ls='--', lw=1.3, zorder=1)

type_handles = []
for label, (values, marker, size, color) in TYPE_STYLES.items():
    is_type = np.isin(types, values)
    # Open markers are drawn last so the filled ones do not cover them
    for sel, facecolor, zorder in [(is_type & ~poor, to_rgba(color, FILL_OPACITY), 2),
                                   (is_type & poor, 'none', 3)]:
        ax.scatter(specz[sel], photz[sel], marker=marker, s=size, facecolor=facecolor,
                   edgecolor=color, linewidth=LINEWIDTH, zorder=zorder)
    print(f'{label}: {(is_type & ~poor).sum()} good, {(is_type & poor).sum()} poor')
    type_handles.append(Line2D([], [], marker=marker, ls='none', markersize=np.sqrt(size),
                               markerfacecolor=to_rgba(color, FILL_OPACITY), markeredgecolor=color,
                               markeredgewidth=LINEWIDTH, label=f'{label} ({is_type.sum()})'))
print(f'Total: {len(cat)} ({(~poor).sum()} good, {poor.sum()} poor)')

quality_handles = [
    Line2D([], [], marker='o', ls='none', markersize=7.5, markeredgecolor='black',
           markeredgewidth=LINEWIDTH, markerfacecolor=face, label=label)
    for face, label in [(to_rgba('black', FILL_OPACITY), f'Good: Q = 2, 3, A/B ({(~poor).sum()})'),
                        ('none', f'Poor: Q = 1 ({poor.sum()})')]
]
quality_handles.append(Line2D([], [], color='red', ls='--', lw=1.3, label='1:1'))
type_legend = ax.legend(handles=type_handles, title='Spectral type', loc='upper left')
ax.add_artist(type_legend)
ax.legend(handles=quality_handles, title='Spec-z quality', loc='lower right')

ax.set_xlabel('Spec-z')
ax.set_ylabel('Photo-z')
ax.set_xlim(AXIS_RANGE)
ax.set_ylim(AXIS_RANGE)
ax.set_aspect('equal')
for axis in (ax.xaxis, ax.yaxis):
    axis.set_major_locator(MultipleLocator(0.5))
    axis.set_minor_locator(MultipleLocator(0.1))

fig.tight_layout()
fig.savefig(pdf_path)
print(f'Saved {pdf_path}')
