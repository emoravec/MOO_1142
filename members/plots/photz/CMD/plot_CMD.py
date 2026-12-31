"""
Color-magnitude diagrams (CMDs) from the MC1 photz catalog. All magnitudes are AB.

Each CMD in CMDS is made twice, as magnitude (y, brighter upward) vs color (x):
  1. all      : every photz source, as equal-size black points
  2. IntPz0p2 : sources with INT_PZ >= 0.2, sized linearly by INT_PZ, with the marker shape
                giving the SED class (Ell., Spiral, Spi4, M82; same groups as plot_photz_all.py)
                  0.2 <= INT_PZ < 0.3 : open black markers
                  0.3 <= INT_PZ < 0.5 : filled black markers
                  INT_PZ >= 0.5       : filled black markers outlined in green
The gray cross in the upper right of each plot is the median 1-sigma error of the plotted sources.

Usage: python plot_CMD.py   (makes every plot)
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from astropy.table import Table

plt.rc('font', **{'family': 'serif', 'size': 12})
# -------------------------------------------------------------------------------------------- #
BASE = Path('/Users/emoravec/Documents/Research/MOO_1142')
CATALOG_PATH = BASE / 'members/photz/MC1_cat/catalogs/MOO_1142+1527_photometry_mags.fits'
OUTPUT_DIR = BASE / 'members/plots/photz/CMD'

# (magnitude on y, color on x as (blue band, red band)); names are the mag_X catalog columns
CMDS = (
    ('ch2', ('ch1', 'ch2')),
    ('z', ('z', 'ch1')),
    ('z', ('ch1', 'ch2')),
)
BAND_LABELS = {'g': 'g', 'r': 'r', 'z': 'z', 'ch1': '[3.6]', 'ch2': '[4.5]'}

# (legend label, matplotlib marker, SED values), as in plot_photz_all.py
SED_GROUPS = (
    ('Ell.', 'o', (0, 1, 2)),
    ('Spiral', 'd', (3, 4, 5, 6, 7)),
    ('Spi4', 's', (8,)),
    ('M82', 'v', (9,)),
)

INT_PZ_MIN, INT_PZ_FILLED, INT_PZ_HIGH = 0.2, 0.3, 0.5
SIZE_ALL = 25
SIZE_MIN, SIZE_MAX = 20, 140  # marker sizes at INT_PZ_MIN and at the largest INT_PZ
HIGH_COLOR = 'limegreen'
FIGSIZE = (8, 6.5)
LABEL_SIZE = 16  # axis labels
# -------------------------------------------------------------------------------------------- #
def column(catalog, name):
    """Catalog column as a plain float array (masked values become NaN)."""
    return np.asarray(np.ma.filled(catalog[name], np.nan), dtype=float)


def scale_sizes(int_pz, int_pz_max):
    """Marker sizes scaled linearly from SIZE_MIN (INT_PZ_MIN) to SIZE_MAX (int_pz_max)."""
    return SIZE_MIN + (SIZE_MAX - SIZE_MIN) * (int_pz - INT_PZ_MIN) / (int_pz_max - INT_PZ_MIN)


def marker_groups(int_pz):
    """(legend label, selection, facecolor, edgecolor, linewidth) for each INT_PZ range."""
    return (
        (rf'{INT_PZ_MIN} $\leq$ IntPz $<$ {INT_PZ_FILLED}',
         (int_pz >= INT_PZ_MIN) & (int_pz < INT_PZ_FILLED), 'none', 'black', 1.0),
        (rf'{INT_PZ_FILLED} $\leq$ IntPz $<$ {INT_PZ_HIGH}',
         (int_pz >= INT_PZ_FILLED) & (int_pz < INT_PZ_HIGH), 'black', 'black', 1.0),
        (rf'IntPz $\geq$ {INT_PZ_HIGH}',
         int_pz >= INT_PZ_HIGH, 'black', HIGH_COLOR, 1.8),
    )


def plot_cmd(catalog, mag_band, color_bands, by_int_pz):
    """Make and save one CMD, for all sources or for INT_PZ >= INT_PZ_MIN sized by INT_PZ."""
    blue, red = color_bands
    mag = column(catalog, f'mag_{mag_band}')
    color = column(catalog, f'mag_{blue}') - column(catalog, f'mag_{red}')
    mag_err = column(catalog, f'mag_{mag_band}_err')
    color_err = np.hypot(column(catalog, f'mag_{blue}_err'), column(catalog, f'mag_{red}_err'))
    int_pz = column(catalog, 'INT_PZ')
    sed = column(catalog, 'SED')

    plotted = np.isfinite(mag) & np.isfinite(color)
    if by_int_pz:
        plotted &= int_pz >= INT_PZ_MIN

    fig, ax = plt.subplots(figsize=FIGSIZE)
    if by_int_pz:
        int_pz_max = int_pz[plotted].max()
        handles = []
        for label, in_group, face, edge, width in marker_groups(int_pz):
            use = plotted & in_group
            for _, marker, sed_values in SED_GROUPS:
                shape = use & np.isin(sed, sed_values)
                ax.scatter(color[shape], mag[shape], s=scale_sizes(int_pz[shape], int_pz_max),
                           marker=marker, facecolors=face, edgecolors=edge, linewidths=width,
                           zorder=3)
            # legend marker drawn at the group's median size (markersize = sqrt(scatter s))
            size = np.sqrt(np.median(scale_sizes(int_pz[use], int_pz_max)))
            handles.append(Line2D([], [], ls='none', marker='o', markersize=size, mfc=face,
                                  mec=edge, mew=width, label=f'{label} ({use.sum()})'))
        sed_handles = [
            Line2D([], [], ls='none', marker=marker, markersize=8, mfc='black', mec='black',
                   label=f'{label} ({(plotted & np.isin(sed, sed_values)).sum()})')
            for label, marker, sed_values in SED_GROUPS
        ]
        # Two rows above the plot: SED class (shape), then INT_PZ range (fill and outline)
        style = dict(loc='lower center', fontsize=10, frameon=False, handletextpad=0.3,
                     columnspacing=1.2)
        sed_legend = ax.legend(handles=sed_handles, bbox_to_anchor=(0.5, 1.045), ncol=4, **style)
        ax.add_artist(sed_legend)
        sed_legend.set_clip_on(False)  # otherwise bbox_inches='tight' crops this row off
        ax.legend(handles=handles, bbox_to_anchor=(0.5, 0.995), ncol=3, **style)
        sample = f'IntPz{INT_PZ_MIN}'.replace('.', 'p')
    else:
        ax.scatter(color[plotted], mag[plotted], s=SIZE_ALL, c='black', linewidths=0, zorder=3)
        ax.set_title(f'All photz sources ({plotted.sum()})', fontsize=11)
        sample = 'all'

    # Median error, drawn at its true length in the (empty) upper right corner
    ax.margins(0.08)
    x_low, x_high = ax.get_xlim()
    y_bright, y_faint = ax.get_ylim()
    x_err, y_err = np.median(color_err[plotted]), np.median(mag_err[plotted])
    ax.errorbar(x_high - 0.04 * (x_high - x_low) - x_err,
                y_bright + 0.04 * (y_faint - y_bright) + y_err,
                xerr=x_err, yerr=y_err, color='gray', lw=1.2, capsize=2)
    ax.set_xlim(x_low, x_high)
    ax.set_ylim(y_faint, y_bright)  # inverted so that brighter sources are at the top

    ax.set_xlabel(f'{BAND_LABELS[blue]} $-$ {BAND_LABELS[red]} (AB)', fontsize=LABEL_SIZE)
    ax.set_ylabel(f'{BAND_LABELS[mag_band]} (AB)', fontsize=LABEL_SIZE)
    ax.minorticks_on()
    ax.tick_params(which='both', direction='in', top=True, right=True)

    output_path = OUTPUT_DIR / f'MOO_1142.CMD.{mag_band}_vs_{blue}-{red}.{sample}.pdf'
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)
    print(f'{plotted.sum()} sources -> {output_path}')


def main():
    catalog = Table.read(CATALOG_PATH)
    for mag_band, color_bands in CMDS:
        for by_int_pz in (False, True):
            plot_cmd(catalog, mag_band, color_bands, by_int_pz)


if __name__ == '__main__':
    main()
