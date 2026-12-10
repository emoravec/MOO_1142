"""
Plot the INT_PZ galaxy density map with INT_PZ >= 0.2 photz sources (sized by INT_PZ),
the BCG (flagged in the spec-z tables), and overlaid spec-z members as open stars.

Usage: python plot_photz_specz_members.py [all|goodQ|pairs]   (no argument makes every plot)
type='pairs' repeats the 'all' plot but colors the three closest spec-z pairs and prints them.
"""
from pathlib import Path
import sys
import warnings

import aplpy
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.utils.exceptions import AstropyDeprecationWarning
from astropy.wcs.utils import proj_plane_pixel_scales

try:
    from palettable.cartocolors.sequential import Mint_7 as pal4
    cmap = pal4.mpl_colormap.copy()
except ImportError:
    cmap = plt.get_cmap('YlGn').copy()

plt.rc('font', **{'family': 'serif', 'size': 11})
cmap.set_under('white')
warnings.filterwarnings(
    'ignore',
    category=AstropyDeprecationWarning,
    module='astropy.visualization.wcsaxes.coordinate_helpers',
)
warnings.filterwarnings(
    'ignore',
    message='You passed a edgecolor/edgecolors.*for an unfilled marker',
    module='aplpy.*',
)
# -------------------------------------------------------------------------------------------- #
BASE = Path('/Users/emoravec/Documents/Research/MOO_1142')
PHOTZ_PATH = BASE / 'members/photz/MC1_cat/catalogs/MOO_1142+1527.fits'
DENSITY_PATH = BASE / 'members/photz/MC1_cat/galdens/MOO_1142+1527_final_full_IntPzdens.fits'
SPECZ_DIR = BASE / 'members/specz/pyrostat'
OUTPUT_DIR = BASE / 'members/plots/photz_specz'
SPECZ_PATHS = {
    'all': SPECZ_DIR / 'MOO_1142+1527.speczs.all.members.fits',
    'goodQ': SPECZ_DIR / 'MOO_1142+1527.speczs.goodQ.members.fits',
    'pairs': SPECZ_DIR / 'MOO_1142+1527.speczs.all.members.fits',
}
OUTPUT_NAMES = {
    'all': 'MOO_1142.Intpz0p2.all.specz.members.pdf',
    'goodQ': 'MOO_1142.Intpz0p2.goodQ.specz.members.pdf',
    'pairs': 'MOO_1142.Intpz0p2.all.specz.members.pairs.pdf',
}
PAIR_COLORS = ('peru', 'deepskyblue', 'cyan')

by_eye_center = (
    # 11:42:46.45 +15:27:12.38
    (11 + 42 / 60 + 46.45 / 3600) * 15,
    15 + 27 / 60 + 12.38 / 3600,
)
RADIUS_ARCMIN = 4
SCALE_BAR_ARCSEC = 30
DENSITY_STEP = 0.5
DENSITY_FLOOR = 0.5
INT_PZ_MIN = 0.2
SIZE_MIN, SIZE_MAX = 30, 100
STAR_SIZE = 100
FIGSIZE = (11, 9)
# -------------------------------------------------------------------------------------------- #
def build_density_levels(density_data):
    """Contour levels from DENSITY_FLOOR up to the first step above the map maximum."""
    density_max = np.nanmax(density_data)
    # Round the top level up so the highest contour always encloses the peak
    density_upper = max(
        DENSITY_FLOOR + DENSITY_STEP,
        np.ceil(density_max / DENSITY_STEP) * DENSITY_STEP,
    )
    level_count = int(round((density_upper - DENSITY_FLOOR) / DENSITY_STEP)) + 1
    return DENSITY_FLOOR + DENSITY_STEP * np.arange(level_count)


def get_photz_sources(members):
    """INT_PZ >= INT_PZ_MIN sources with marker sizes scaled from SIZE_MIN to SIZE_MAX."""
    # Turn masked columns into plain float arrays (masked values become NaN)
    ra = np.asarray(np.ma.filled(members['GAL_RA'], np.nan), dtype=float)
    dec = np.asarray(np.ma.filled(members['GAL_DEC'], np.nan), dtype=float)
    int_pz = np.asarray(np.ma.filled(members['INT_PZ'], np.nan), dtype=float)
    # Keep only sources with valid coordinates and INT_PZ at or above the cut (likely members)
    keep = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(int_pz) & (int_pz >= INT_PZ_MIN)
    ra, dec, int_pz = ra[keep], dec[keep], int_pz[keep]
    # Linear map: INT_PZ_MIN -> SIZE_MIN and the largest INT_PZ -> SIZE_MAX
    span = max(int_pz.max() - INT_PZ_MIN, 1e-12)
    sizes = SIZE_MIN + (SIZE_MAX - SIZE_MIN) * (int_pz - INT_PZ_MIN) / span
    return ra, dec, sizes


def split_by_quality(specz):
    """Q == 1 (salmon) versus everything else (Q == 2, 3 and 'A/B', violet)."""
    # Q is stored as a string column ('1.0', '2.0', '3.0', 'A/B'), so compare as text
    q = np.char.strip(np.asarray(specz['Q']).astype(str))
    low_q = np.array([s in ('1', '1.0') for s in q])
    return specz[~low_q], specz[low_q]


def find_closest_pairs(specz, n_pairs=len(PAIR_COLORS)):
    """
    The n_pairs closest pairs of spec-z sources as (separation in arcsec, row i, row j),
    closest first. Each source is used in at most one pair, so a source that is close to two
    others only appears in its closest pair.
    """
    coords = SkyCoord(
        np.asarray(specz['RA'], dtype=float) * u.deg,
        np.asarray(specz['Dec'], dtype=float) * u.deg,
    )
    # Separation between every pair of sources (arcsec); only the upper triangle is needed
    separations = coords[:, None].separation(coords[None, :]).arcsec
    rows, cols = np.triu_indices(len(specz), k=1)
    order = np.argsort(separations[rows, cols])

    # Walk from the closest pair outward, skipping pairs that reuse an already-paired source
    pairs, used = [], set()
    for k in order:
        i, j = int(rows[k]), int(cols[k])
        if i in used or j in used:
            continue
        pairs.append((float(separations[i, j]), i, j))
        used.update((i, j))
        if len(pairs) == n_pairs:
            break
    return pairs


def print_pairs(specz, pairs):
    """Print ID, quality, spec-z and source for both members of each pair and their separation."""
    for number, (separation, i, j) in enumerate(pairs, start=1):
        print(f'Pair {number} ({PAIR_COLORS[number - 1]}): separation = {separation:.2f} arcsec')
        for row in (specz[i], specz[j]):
            print(
                f"  ID: {row['ID']}  Q: {str(row['Q']).strip()}  "
                f"Spec-z: {float(row['Spec-z']):.4f}  Source: {str(row['Source']).strip()}"
            )


def add_scale_bar(ax, pixel_scale, length_arcsec=SCALE_BAR_ARCSEC):
    """Draw a bar of length_arcsec (default SCALE_BAR_ARCSEC) in the lower left corner of the current view."""
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    # Bar length in pixels: arcsec -> degrees -> pixels (pixel_scale is in deg/pixel)
    length = length_arcsec / 3600 / pixel_scale
    # Label in arcminutes when the bar is a whole number of arcminutes
    label = f"{length_arcsec // 60}'" if length_arcsec % 60 == 0 else f'{length_arcsec}"'
    # Anchor the bar 5% in from the left edge and 6% up from the bottom of the view
    x_start = x0 + 0.05 * (x1 - x0)
    y_bar = y0 + 0.06 * (y1 - y0)
    ax.plot([x_start, x_start + length], [y_bar, y_bar], color='black', lw=2, solid_capstyle='butt', zorder=10)
    ax.text(
        x_start + length / 2,
        y_bar + 0.015 * (y1 - y0),
        label,
        color='black',
        ha='center',
        va='bottom',
        zorder=10,
    )


def plot_photz_specz_members(type='all'):
    """
    Plot the IntPz density map with INT_PZ >= INT_PZ_MIN photz sources and spec-z members, then
    save a PDF. type='all' uses every spec-z member (Q=1 in salmon, the rest in violet);
    type='goodQ' uses only the good-quality spec-z members (violet). The spec-z member flagged
    as the BCG (BCG column) is drawn in yellow. type='pairs' is the 'all' plot with the three
    closest spec-z pairs colored (peru, deepskyblue, cyan) and printed to the terminal.
    """
    if type not in SPECZ_PATHS:
        raise ValueError(f"type must be one of {list(SPECZ_PATHS)}, got {type!r}")

    # Read the catalogs: photz sources and the chosen spec-z member list
    members = Table.read(PHOTZ_PATH)
    specz = Table.read(SPECZ_PATHS[type])

    # Background: IntPz galaxy density map shown as filled contours
    figure = plt.figure(figsize=FIGSIZE)
    with fits.open(DENSITY_PATH) as hdu:
        density_data, density_header = hdu[0].data, hdu[0].header
    density_hdu = fits.PrimaryHDU(data=density_data, header=density_header)
    density_img = aplpy.FITSFigure(data=density_hdu, figure=figure)
    # Zoom on the cluster center
    density_img.recenter(x=by_eye_center[0], y=by_eye_center[1], radius=RADIUS_ARCMIN / 60)
    density_img.show_contour(
        data=density_hdu,
        cmap=cmap,
        filled=True,
        levels=build_density_levels(density_data),
    )
    # Values below the lowest level are drawn white; ticks point inward
    density_contour = density_img._layers['contour_set_1']
    density_contour.cmap.set_under('white')
    density_img.ax.tick_params(axis='both', which='both', direction='in', color='k')

    colorbar = plt.colorbar(density_contour)
    colorbar.set_label('IntPz Surface Density', labelpad=10)

    # Likely photz members as semi-transparent black dots, larger for higher INT_PZ
    ra, dec, sizes = get_photz_sources(members)
    density_img.show_markers(
        ra, dec, coords_frame='world', s=sizes, alpha=0.5, edgecolor='none', facecolor='black'
    )

    # BCG (BCG column True) is drawn separately in yellow; the rest is split by quality
    is_bcg = np.asarray(specz['BCG'], dtype=bool)
    bcg_stars = specz[is_bcg]

    # For the pairs plot, pull the paired sources out so they are only drawn in their pair color
    pair_groups = []
    in_pair = np.zeros(len(specz), dtype=bool)
    if type == 'pairs':
        pairs = find_closest_pairs(specz)
        print_pairs(specz, pairs)
        for (_, i, j), color in zip(pairs, PAIR_COLORS):
            pair_groups.append((specz[[i, j]], color))
            in_pair[[i, j]] = True
    good_stars, low_q_stars = split_by_quality(specz[~is_bcg & ~in_pair])

    # Spec-z members as open stars: good quality in violet, Q=1 in salmon (none in 'goodQ'),
    # pairs in their own colors, BCG in yellow drawn last so it stays on top
    groups = [(good_stars, 'violet'), (low_q_stars, 'salmon'), *pair_groups, (bcg_stars, 'yellow')]
    for sources, color in groups:
        if len(sources):
            density_img.show_markers(
                np.asarray(sources['RA'], dtype=float),
                np.asarray(sources['Dec'], dtype=float),
                coords_frame='world',
                s=STAR_SIZE,
                marker='*',
                facecolor='none',
                edgecolor=color,
                linewidth=1,
            )

    # Drop the RA/Dec axis titles and add the scale bar (pixel scale taken from the map's WCS)
    density_img.axis_labels.hide()
    add_scale_bar(density_img.ax, proj_plane_pixel_scales(density_img._wcs)[0])

    # Save the PDF named for this plot type
    output_path = OUTPUT_DIR / OUTPUT_NAMES[type]
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {output_path}')


if __name__ == '__main__':
    # Plot the types given on the command line, or all of them when none are given
    for plot_type in sys.argv[1:] or SPECZ_PATHS:
        plot_photz_specz_members(type=plot_type)
