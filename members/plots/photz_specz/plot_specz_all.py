"""
Plot the INT_PZ galaxy density map with INT_PZ >= 0.2 photz sources (sized by INT_PZ) and every
spec-z source (stars removed). Two plots are made:
    'all'  : Q = 1 as open black stars, all others as filled black stars, and the BCG (flagged in
             the BCG column) as a yellow open star on top.
    'type' : open markers by where the spec-z came from, matching plot_photz_specz_members_type.py:
             ground-based as pink stars (pink triangles if Q = 1), JWST (Source starting with 'J')
             as blue squares, and the BCG as a yellow square on top.

Usage: python plot_specz_all.py [all|type]   (no argument makes both plots)
"""
from pathlib import Path
import sys
import warnings

import aplpy
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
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
SPECZ_PATH = BASE / 'members/specz/2026-11-12.MOO_1142+1527.speczs.all.fits'
OUTPUT_DIR = BASE / 'members/plots/photz_specz'
OUTPUT_NAMES = {
    'all': 'MOO_1142.speczs.all.pdf',
    'type': 'MOO_1142.speczs.all.facility.pdf',
}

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
# Squares and triangles fill more of their area than stars, so they are drawn a bit smaller
STAR_SIZE, SQUARE_SIZE, TRIANGLE_SIZE = 100, 70, 70
PINK = 'hotpink'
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


def remove_stars(specz):
    """Drop the sources whose Type is 'star'."""
    types = np.char.lower(np.char.strip(np.asarray(specz['Type']).astype(str)))
    return specz[types != 'star']


def split_by_quality(specz):
    """Q == 1 versus everything else (Q == 2, 3, 'A/B' and blank)."""
    # Q is stored as a string column ('1.0', '2.0', '3.0', 'A/B', ''), so compare as text
    q = np.char.strip(np.asarray(specz['Q']).astype(str))
    low_q = np.array([s in ('1', '1.0') for s in q])
    return specz[low_q], specz[~low_q]


def get_quality_groups(specz):
    """
    Marker groups for the 'all' plot as (sources, marker, size, facecolor, edgecolor, legend
    label), in drawing order. The BCG is last so it stays on top; it has no legend entry.
    """
    is_bcg = np.asarray(specz['BCG'], dtype=bool)
    q1_stars, other_stars = split_by_quality(specz[~is_bcg])
    return [
        (q1_stars, '*', STAR_SIZE, 'none', 'black', 'Q==1'),
        (other_stars, '*', STAR_SIZE, 'black', 'black', 'Best quality'),
        (specz[is_bcg], '*', STAR_SIZE, 'none', 'yellow', None),
    ]


def get_type_groups(specz):
    """
    Marker groups for the 'type' plot, in the same format as get_quality_groups. Every source
    whose Source does not start with 'J' is ground-based (Keck, SD, DS and PN = Palomar-NGPS);
    ground-based sources with a blank Q are drawn as stars.
    """
    is_bcg = np.asarray(specz['BCG'], dtype=bool)
    source = np.char.strip(np.asarray(specz['Source']).astype(str))
    is_jwst = np.char.startswith(source, 'J')
    ground_q1, ground = split_by_quality(specz[~is_bcg & ~is_jwst])
    return [
        (ground, '*', STAR_SIZE, 'none', PINK, 'Ground'),
        (ground_q1, '^', TRIANGLE_SIZE, 'none', PINK, 'Ground, Q = 1'),
        (specz[is_jwst & ~is_bcg], 's', SQUARE_SIZE, 'none', 'blue', 'JWST'),
        (specz[is_bcg], 's', SQUARE_SIZE, 'none', 'yellow', 'BCG'),
    ]


def add_scale_bar(ax, pixel_scale):
    """Draw a SCALE_BAR_ARCSEC-long bar in the lower left corner of the current view."""
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    # Bar length in pixels: arcsec -> degrees -> pixels (pixel_scale is in deg/pixel)
    length = SCALE_BAR_ARCSEC / 3600 / pixel_scale
    # Anchor the bar 5% in from the left edge and 6% up from the bottom of the view
    x_start = x0 + 0.05 * (x1 - x0)
    y_bar = y0 + 0.06 * (y1 - y0)
    ax.plot([x_start, x_start + length], [y_bar, y_bar], color='black', lw=2, solid_capstyle='butt', zorder=10)
    ax.text(
        x_start + length / 2,
        y_bar + 0.015 * (y1 - y0),
        f'{SCALE_BAR_ARCSEC}"',
        color='black',
        ha='center',
        va='bottom',
        zorder=10,
    )


def plot_specz_all(type='all'):
    """
    Plot the IntPz density map with INT_PZ >= INT_PZ_MIN photz sources and all spec-z sources
    (stars removed), then save a PDF. type='all' marks the spec-z sources by quality (see
    get_quality_groups); type='type' marks them by origin (see get_type_groups).
    """
    if type not in OUTPUT_NAMES:
        raise ValueError(f"type must be one of {list(OUTPUT_NAMES)}, got {type!r}")

    # Read the catalogs: photz sources and the full spec-z list without stars
    members = Table.read(PHOTZ_PATH)
    specz = remove_stars(Table.read(SPECZ_PATH))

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

    # Spec-z sources, with legend entries built from proxy handles since aplpy draws the markers
    groups = get_quality_groups(specz) if type == 'all' else get_type_groups(specz)
    legend_handles = []
    for sources, marker, size, facecolor, edgecolor, label in groups:
        if len(sources):
            density_img.show_markers(
                np.asarray(sources['RA'], dtype=float),
                np.asarray(sources['Dec'], dtype=float),
                coords_frame='world',
                s=size,
                marker=marker,
                facecolor=facecolor,
                edgecolor=edgecolor,
                linewidth=1,
            )
        if label:
            print(f'{label}: {len(sources)}')
            legend_handles.append(Line2D(
                [], [], marker=marker, linestyle='none', markersize=np.sqrt(size),
                markerfacecolor=facecolor, markeredgecolor=edgecolor, label=label,
            ))
    density_img.ax.legend(handles=legend_handles, loc='upper right', framealpha=0.9)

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
    # Plot the types given on the command line, or both when none are given
    for plot_type in sys.argv[1:] or OUTPUT_NAMES:
        plot_specz_all(type=plot_type)
