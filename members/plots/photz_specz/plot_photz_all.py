"""
Plot the INT_PZ galaxy density map with every photz source: sources whose INT_PZ rounds to 0
(3 decimals) as small open circles, the rest as filled circles sized by INT_PZ. The BCG
(flagged in the spec-z table) is drawn as a yellow open star. A second plot marks every photz
source by SED class (Ell., Spiral, Spi4, M82) with sizes scaled by INT_PZ.

Usage: python plot_photz_all.py   (makes both plots)
"""
from pathlib import Path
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
OUTPUT_PATH = BASE / 'members/plots/photz_specz/MOO_1142.photz.all.IntPz.pdf'
SED_OUTPUT_PATH = BASE / 'members/plots/photz_specz/MOO_1142.photz.all.bySED.pdf'
# (legend label, matplotlib marker, SED values)
SED_GROUPS = (
    ('Ell.', 'o', (0, 1, 2)),
    ('Spiral', 'd', (3, 4, 5, 6, 7)),
    ('Spi4', 's', (8,)),
    ('M82', 'v', (9,)),
)

by_eye_center = (
    # 11:42:46.45 +15:27:12.38
    (11 + 42 / 60 + 46.45 / 3600) * 15,
    15 + 27 / 60 + 12.38 / 3600,
)
RADIUS_ARCMIN = 4
SCALE_BAR_ARCSEC = 30
DENSITY_STEP = 0.5
DENSITY_FLOOR = 0.5
INT_PZ_DECIMALS = 3
SIZE_MIN, SIZE_MAX = 30, 100
ZERO_SIZE = 20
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


def read_photz(members):
    """Valid photz sources as (ra, dec, INT_PZ rounded to INT_PZ_DECIMALS, SED) float arrays."""
    # Turn masked columns into plain float arrays (masked values become NaN)
    ra = np.asarray(np.ma.filled(members['GAL_RA'], np.nan), dtype=float)
    dec = np.asarray(np.ma.filled(members['GAL_DEC'], np.nan), dtype=float)
    int_pz = np.asarray(np.ma.filled(members['INT_PZ'], np.nan), dtype=float)
    sed = np.asarray(np.ma.filled(members['SED'], -1), dtype=float)
    valid = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(int_pz)
    return ra[valid], dec[valid], np.round(int_pz[valid], INT_PZ_DECIMALS), sed[valid]


def scale_sizes(int_pz):
    """Marker sizes scaled linearly from SIZE_MIN (smallest INT_PZ) to SIZE_MAX (largest)."""
    span = max(int_pz.max() - int_pz.min(), 1e-12)
    return SIZE_MIN + (SIZE_MAX - SIZE_MIN) * (int_pz - int_pz.min()) / span


def get_photz_sources(members):
    """
    Sources split by INT_PZ rounded to INT_PZ_DECIMALS: (ra, dec) of those that round to 0, and
    (ra, dec, sizes) of the rest with sizes scaled linearly from SIZE_MIN to SIZE_MAX.
    """
    ra, dec, int_pz, _ = read_photz(members)

    is_zero = int_pz == 0
    pos_ra, pos_dec, pos_pz = ra[~is_zero], dec[~is_zero], int_pz[~is_zero]
    # Smallest nonzero INT_PZ -> SIZE_MIN and the largest INT_PZ -> SIZE_MAX
    return (ra[is_zero], dec[is_zero]), (pos_ra, pos_dec, scale_sizes(pos_pz))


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


def make_base_figure():
    """Figure with the IntPz density map zoomed on the cluster; returns (figure, FITSFigure)."""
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
    return figure, density_img


def add_bcg(density_img):
    """BCG (BCG column True in the spec-z table) as an open yellow star."""
    specz = Table.read(SPECZ_PATH)
    bcg = specz[np.asarray(specz['BCG'], dtype=bool)]
    if len(bcg):
        density_img.show_markers(
            np.asarray(bcg['RA'], dtype=float),
            np.asarray(bcg['Dec'], dtype=float),
            coords_frame='world',
            s=STAR_SIZE,
            marker='*',
            facecolor='none',
            edgecolor='yellow',
            linewidth=1,
        )


def finish_figure(figure, density_img, legend_handles, output_path):
    """Add the legend, drop the axis titles, add the scale bar and save the PDF."""
    # Legend built from proxy handles since the markers are drawn through aplpy
    density_img.ax.legend(handles=legend_handles, loc='upper right', framealpha=0.9)

    # Drop the RA/Dec axis titles and add the scale bar (pixel scale taken from the map's WCS)
    density_img.axis_labels.hide()
    add_scale_bar(density_img.ax, proj_plane_pixel_scales(density_img._wcs)[0])

    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {output_path}')


def plot_photz_all():
    """
    Plot the IntPz density map with every photz source and the BCG, then save a PDF. Sources
    whose INT_PZ rounds to 0 are open circles (size ZERO_SIZE); the rest are filled circles
    sized by INT_PZ. Both are semi-transparent black (appearing grey).
    """
    members = Table.read(PHOTZ_PATH)
    figure, density_img = make_base_figure()

    # Photz sources: INT_PZ == 0 as open circles, INT_PZ > 0 as filled circles sized by INT_PZ
    (zero_ra, zero_dec), (pos_ra, pos_dec, pos_sizes) = get_photz_sources(members)
    density_img.show_markers(
        zero_ra, zero_dec, coords_frame='world', s=ZERO_SIZE, alpha=0.5,
        facecolor='none', edgecolor='black',
    )
    density_img.show_markers(
        pos_ra, pos_dec, coords_frame='world', s=pos_sizes, alpha=0.5,
        edgecolor='none', facecolor='black',
    )
    add_bcg(density_img)

    legend_handles = [
        Line2D([], [], marker='o', linestyle='none', markersize=np.sqrt(ZERO_SIZE), alpha=0.5,
               markerfacecolor='none', markeredgecolor='black', label='IntPz = 0'),
        Line2D([], [], marker='o', linestyle='none', markersize=np.sqrt(SIZE_MAX), alpha=0.5,
               markerfacecolor='black', markeredgecolor='black', label='IntPz $>$ 0.000'),
    ]
    finish_figure(figure, density_img, legend_handles, OUTPUT_PATH)


def plot_photz_by_sed():
    """
    Plot the IntPz density map with every photz source marked by its SED class (SED_GROUPS),
    sized by INT_PZ (SIZE_MIN to SIZE_MAX), semi-transparent black, plus the BCG; save a PDF.
    """
    members = Table.read(PHOTZ_PATH)
    figure, density_img = make_base_figure()

    ra, dec, int_pz, sed = read_photz(members)
    sizes = scale_sizes(int_pz)
    legend_handles = []
    for label, marker, sed_values in SED_GROUPS:
        in_group = np.isin(sed, sed_values)
        density_img.show_markers(
            ra[in_group], dec[in_group], coords_frame='world', s=sizes[in_group], alpha=0.5,
            marker=marker, edgecolor='none', facecolor='black',
        )
        legend_handles.append(
            Line2D([], [], marker=marker, linestyle='none', markersize=np.sqrt(SIZE_MAX), alpha=0.5,
                   markerfacecolor='black', markeredgecolor='none',
                   label=f'{label} ({in_group.sum()})')
        )
    add_bcg(density_img)
    finish_figure(figure, density_img, legend_handles, SED_OUTPUT_PATH)


if __name__ == '__main__':
    plot_photz_all()
    plot_photz_by_sed()
