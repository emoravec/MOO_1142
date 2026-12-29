"""
One-panel (2' radius) IntPz galaxy density map of MOO J1142+1527 with XMM X-ray contours.

Shows INT_PZ >= 0.2 photz sources and the spec-z members as filled markers colored by
delta_v_pec_nonrel_biweight (good quality, Q != 1, as stars; poor quality, Q == 1, as triangles, with sizes
growing with |delta_v|). The X-ray contours are drawn above the density map and photz dots but
below the member markers. The velocity colorbar is on top and the density colorbar on the right.

Usage: python plot_galdens_member_velocity_xray.py
"""
from pathlib import Path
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
from matplotlib.cm import ScalarMappable
from matplotlib.colors import SymLogNorm
from reproject import reproject_interp

try:
    from palettable.cartocolors.sequential import Mint_7 as pal4
    cmap = pal4.mpl_colormap.copy()
except ImportError:
    cmap = plt.get_cmap('YlGn').copy()

plt.rc('font', **{'family': 'serif', 'size': 11})
cmap.set_under('white')
# -------------------------------------------------------------------------------------------- #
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
SPECZ_PATH = BASE / 'members/specz/pyrostat/MOO_1142+1527.speczs.all.members.fits'
XMM_PATH = BASE / 'xray/images/XMM/smoothed/XMM_comb-net-center_smoothed_10arcsec.fits'
OUTPUT_PATH = BASE / 'multi-wavelength_figures/pdfs/MOO_1142_galdens_member_velocity_xray.pdf'

by_eye_center = SkyCoord('11:42:46.45 15:27:12.38', unit=(u.hourangle, u.deg))
RADIUS_ARCMIN = 2
SCALE_BAR_ARCSEC = 30

# Density contours run from DENSITY_FLOOR in steps of DENSITY_STEP
DENSITY_STEP = 0.5
DENSITY_FLOOR = 0.5
# Photz sources with INT_PZ >= INT_PZ_MIN, marker sizes from SIZE_MIN to SIZE_MAX
INT_PZ_MIN = 0.2
SIZE_MIN, SIZE_MAX = 30, 100

# X-ray contours: evenly spaced from XRAY_CONTOUR_MIN, the faint end of the X-ray image shown in
# plot_galdens_sz_xray.py, to the maximum within the displayed field
XRAY_CONTOUR_MIN = 1.7e-6
XRAY_CONTOUR_COUNT = 16

# Marker areas for |delta_v| = 0 up to the colorbar limit (triangles look larger than stars at
# equal area, so their range is smaller)
STAR_SIZE_RANGE = (100, 300)
TRIANGLE_SIZE_RANGE = (50, 150)
VELOCITY_RANGE = (-4500, 4500)
VELOCITY_LINTHRESH = 350
VELOCITY_TICKS = [-4000, -1000, 0, 1000, 4000]
VELOCITY_CMAP = plt.get_cmap('RdBu_r')

# Figure layout in inches; the panel is square so the field is not distorted
FIGSIZE = (9.9, 9.6)
PANEL = 8.0
BOTTOM = 0.55
LEFT = 0.9
CBAR_THICKNESS = 0.32
CBAR_GAP = 0.2
# -------------------------------------------------------------------------------------------- #
def fig_rect(x, y, width, height):
    """Convert a rectangle given in inches to figure fractions."""
    return [x / FIGSIZE[0], y / FIGSIZE[1], width / FIGSIZE[0], height / FIGSIZE[1]]


def build_density_levels(density_data):
    """Contour levels from DENSITY_FLOOR up to the first step above the map maximum."""
    density_max = np.nanmax(density_data)
    if not np.isfinite(density_max):
        raise ValueError('Density map contains no finite values.')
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
    keep = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(int_pz) & (int_pz >= INT_PZ_MIN)
    ra, dec, int_pz = ra[keep], dec[keep], int_pz[keep]
    # Linear map: INT_PZ_MIN -> SIZE_MIN and the largest INT_PZ -> SIZE_MAX
    span = max(int_pz.max() - INT_PZ_MIN, 1e-12)
    sizes = SIZE_MIN + (SIZE_MAX - SIZE_MIN) * (int_pz - INT_PZ_MIN) / span
    return ra, dec, sizes


def split_by_quality(specz):
    """Good quality (everything but Q == 1) versus poor quality (Q == 1)."""
    # Q is stored as a string column ('1.0', '2.0', '3.0', 'A/B'), so compare as text
    q = np.char.strip(np.asarray(specz['Q']).astype(str))
    low_q = np.array([s in ('1', '1.0') for s in q])
    return specz[~low_q], specz[low_q]


def add_scale_bar(ax, pixel_scale):
    """Draw a SCALE_BAR_ARCSEC bar in the lower left corner of the current view."""
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    # Bar length in pixels: arcsec -> degrees -> pixels (pixel_scale is in deg/pixel)
    length = SCALE_BAR_ARCSEC / 3600 / pixel_scale
    x_start = x0 + 0.05 * (x1 - x0)
    y_bar = y0 + 0.06 * (y1 - y0)
    ax.plot(
        [x_start, x_start + length], [y_bar, y_bar],
        color='black', lw=2, solid_capstyle='butt', zorder=10,
    )
    ax.text(
        x_start + length / 2,
        y_bar + 0.015 * (y1 - y0),
        f'{SCALE_BAR_ARCSEC}"',
        color='black',
        ha='center',
        va='bottom',
        zorder=10,
    )


def draw_xray_contours(ax, wcs, shape):
    """XMM contours (reprojected onto the density map) with levels set by the displayed field."""
    with fits.open(XMM_PATH) as hdu:
        xray, _ = reproject_interp((hdu[0].data, hdu[0].header), wcs, shape_out=shape)
    # X-ray levels run linearly up to the maximum within the displayed field
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    field = xray[int(max(y0, 0)):int(y1) + 1, int(max(x0, 0)):int(x1) + 1]
    levels = np.linspace(XRAY_CONTOUR_MIN, np.nanmax(field), XRAY_CONTOUR_COUNT)
    ax.contour(xray, levels=levels, colors='black', linestyles='solid', linewidths=1.0, zorder=2)
    # Contouring must not change the zoom
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)


def plot_galdens_member_velocity_xray():
    """Build the figure and save it to OUTPUT_PATH."""
    members = Table.read(PHOTZ_PATH)
    specz = Table.read(SPECZ_PATH)
    ra, dec, sizes = get_photz_sources(members)

    with fits.open(DENSITY_PATH) as hdu:
        density_data, density_header = hdu[0].data, hdu[0].header
    density_hdu = fits.PrimaryHDU(data=density_data, header=density_header)

    figure = plt.figure(figsize=FIGSIZE)
    img = aplpy.FITSFigure(
        data=density_hdu, figure=figure, subplot=fig_rect(LEFT, BOTTOM, PANEL, PANEL)
    )
    img.recenter(x=by_eye_center.ra.deg, y=by_eye_center.dec.deg, radius=RADIUS_ARCMIN / 60)
    img.show_contour(
        data=density_hdu, cmap=cmap, filled=True, levels=build_density_levels(density_data)
    )
    # Values below the lowest level are drawn white; ticks point inward
    contour = img._layers['contour_set_1']
    contour.cmap.set_under('white')
    img.ax.tick_params(axis='both', which='both', direction='in', color='k')
    img.axis_labels.hide()

    img.show_markers(
        ra, dec, coords_frame='world', s=sizes, alpha=0.5, edgecolor='none', facecolor='black'
    )
    draw_xray_contours(img.ax, img._wcs, density_data.shape)

    # Filled markers colored by delta_v_pec_nonrel_biweight (stars good quality, triangles poor quality),
    # drawn above the X-ray contours
    norm = SymLogNorm(
        linthresh=VELOCITY_LINTHRESH, linscale=1, vmin=VELOCITY_RANGE[0], vmax=VELOCITY_RANGE[1]
    )
    good, poor = split_by_quality(specz)
    for sources, marker, (size_min, size_max) in (
        (good, '*', STAR_SIZE_RANGE),
        (poor, '^', TRIANGLE_SIZE_RANGE),
    ):
        delta_v = np.asarray(sources['delta_v_pec_nonrel_biweight'], dtype=float)
        # Marker area grows linearly with |delta_v|, reaching the maximum at the colorbar limit
        fraction = np.clip(np.abs(delta_v) / VELOCITY_RANGE[1], 0, 1)
        img.show_markers(
            np.asarray(sources['RA'], dtype=float),
            np.asarray(sources['Dec'], dtype=float),
            coords_frame='world',
            s=size_min + (size_max - size_min) * fraction,
            marker=marker,
            facecolor=VELOCITY_CMAP(norm(delta_v)),
            edgecolor='black',
            linewidth=0.5,
            zorder=3,
        )

    # Velocity colorbar on top of the panel
    velocity_cax = figure.add_axes(
        fig_rect(LEFT, BOTTOM + PANEL + CBAR_GAP, PANEL, CBAR_THICKNESS)
    )
    velocity_bar = figure.colorbar(
        ScalarMappable(norm=norm, cmap=VELOCITY_CMAP), cax=velocity_cax, orientation='horizontal'
    )
    velocity_bar.set_ticks(VELOCITY_TICKS)
    velocity_bar.set_ticklabels([str(tick) for tick in VELOCITY_TICKS])
    velocity_cax.xaxis.set_ticks_position('top')
    velocity_cax.xaxis.set_label_position('top')
    velocity_bar.set_label(r'$\Delta v$ [km/s]', labelpad=8)

    # Density colorbar on the right of the panel
    density_cax = figure.add_axes(
        fig_rect(LEFT + PANEL + CBAR_GAP, BOTTOM, CBAR_THICKNESS, PANEL)
    )
    density_bar = figure.colorbar(contour, cax=density_cax, orientation='vertical')
    density_bar.set_label('IntPz Surface Density', labelpad=8)

    add_scale_bar(img.ax, proj_plane_pixel_scales(img._wcs)[0])

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT_PATH, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {OUTPUT_PATH}')


if __name__ == '__main__':
    plot_galdens_member_velocity_xray()
