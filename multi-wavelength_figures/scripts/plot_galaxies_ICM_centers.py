"""
One-panel (2' radius) IntPz galaxy density map of MOO J1142+1527 comparing galaxy and ICM centers.

Shows INT_PZ >= 0.2 photz sources, the spec-z sources (open stars, BCG in yellow), XMM X-ray
contours (black) and MUSTANG-2 SZ contours (red; solid positive, dashed negative), plus
markers for the XMM subcluster peaks, the Ruppin+20 BCG radio source, Chandra large scale
centroid and SZ peaks, and the MC1 center. The density colorbar is on the right of the panel,
followed by the legend of all marked points.

Two figures are made: one with the signal SZ contours and one with only the negative contours of
the point source subtracted SZ image. Each is made with the original and the astrometry-corrected
M2 contours (output names ending in _corrected).

Usage: python plot_galaxies_ICM_centers.py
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
from matplotlib.lines import Line2D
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
XMM_COORDS_PATH = BASE / 'profile_fitting/XMM/XMM_fit_paper_coords.csv'
# SZ contours of the signal and point source subtracted images, from make_M2_contours.py
SZ_CONTOURS_DIR = BASE / 'M2/images/minkasi/2025-11_JackOS/cutouts/smoothed/contours'
BCG_RADIO_PATH = BASE / 'Ruppin+20/bcg_radio_source.csv'
CHANDRA_PATH = BASE / 'Ruppin+20/chandra_LS_cendroid.csv'
SZ_PEAK_PATH = BASE / 'Ruppin+20/sz_peak.csv'
MC1_CENTERS_PATH = BASE / 'centers/MC1_centers.csv'
OUTPUT_DIR = BASE / 'multi-wavelength_figures/pdfs'
# SZ contour file, whether to draw only the negative levels, and output name for each version
VERSIONS = {
    'signal': (
        'M2_signal_4p5_by_eye_ctr_smoothed_10arcsec_contours.ecsv',
        False,
        'MOO_1142_galaxies_ICM_PS_centers.pdf',
    ),
    'PS_sub': (
        'M2_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec_contours.ecsv',
        True,
        'MOO_1142_galaxies_ICM_centers.pdf',
    ),
    # Same, with the M2 astrometry correction (see apply_astrometry_corrections.py)
    'signal_corrected': (
        'M2_signal_4p5_by_eye_ctr_smoothed_10arcsec_corrected_contours.ecsv',
        False,
        'MOO_1142_galaxies_ICM_PS_centers_corrected.pdf',
    ),
    'PS_sub_corrected': (
        'M2_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec_corrected_contours.ecsv',
        True,
        'MOO_1142_galaxies_ICM_centers_corrected.pdf',
    ),
}

by_eye_center = SkyCoord('11:42:46.45 15:27:12.38', unit=(u.hourangle, u.deg))
_xmm_coords = Table.read(XMM_COORDS_PATH, format='ascii.csv')[0]
XRAY_MAIN = SkyCoord(
    str(_xmm_coords['main_ra']), str(_xmm_coords['main_dec']), unit=(u.hourangle, u.deg)
)
XRAY_WEST = SkyCoord(
    str(_xmm_coords['west_ra']), str(_xmm_coords['west_dec']), unit=(u.hourangle, u.deg)
)
RADIUS_ARCMIN = 2
SCALE_BAR_ARCSEC = 30

# Density contours run from DENSITY_FLOOR in steps of DENSITY_STEP
DENSITY_STEP = 0.5
DENSITY_FLOOR = 0.5
# Photz sources with INT_PZ >= INT_PZ_MIN, marker sizes from SIZE_MIN to SIZE_MAX
INT_PZ_MIN = 0.2
SIZE_MIN, SIZE_MAX = 30, 100

# X-ray contours: evenly spaced from XRAY_CONTOUR_MIN to the maximum within the displayed field
XRAY_CONTOUR_MIN = 1.7e-6
XRAY_CONTOUR_COUNT = 16

SPECZ_STAR_SIZE = 100
SPECZ_GOOD_COLOR, SPECZ_POOR_COLOR, BCG_COLOR = 'violet', 'salmon', 'yellow'
# Marker area (points^2) and edge width of the center/peak markers
MARKER_SIZE = 150
MARKER_LINEWIDTH = 1.8

# Center markers: label, color, marker, unfilled (outline only)
MARKERS = {
    'xmm_main': ('XMM Main', 'blue', '^', True),
    'xmm_west': ('XMM West', 'cornflowerblue', '^', True),
    'radio_bcg': ('Ruppin+20 BCG', 'magenta', 's', True),
    'chandra': ('Chandra centroid', 'yellow', 'o', True),
    'sz_ps_sub': ('SZ Peak PS sub', 'limegreen', 'x', False),
    'sz_before': ('SZ Peak before PS sub', 'cyan', 'D', True),
    'mc1': ('MC1 center', 'orange', '+', False),
}

# Figure layout in inches; the panel is square so the field is not distorted. The figure is
# saved with bbox_inches='tight', so the legend column only needs to be roughly this wide.
FIGSIZE = (13.0, 8.9)
PANEL = 8.0
BOTTOM = 0.55
LEFT = 0.9
CBAR_THICKNESS = 0.32
CBAR_GAP = 0.2
LEGEND_GAP = 1.0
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


def read_sexagesimal(path, ra_col, dec_col):
    """Read a coordinate given as hourangle/degree sexagesimal strings from a one-row CSV."""
    row = Table.read(path, format='ascii.csv')[0]
    return SkyCoord(str(row[ra_col]), str(row[dec_col]), unit=(u.hourangle, u.deg))


def load_centers():
    """Coordinates (SkyCoord) of every marked center, keyed as in MARKERS."""
    sz_row = Table.read(SZ_PEAK_PATH, format='ascii.csv')[0]
    mc1_row = Table.read(MC1_CENTERS_PATH, format='ascii.csv')[0]
    return {
        'xmm_main': XRAY_MAIN,
        'xmm_west': XRAY_WEST,
        'radio_bcg': read_sexagesimal(BCG_RADIO_PATH, 'bcg_ra', 'bcg_dec'),
        'chandra': read_sexagesimal(
            CHANDRA_PATH, 'chandra_LS_cendroid_ra', 'chandra_LS_centroid_dec'
        ),
        'sz_ps_sub': SkyCoord(
            str(sz_row['sz_peak_PSsub_ra']), str(sz_row['sz_peak_PSsub_dec']),
            unit=(u.hourangle, u.deg),
        ),
        'sz_before': SkyCoord(
            str(sz_row['sz_peak_ra']), str(sz_row['sz_peak_dec']), unit=(u.hourangle, u.deg)
        ),
        'mc1': SkyCoord(
            float(mc1_row['MC1_new_center_ra']), float(mc1_row['MC1_new_center_dec']), unit='deg'
        ),
    }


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


def draw_sz_contours(ax, contours, negative_only):
    """Draw the saved SZ contour segments: positive levels solid, negative dashed."""
    for segment in np.unique(contours['segment']):
        vertices = contours[contours['segment'] == segment]
        if negative_only and vertices['level'][0] >= 0:
            continue
        ax.plot(
            vertices['ra_deg'],
            vertices['dec_deg'],
            transform=ax.get_transform('world'),
            color='red',
            linestyle='dashed' if vertices['level'][0] < 0 else 'solid',
            linewidth=1.2,
            zorder=2.5,
        )


def draw_centers(ax, centers):
    """Plot every center marker and return the matching legend handles."""
    handles = []
    for key, (label, color, marker, unfilled) in MARKERS.items():
        coord = centers[key]
        # Line-only markers ('x', '+') take their color from `color`; the rest are outlines
        kwargs = {'facecolor': 'none', 'edgecolor': color} if unfilled else {'color': color}
        ax.scatter(
            coord.ra.deg,
            coord.dec.deg,
            transform=ax.get_transform('world'),
            s=MARKER_SIZE,
            marker=marker,
            linewidths=MARKER_LINEWIDTH,
            zorder=5,
            **kwargs,
        )
        handles.append(Line2D(
            [], [], linestyle='none', marker=marker, markersize=np.sqrt(MARKER_SIZE),
            markeredgewidth=MARKER_LINEWIDTH, markeredgecolor=color,
            markerfacecolor='none', label=label,
        ))
    return handles


def plot_galaxies_ICM_centers(version):
    """Build the figure for a key of VERSIONS and save it to OUTPUT_DIR."""
    contours_name, negative_only, output_name = VERSIONS[version]
    output_path = OUTPUT_DIR / output_name
    members = Table.read(PHOTZ_PATH)
    specz = Table.read(SPECZ_PATH)
    ra, dec, sizes = get_photz_sources(members)
    centers = load_centers()
    sz_contours = Table.read(SZ_CONTOURS_DIR / contours_name)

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
    draw_sz_contours(img.ax, sz_contours, negative_only)

    # Open spec-z stars: good quality violet, poor quality (Q == 1) salmon, BCG yellow
    is_bcg = np.asarray(specz['BCG'], dtype=bool)
    good, poor = split_by_quality(specz[~is_bcg])
    for sources, color in ((good, SPECZ_GOOD_COLOR), (poor, SPECZ_POOR_COLOR),
                           (specz[is_bcg], BCG_COLOR)):
        img.show_markers(
            np.asarray(sources['RA'], dtype=float),
            np.asarray(sources['Dec'], dtype=float),
            coords_frame='world',
            s=SPECZ_STAR_SIZE,
            marker='*',
            facecolor='none',
            edgecolor=color,
            linewidth=1,
            zorder=3,
        )

    handles = [Line2D(
        [], [], linestyle='none', marker='*', markersize=np.sqrt(SPECZ_STAR_SIZE) * 1.5,
        markeredgewidth=1, markeredgecolor='black', markerfacecolor='none', label='Specz',
    )]
    handles += draw_centers(img.ax, centers)

    # Density colorbar on the right of the panel
    density_cax = figure.add_axes(
        fig_rect(LEFT + PANEL + CBAR_GAP, BOTTOM, CBAR_THICKNESS, PANEL)
    )
    density_bar = figure.colorbar(contour, cax=density_cax, orientation='vertical')
    density_bar.set_label('IntPz Surface Density', labelpad=8)

    # Legend of all marked points, to the right of the density colorbar
    legend_x = LEFT + PANEL + CBAR_GAP + CBAR_THICKNESS + LEGEND_GAP
    figure.legend(
        handles=handles,
        loc='center left',
        bbox_to_anchor=(legend_x / FIGSIZE[0], (BOTTOM + PANEL / 2) / FIGSIZE[1]),
        frameon=True,
        labelspacing=1.0,
        borderpad=0.8,
    )

    add_scale_bar(img.ax, proj_plane_pixel_scales(img._wcs)[0])

    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {output_path}')


if __name__ == '__main__':
    for version in VERSIONS:
        plot_galaxies_ICM_centers(version)
