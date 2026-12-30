"""
Two one-panel (2' radius) IntPz galaxy density maps of MOO J1142+1527 with XMM X-ray contours and
the XMM main and west subcluster centers. One output also includes the north and east subgroup
regions. Running the script also writes spec-z member catalogs for all four circles. A galaxy inside
more than one circle is assigned only to the circle whose center is nearest, so no galaxy is counted
twice.

Shows INT_PZ >= 0.2 photz sources and the good quality (Q != 1) spec-z members as filled stars
colored by delta_v_pec_nonrel_biweight, with sizes growing with |delta_v|. The catalogs also contain
only good quality members. The X-ray contours are drawn above the density map and photz dots but
below the member markers.
The XMM centers (read from XMM_fit_paper_coords.csv) are marked with an X and enclosed by a circle
(radius set per center in XMM_CENTERS), both in the same color. The second figure reads the north
and east subgroup regions from their DS9 files and draws them as circles with plus markers at their
centers. The velocity colorbar is on top, the density colorbar on the right, and the center legend
to the right of the density colorbar.

velocity_subgroup_comparison.py imports the group definitions from here.

Usage: python velocity_subclusters_spatial.py
"""
import csv
from pathlib import Path
import re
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
SPECZ_PATH = BASE / 'members/specz/pyrostat/MOO_1142+1527.speczs.goodQ.members.fits'
XMM_PATH = BASE / 'xray/images/XMM/smoothed/XMM_comb-net-center_smoothed_10arcsec.fits'
XMM_COORDS_PATH = BASE / 'profile_fitting/XMM/XMM_fit_paper_coords.csv'
XMM_OUTPUT_PATH = (
    BASE / 'members/plots/velocity/subgroups/MOO_1142_velocity_xray_subclusters.pdf'
)
SUBGROUP_OUTPUT_PATH = BASE / 'members/plots/velocity/subgroups/MOO_1142_velocity_subgroups.pdf'

by_eye_center = SkyCoord('11:42:46.45 15:27:12.38', unit=(u.hourangle, u.deg))
RADIUS_ARCMIN = 2
SCALE_BAR_ARCSEC = 30

# XMM centers: (legend label, column prefix in XMM_COORDS_PATH, color, circle radius in arcsec)
XMM_CENTERS = (
    ('Main', 'main', 'magenta', 25),
    ('West', 'west', 'limegreen', 27),
)
CIRCLE_LINEWIDTH = 1.5
CENTER_MARKER_SIZE = 150
SUBGROUP_REGIONS = (
    (
        'North',
        'north',
        BASE / 'members/plots/velocity/subgroups/ds9_regions/MOO_1142_north_subgroup.reg',
    ),
    (
        'East',
        'east',
        BASE / 'members/plots/velocity/subgroups/ds9_regions/MOO_1142_east_subgroup.reg',
    ),
)
CATALOG_OUTPUT_DIR = BASE / 'members/plots/velocity/subgroups/catalogs'
DS9_CIRCLE_PATTERN = re.compile(
    r'^\s*(?:(?P<frame>fk5|icrs);)?circle\(\s*(?P<ra>[^,]+),\s*(?P<dec>[^,]+),'
    r'\s*(?P<radius>[\d.]+)"\s*\)\s*(?:#(?P<attributes>.*))?$',
    re.IGNORECASE,
)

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

# Marker areas for |delta_v| = 0 up to the colorbar limit
STAR_SIZE_RANGE = (100, 300)
VELOCITY_RANGE = (-4500, 4500)
VELOCITY_LINTHRESH = 350
VELOCITY_TICKS = [-4000, -1000, 0, 1000, 4000]
VELOCITY_CMAP = plt.get_cmap('RdBu_r')

# Figure layout in inches; the panel is square so the field is not distorted. The figure is wider
# than tall to leave room for the legend to the right of the density colorbar.
FIGSIZE = (11.2, 9.6)
PANEL = 8.0
BOTTOM = 0.55
LEFT = 0.9
CBAR_THICKNESS = 0.32
CBAR_GAP = 0.2
# Left edge of the legend, past the density colorbar and its tick labels and label
LEGEND_X = LEFT + PANEL + CBAR_GAP + CBAR_THICKNESS + 0.55
# -------------------------------------------------------------------------------------------- #
def fig_rect(x, y, width, height):
    """Convert a rectangle given in inches to figure fractions."""
    return [x / FIGSIZE[0], y / FIGSIZE[1], width / FIGSIZE[0], height / FIGSIZE[1]]


def read_xmm_centers():
    """XMM centers as SkyCoords, keyed by the column prefix in XMM_COORDS_PATH."""
    with open(XMM_COORDS_PATH, newline='') as file:
        row = next(csv.DictReader(file))
    return {
        prefix: SkyCoord(
            row[f'{prefix}_ra'].strip(), row[f'{prefix}_dec'].strip(),
            unit=(u.hourangle, u.deg),
        )
        for _, prefix, _, _ in XMM_CENTERS
    }


def read_ds9_circle(region_path):
    """Read one celestial DS9 circle, including its center, radius, and color."""
    lines = region_path.read_text(encoding='utf-8').splitlines()
    circle_lines = [line for line in lines if re.search(r'\bcircle\s*\(', line, re.IGNORECASE)]
    if len(circle_lines) != 1:
        raise ValueError(
            f'{region_path}: expected exactly one circle region, found {len(circle_lines)}'
        )

    match = DS9_CIRCLE_PATTERN.fullmatch(circle_lines[0])
    if match is None:
        raise ValueError(f'{region_path}: unsupported DS9 circle syntax')

    attributes = match.group('attributes') or ''
    color_match = re.search(r'\bcolor\s*=\s*([A-Za-z]+)', attributes, re.IGNORECASE)
    if color_match is None:
        color_match = re.search(
            r'\bcolor\s*=\s*([A-Za-z]+)',
            next((line for line in lines if line.lstrip().startswith('global ')), ''),
            re.IGNORECASE,
        )
    if color_match is None:
        raise ValueError(f'{region_path}: no circle or global color specified')

    frame = (match.group('frame') or 'fk5').lower()
    center = SkyCoord(
        match.group('ra').strip(),
        match.group('dec').strip(),
        unit=(u.hourangle, u.deg),
        frame=frame,
    ).icrs
    return center, float(match.group('radius')), color_match.group(1).lower()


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


def draw_subgroup_regions(img):
    """Draw subgroup DS9 circles and plus markers; return their legend handles."""
    handles = []
    for label, _, region_path in SUBGROUP_REGIONS:
        center, radius_arcsec, color = read_ds9_circle(region_path)
        if color == 'yellow':
            color = 'gold'
        img.show_circles(
            center.ra.deg, center.dec.deg, radius_arcsec / 3600,
            coords_frame='world', edgecolor=color, facecolor='none',
            linewidth=CIRCLE_LINEWIDTH, linestyle='solid', zorder=4,
        )
        img.show_markers(
            center.ra.deg, center.dec.deg, coords_frame='world', marker='+',
            s=CENTER_MARKER_SIZE, c=color, linewidth=CIRCLE_LINEWIDTH, zorder=6,
        )
        handles.append(
            Line2D(
                [], [], marker='+', linestyle='none', color=color,
                markersize=np.sqrt(CENTER_MARKER_SIZE), markeredgewidth=CIRCLE_LINEWIDTH,
                label=label,
            )
        )
    return handles


def draw_xmm_centers(img, figure, additional_handles=()):
    """X and circle at each XMM center, with a legend right of the panel."""
    centers = read_xmm_centers()
    handles = []
    for label, prefix, color, radius_arcsec in XMM_CENTERS:
        center = centers[prefix]
        img.show_circles(
            center.ra.deg, center.dec.deg, radius_arcsec / 3600,
            coords_frame='world', edgecolor=color, facecolor='none',
            linewidth=CIRCLE_LINEWIDTH, linestyle='solid', zorder=4,
        )
        img.show_markers(
            center.ra.deg, center.dec.deg, coords_frame='world', marker='x',
            s=CENTER_MARKER_SIZE, c=color, linewidth=CIRCLE_LINEWIDTH, zorder=5,
        )
        handles.append(
            Line2D(
                [], [], marker='x', linestyle='none', color=color,
                markersize=np.sqrt(CENTER_MARKER_SIZE), markeredgewidth=CIRCLE_LINEWIDTH,
                label=label,
            )
        )
    figure.legend(
        handles=handles + list(additional_handles),
        loc='center left',
        bbox_to_anchor=(LEGEND_X / FIGSIZE[0], (BOTTOM + PANEL / 2) / FIGSIZE[1]),
        frameon=True,
        edgecolor='black',
        fancybox=False,
    )


def read_members():
    """Good quality spec-z members and their sky positions."""
    specz = Table.read(SPECZ_PATH)
    coords = SkyCoord(
        np.asarray(specz['RA'], dtype=float) * u.deg,
        np.asarray(specz['Dec'], dtype=float) * u.deg,
    )
    return specz, coords


def read_circles():
    """(name, center, radius in arcsec) for the Main, West, north, and east circles."""
    xmm_centers = read_xmm_centers()
    circles = [
        (label, xmm_centers[prefix], radius_arcsec)
        for label, prefix, _, radius_arcsec in XMM_CENTERS
    ]
    for _, direction, region_path in SUBGROUP_REGIONS:
        center, radius_arcsec, _ = read_ds9_circle(region_path)
        circles.append((direction, center, radius_arcsec))
    return circles


def assign_to_circles(coords, circles):
    """Index of each galaxy's circle, or -1 if it is in none.

    A galaxy inside several circles goes to the one with the nearest center.
    """
    separation = np.array([coords.separation(center).arcsec for _, center, _ in circles])
    radii = np.array([radius for _, _, radius in circles])[:, None]
    separation[separation > radii] = np.inf
    return np.where(np.isfinite(separation.min(axis=0)), separation.argmin(axis=0), -1)


def write_subgroup_catalogs():
    """Write the good quality spec-z members assigned to each XMM or DS9 subgroup circle."""
    specz, source_coords = read_members()
    circles = read_circles()
    assigned = assign_to_circles(source_coords, circles)

    CATALOG_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for index, (direction, _, radius_arcsec) in enumerate(circles):
        subgroup_specz = specz[assigned == index]
        output_path = CATALOG_OUTPUT_DIR / f'MOO_1142_{direction}_speczs.fits'
        subgroup_specz.write(output_path, overwrite=True)
        print(f'Wrote {len(subgroup_specz)} rows to {output_path}')
        if len(subgroup_specz):
            mean_redshift = f'{np.mean(np.asarray(subgroup_specz["Spec-z"], dtype=float)):.5f}'
            mean_velocity = (
                f'{np.mean(np.asarray(subgroup_specz["delta_v_pec_nonrel_biweight"], dtype=float)):.1f}'
            )
        else:
            mean_redshift = mean_velocity = 'n/a'
        summary_rows.append((direction, radius_arcsec, len(subgroup_specz), mean_redshift, mean_velocity))

    print('\nSubgroup spec-z summary:')
    print(
        f'{"Subgroup":<14} {"Radius (arcsec)":>15} {"N spec-z":>8} '
        f'{"Mean Spec-z":>12} {"Mean delta_v_pec_nonrel_biweight (km/s)":>40}'
    )
    for direction, radius_arcsec, count, mean_redshift, mean_velocity in summary_rows:
        print(
            f'{direction:<14} {radius_arcsec:>15.1f} {count:>8d} '
            f'{mean_redshift:>12} {mean_velocity:>40}'
        )


def plot_velocity_subclusters(include_subgroups=False):
    """Build one figure, optionally including the two DS9 subgroup regions."""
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

    # Filled stars colored by delta_v_pec_nonrel_biweight, drawn above the X-ray contours
    norm = SymLogNorm(
        linthresh=VELOCITY_LINTHRESH, linscale=1, vmin=VELOCITY_RANGE[0], vmax=VELOCITY_RANGE[1]
    )
    delta_v = np.asarray(specz['delta_v_pec_nonrel_biweight'], dtype=float)
    # Marker area grows linearly with |delta_v|, reaching the maximum at the colorbar limit
    size_min, size_max = STAR_SIZE_RANGE
    fraction = np.clip(np.abs(delta_v) / VELOCITY_RANGE[1], 0, 1)
    img.show_markers(
        np.asarray(specz['RA'], dtype=float),
        np.asarray(specz['Dec'], dtype=float),
        coords_frame='world',
        s=size_min + (size_max - size_min) * fraction,
        marker='*',
        facecolor=VELOCITY_CMAP(norm(delta_v)),
        edgecolor='black',
        linewidth=0.5,
        zorder=3,
    )

    subgroup_handles = draw_subgroup_regions(img) if include_subgroups else ()
    draw_xmm_centers(img, figure, subgroup_handles)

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

    output_path = SUBGROUP_OUTPUT_PATH if include_subgroups else XMM_OUTPUT_PATH
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {output_path}')


if __name__ == '__main__':
    write_subgroup_catalogs()
    plot_velocity_subclusters()
    plot_velocity_subclusters(include_subgroups=True)
