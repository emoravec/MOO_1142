"""
Two-panel (2.5' radius) IntPz galaxy density map with INT_PZ >= 0.2 photz sources and spec-z members.

Left panel: spec-z members as open stars, good quality (Q != 1) in violet and poor quality (Q == 1)
in salmon, as in plot_photz_specz_members.py.
Right panel: the same members filled and colored by delta_v_pec_nonrel_biweight; good quality as stars and
poor quality as triangles.

Usage: python plot_members_galdens_velocity.py
The field of view is set by RADIUS_ARCMIN (comment/uncomment the options below); the radius is
appended to the output filename, e.g. _R2p5am.pdf.
"""
from pathlib import Path
import sys

import aplpy
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.cm import ScalarMappable
from matplotlib.colors import SymLogNorm

# Reuse the helpers and settings of the photz/spec-z plot so both figures stay consistent
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'photz_specz'))
from plot_photz_specz_members import (  # noqa: E402
    BASE,
    DENSITY_PATH,
    PHOTZ_PATH,
    SPECZ_PATHS,
    STAR_SIZE,
    add_scale_bar as draw_scale_bar,
    build_density_levels,
    by_eye_center,
    cmap,
    get_photz_sources,
    split_by_quality,
)

# Field of view (radius of each panel in arcmin) and scale bar length (arcsec); uncomment one.
# The radius is appended to the output filename (e.g. _R2p5am).
# 5.5' radius contains every spec-z member
# RADIUS_ARCMIN, SCALE_BAR_ARCSEC = 5.5, 60
RADIUS_ARCMIN, SCALE_BAR_ARCSEC = 2.5, 30
RADIUS_TAG = f'{RADIUS_ARCMIN:g}'.replace('.', 'p')
OUTPUT_PATH = BASE / (
    f'members/plots/velocity/spatial/pdfs/MOO_1142_galdens_specz_members_velocity_R{RADIUS_TAG}am.pdf'
)

# Right-panel marker areas for |delta_v| = 0 up to the colorbar limit (triangles look larger
# than stars at equal area, so their range is smaller)
STAR_SIZE_RANGE = (100, 300)
TRIANGLE_SIZE_RANGE = (50, 150)
VELOCITY_RANGE = (-4500, 4500)
VELOCITY_LINTHRESH = 350
VELOCITY_TICKS = [-4000, -1000, 0, 1000, 4000]
VELOCITY_CMAP = plt.get_cmap('RdBu_r')

# Figure layout in inches; the panels are square so the fields are not distorted
FIGSIZE = (9.9, 5.6)
PANEL = 4.0
BOTTOM = 0.55
LEFT_PANEL_X = 0.9
RIGHT_PANEL_X = 5.7
CBAR_THICKNESS = 0.16
CBAR_GAP = 0.2
# -------------------------------------------------------------------------------------------- #
def add_scale_bar(ax, pixel_scale):
    """Scale bar of SCALE_BAR_ARCSEC, which follows the chosen field of view."""
    draw_scale_bar(ax, pixel_scale, SCALE_BAR_ARCSEC)


def fig_rect(x, y, width, height):
    """Convert a rectangle given in inches to figure fractions."""
    return [x / FIGSIZE[0], y / FIGSIZE[1], width / FIGSIZE[0], height / FIGSIZE[1]]


def make_density_panel(figure, rect, density_hdu, density_data, photz):
    """Density contours and photz dots in one panel, zoomed on the cluster center."""
    density_img = aplpy.FITSFigure(data=density_hdu, figure=figure, subplot=rect)
    density_img.recenter(
        x=by_eye_center[0],
        y=by_eye_center[1],
        radius=RADIUS_ARCMIN / 60,
    )
    density_img.show_contour(
        data=density_hdu,
        cmap=cmap,
        filled=True,
        levels=build_density_levels(density_data),
    )
    # Values below the lowest level are drawn white; ticks point inward
    contour = density_img._layers['contour_set_1']
    contour.cmap.set_under('white')
    density_img.ax.tick_params(axis='both', which='both', direction='in', color='k')
    density_img.axis_labels.hide()

    ra, dec, sizes = photz
    density_img.show_markers(
        ra, dec, coords_frame='world', s=sizes, alpha=0.5, edgecolor='none', facecolor='black'
    )
    return density_img, contour


def plot_members_galdens_velocity():
    """Build the two-panel figure and save it to OUTPUT_PATH."""
    members = Table.read(PHOTZ_PATH)
    specz = Table.read(SPECZ_PATHS['all'])
    photz = get_photz_sources(members)

    with fits.open(DENSITY_PATH) as hdu:
        density_data, density_header = hdu[0].data, hdu[0].header
    density_hdu = fits.PrimaryHDU(data=density_data, header=density_header)

    figure = plt.figure(figsize=FIGSIZE)
    left_img, contour = make_density_panel(
        figure, fig_rect(LEFT_PANEL_X, BOTTOM, PANEL, PANEL), density_hdu, density_data, photz
    )
    right_img, _ = make_density_panel(
        figure, fig_rect(RIGHT_PANEL_X, BOTTOM, PANEL, PANEL), density_hdu, density_data, photz
    )

    # Every spec-z member (BCG included) split into good quality and poor quality (Q == 1)
    good, poor = split_by_quality(specz)

    # Left panel: open stars, good quality in violet and poor quality in salmon, BCG in yellow
    # drawn last so it stays on top
    is_bcg = np.asarray(specz['BCG'], dtype=bool)
    left_good, left_poor = split_by_quality(specz[~is_bcg])
    for sources, color in ((left_good, 'violet'), (left_poor, 'salmon'), (specz[is_bcg], 'yellow')):
        left_img.show_markers(
            np.asarray(sources['RA'], dtype=float),
            np.asarray(sources['Dec'], dtype=float),
            coords_frame='world',
            s=STAR_SIZE,
            marker='*',
            facecolor='none',
            edgecolor=color,
            linewidth=1,
        )

    # Right panel: filled markers colored by delta_v_pec_nonrel_biweight (stars good, triangles poor)
    norm = SymLogNorm(
        linthresh=VELOCITY_LINTHRESH, linscale=1, vmin=VELOCITY_RANGE[0], vmax=VELOCITY_RANGE[1]
    )
    for sources, marker, (size_min, size_max) in (
        (good, '*', STAR_SIZE_RANGE),
        (poor, '^', TRIANGLE_SIZE_RANGE),
    ):
        delta_v = np.asarray(sources['delta_v_pec_nonrel_biweight'], dtype=float)
        # Marker area grows linearly with |delta_v|, reaching the maximum at the colorbar limit
        fraction = np.clip(np.abs(delta_v) / VELOCITY_RANGE[1], 0, 1)
        right_img.show_markers(
            np.asarray(sources['RA'], dtype=float),
            np.asarray(sources['Dec'], dtype=float),
            coords_frame='world',
            s=size_min + (size_max - size_min) * fraction,
            marker=marker,
            facecolor=VELOCITY_CMAP(norm(delta_v)),
            edgecolor='black',
            linewidth=0.5,
        )

    # Density colorbar on top of the left panel
    density_cax = figure.add_axes(
        fig_rect(LEFT_PANEL_X, BOTTOM + PANEL + CBAR_GAP, PANEL, CBAR_THICKNESS)
    )
    density_bar = figure.colorbar(contour, cax=density_cax, orientation='horizontal')
    density_cax.xaxis.set_ticks_position('top')
    density_cax.xaxis.set_label_position('top')
    density_bar.set_label('IntPz Surface Density', labelpad=8)

    # Velocity colorbar on top of the right panel
    velocity_cax = figure.add_axes(
        fig_rect(RIGHT_PANEL_X, BOTTOM + PANEL + CBAR_GAP, PANEL, CBAR_THICKNESS)
    )
    velocity_bar = figure.colorbar(
        ScalarMappable(norm=norm, cmap=VELOCITY_CMAP), cax=velocity_cax, orientation='horizontal'
    )
    velocity_bar.set_ticks(VELOCITY_TICKS)
    velocity_bar.set_ticklabels([str(tick) for tick in VELOCITY_TICKS])
    velocity_cax.xaxis.set_ticks_position('top')
    velocity_cax.xaxis.set_label_position('top')
    velocity_bar.set_label(r'$\Delta v$ [km/s]', labelpad=8)

    # Scale bar on the left panel only (pixel scale taken from the map's WCS)
    add_scale_bar(left_img.ax, proj_plane_pixel_scales(left_img._wcs)[0])

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT_PATH, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {OUTPUT_PATH}')


if __name__ == '__main__':
    plot_members_galdens_velocity()
