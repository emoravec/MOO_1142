"""
Two-panel (2.5' radius) IntPz galaxy density map with INT_PZ >= 0.2 photz sources, with spec-z
members filled and colored by velocity (the right panel of plot_members_galdens_velocity.py).

Left panel ("Good Q"): good quality spec-z members only, colored by delta_v_pec_nonrel_biweight.
Right panel ("BCG"): all spec-z members (good as stars, poor Q == 1 as triangles), colored by
delta_v_pec_nonrel_BCG.
Each panel has its own velocity colorbar underneath; the density colorbar is right of the right panel.

Usage: python plot_members_galdens_velocity_variations.py
"""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.cm import ScalarMappable
from matplotlib.colors import SymLogNorm

from plot_members_galdens_velocity import (
    BASE,
    DENSITY_PATH,
    PHOTZ_PATH,
    SPECZ_PATHS,
    STAR_SIZE_RANGE,
    TRIANGLE_SIZE_RANGE,
    VELOCITY_CMAP,
    VELOCITY_LINTHRESH,
    VELOCITY_RANGE,
    VELOCITY_TICKS,
    add_scale_bar,
    get_photz_sources,
    make_density_panel,
    split_by_quality,
)

GOODQ_PATH = BASE / 'members/specz/pyrostat/MOO_1142+1527.speczs.goodQ.members.fits'
OUTPUT_PATH = BASE / 'members/plots/velocity/spatial/pdfs/MOO_1142_galdens_velocity_goodQ_BCG.pdf'

# Figure layout in inches; the panels are square so the fields are not distorted
PANEL = 4.0
LEFT_PANEL_X = 0.9
RIGHT_PANEL_X = 5.7
BOTTOM = 1.3
TOP = 0.5
RIGHT_MARGIN = 1.1
FIGSIZE = (RIGHT_PANEL_X + PANEL + RIGHT_MARGIN, BOTTOM + PANEL + TOP)
CBAR_THICKNESS = 0.16
CBAR_Y = 0.45
CBAR_GAP = 0.2


def fig_rect(x, y, width, height):
    """Convert a rectangle given in inches to figure fractions."""
    return [x / FIGSIZE[0], y / FIGSIZE[1], width / FIGSIZE[0], height / FIGSIZE[1]]


def add_velocity_markers(img, panels, column, norm):
    """Filled markers colored by `column`, one (sources, marker, size range) entry per group."""
    for sources, marker, (size_min, size_max) in panels:
        delta_v = np.asarray(sources[column], dtype=float)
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
        )


def add_velocity_colorbar(figure, x, norm):
    """Horizontal velocity colorbar underneath the panel starting at x (inches)."""
    cax = figure.add_axes(fig_rect(x, CBAR_Y, PANEL, CBAR_THICKNESS))
    bar = figure.colorbar(
        ScalarMappable(norm=norm, cmap=VELOCITY_CMAP), cax=cax, orientation='horizontal'
    )
    bar.set_ticks(VELOCITY_TICKS)
    bar.set_ticklabels([str(tick) for tick in VELOCITY_TICKS])
    bar.set_label(r'$\Delta v$ [km/s]', labelpad=4)


def plot_members_galdens_velocity_variations():
    """Build the two-panel figure and save it to OUTPUT_PATH."""
    members = Table.read(PHOTZ_PATH)
    specz = Table.read(SPECZ_PATHS['all'])
    goodq = Table.read(GOODQ_PATH)
    photz = get_photz_sources(members)

    with fits.open(DENSITY_PATH) as hdu:
        density_data, density_header = hdu[0].data, hdu[0].header
    density_hdu = fits.PrimaryHDU(data=density_data, header=density_header)

    figure = plt.figure(figsize=FIGSIZE)
    left_img, _ = make_density_panel(
        figure, fig_rect(LEFT_PANEL_X, BOTTOM, PANEL, PANEL), density_hdu, density_data, photz
    )
    right_img, contour = make_density_panel(
        figure, fig_rect(RIGHT_PANEL_X, BOTTOM, PANEL, PANEL), density_hdu, density_data, photz
    )

    norm = SymLogNorm(
        linthresh=VELOCITY_LINTHRESH, linscale=1, vmin=VELOCITY_RANGE[0], vmax=VELOCITY_RANGE[1]
    )

    # Left panel: good quality members only, all as stars colored by delta_v_pec_nonrel_biweight
    add_velocity_markers(left_img, [(goodq, '*', STAR_SIZE_RANGE)], 'delta_v_pec_nonrel_biweight', norm)

    # Right panel: every spec-z member (BCG included), colored by delta_v_pec_nonrel_BCG
    good, poor = split_by_quality(specz)
    add_velocity_markers(
        right_img,
        [(good, '*', STAR_SIZE_RANGE), (poor, '^', TRIANGLE_SIZE_RANGE)],
        'delta_v_pec_nonrel_BCG',
        norm,
    )

    left_img.ax.set_title('Good Q')
    right_img.ax.set_title('BCG')

    add_velocity_colorbar(figure, LEFT_PANEL_X, norm)
    add_velocity_colorbar(figure, RIGHT_PANEL_X, norm)

    # Density colorbar to the right of the right panel
    density_cax = figure.add_axes(
        fig_rect(RIGHT_PANEL_X + PANEL + CBAR_GAP, BOTTOM, CBAR_THICKNESS, PANEL)
    )
    density_bar = figure.colorbar(contour, cax=density_cax, orientation='vertical')
    density_bar.set_label('IntPz Surface Density', labelpad=8)

    # Scale bar on the left panel only (pixel scale taken from the map's WCS)
    add_scale_bar(left_img.ax, proj_plane_pixel_scales(left_img._wcs)[0])

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT_PATH, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {OUTPUT_PATH}')


if __name__ == '__main__':
    plot_members_galdens_velocity_variations()
