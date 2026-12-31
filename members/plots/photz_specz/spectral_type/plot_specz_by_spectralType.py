"""
Plot the INT_PZ galaxy density map with INT_PZ >= 0.2 photz sources (sized by INT_PZ) and the
spec-z sources with a spectral type (Type not 'NA' or '-') as open markers by Type:
    A    -> red circle
    E    -> blue square
    A+E  -> purple diamond
    star -> black star
The legend gives the number of sources without a type, which are not plotted.
Four plots are made:
    'all'             : every spec-z source with a Type
    'members'         : only the spec-z cluster members with a Type
    'all_quality'     : 'all' with the same shapes and colors, but filled for good quality
                        (Q = 2 or 3) and open for poor quality (Q = 1); photz dots are gray
    'members_quality' : 'members' with quality shown in the same way

Usage: python plot_specz_by_spectralType.py [all|members|all_quality|members_quality]
       (no argument makes every plot)
"""
from pathlib import Path
import sys

import aplpy
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D

# Shared settings and helpers (also sets the font and warning filters) from the folder above
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_specz_all import (  # noqa: E402
    BASE,
    DENSITY_PATH,
    FIGSIZE,
    PHOTZ_PATH,
    RADIUS_ARCMIN,
    SPECZ_PATH,
    add_scale_bar,
    build_density_levels,
    by_eye_center,
    cmap,
    get_photz_sources,
)
# -------------------------------------------------------------------------------------------- #
OUTPUT_DIR = BASE / 'members/plots/photz_specz/spectral_type'
SPECZ_PATHS = {
    'all': SPECZ_PATH,
    'members': BASE / 'members/specz/pyrostat/MOO_1142+1527.speczs.all.members.fits',
}
OUTPUT_NAMES = {
    'all': 'MOO_1142.speczs.all.spectralType.pdf',
    'members': 'MOO_1142.speczs.members.spectralType.pdf',
    'all_quality': 'MOO_1142.speczs.all.spectralType.quality.pdf',
    'members_quality': 'MOO_1142.speczs.members.spectralType.quality.pdf',
}
# Type values that mean no spectral type; these sources are not plotted
NO_TYPE = ('NA', '-')
# Type -> (marker, size, color, legend label), in drawing order
TYPE_STYLES = {
    'star': ('*', 110, 'black', 'Star'),
    'E': ('s', 65, 'blue', 'E'),
    'A': ('o', 75, 'red', 'A'),
    'A+E': ('D', 60, 'purple', 'A+E'),
}
# Quality -> (Q values, fill opacity, legend label) for the quality plots, in drawing order.
# Open markers (opacity 0) are drawn last so the filled ones do not cover them.
QUALITY_STYLES = {
    'good': ((2, 3), 0.6, 'good (Q = 2, 3)'),
    'poor': ((1,), 0, 'poor (Q = 1)'),
}
# Photz dot styles; in the quality plots the dots are light gray with a thin outline, so they stay
# behind the filled markers but still show up on the dark center of the density map
PHOTZ_STYLE = {'facecolor': 'black', 'edgecolor': 'none', 'alpha': 0.5}
PHOTZ_STYLE_QUALITY = {'facecolor': 'lightgray', 'edgecolor': 'black', 'linewidth': 0.5, 'alpha': 0.6}
LINEWIDTH = 1.3
# -------------------------------------------------------------------------------------------- #
def get_types(specz):
    """The Type column as plain, stripped strings."""
    return np.char.strip(np.asarray(specz['Type']).astype(str))


def get_marker_groups(specz):
    """Open marker groups by Type, as (sources, marker, size, color, facecolor, legend label)."""
    types = get_types(specz)
    return [
        (specz[types == spectral_type], marker, size, color, 'none', label)
        for spectral_type, (marker, size, color, label) in TYPE_STYLES.items()
    ]


def get_quality_marker_groups(specz):
    """Marker groups by Type, filled or open by quality, in the format of get_marker_groups."""
    types = get_types(specz)
    # Q is stored as a string column ('1.0', '2.0', '3.0'); anything else stops with an error
    q = np.asarray(specz['Q']).astype(str).astype(float)
    known = [value for q_values, _, _ in QUALITY_STYLES.values() for value in q_values]
    if not np.all(np.isin(q, known)):
        raise ValueError(f'Q values without a style in QUALITY_STYLES: {sorted(set(q) - set(known))}')
    return [
        (specz[(types == spectral_type) & np.isin(q, q_values)], marker, size, color,
         to_rgba(color, opacity), f'{label}, {quality_label}')
        for q_values, opacity, quality_label in QUALITY_STYLES.values()
        for spectral_type, (marker, size, color, label) in TYPE_STYLES.items()
    ]


def plot_specz_by_spectral_type(plot_name='all'):
    """
    Plot the IntPz density map with INT_PZ >= INT_PZ_MIN photz sources and the spec-z sources with
    a spectral type, marked by Type (see TYPE_STYLES), then save a PDF. Sources whose Type is in
    NO_TYPE are left out and counted in the legend. plot_name='all' uses every spec-z source;
    plot_name='members' uses only the cluster members. The '_quality' versions also
    fill the good quality markers and leave the poor quality ones open (see QUALITY_STYLES).
    """
    if plot_name not in OUTPUT_NAMES:
        raise ValueError(f"plot_name must be one of {list(OUTPUT_NAMES)}, got {plot_name!r}")
    by_quality = plot_name.endswith('_quality')
    sample = plot_name.removesuffix('_quality')

    # Read the catalogs and keep only the spec-z sources with a Type
    members = Table.read(PHOTZ_PATH)
    specz = Table.read(SPECZ_PATHS[sample])
    has_type = ~np.isin(get_types(specz), NO_TYPE)
    n_not_plotted = int(np.sum(~has_type))
    specz = specz[has_type]
    types = get_types(specz)
    # Stop rather than silently leave out a Type that has no marker assigned
    unknown = set(types) - set(TYPE_STYLES)
    if unknown:
        raise ValueError(f'No marker style in TYPE_STYLES for Type(s): {sorted(unknown)}')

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

    # Likely photz members as semi-transparent dots, larger for higher INT_PZ
    ra, dec, sizes = get_photz_sources(members)
    density_img.show_markers(
        ra, dec, coords_frame='world', s=sizes, **(PHOTZ_STYLE_QUALITY if by_quality else PHOTZ_STYLE)
    )

    # Spec-z sources; the legend uses proxy handles since aplpy draws the markers
    print(f'{plot_name}: {len(specz)} spec-z sources with a Type, {n_not_plotted} without (not plotted)')
    groups = get_quality_marker_groups(specz) if by_quality else get_marker_groups(specz)
    legend_handles = []
    for sources, marker, size, color, facecolor, label in groups:
        if not len(sources):
            continue
        print(f'  {label}: {len(sources)}')
        density_img.show_markers(
            np.asarray(sources['RA'], dtype=float),
            np.asarray(sources['Dec'], dtype=float),
            coords_frame='world',
            s=size,
            marker=marker,
            facecolor=facecolor,
            edgecolor=color,
            linewidth=LINEWIDTH,
        )
        legend_handles.append(Line2D(
            [], [], marker=marker, linestyle='none', markersize=np.sqrt(size),
            markerfacecolor=facecolor, markeredgecolor=color, markeredgewidth=LINEWIDTH, label=label,
        ))
    # Text-only legend entry for the sources left out
    legend_handles.append(Line2D([], [], linestyle='none', label=f'No type (not plotted): {n_not_plotted}'))
    density_img.ax.legend(handles=legend_handles, loc='upper right', framealpha=0.9)

    # Drop the RA/Dec axis titles and add the scale bar (pixel scale taken from the map's WCS)
    density_img.axis_labels.hide()
    add_scale_bar(density_img.ax, proj_plane_pixel_scales(density_img._wcs)[0])

    # Save the PDF named for this plot
    output_path = OUTPUT_DIR / OUTPUT_NAMES[plot_name]
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {output_path}')


if __name__ == '__main__':
    # Make the plots given on the command line, or all of them when none are given
    for name in sys.argv[1:] or OUTPUT_NAMES:
        plot_specz_by_spectral_type(plot_name=name)
