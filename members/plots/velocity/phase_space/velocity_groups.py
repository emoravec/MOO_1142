"""Color two velocity groups near the XMM Main center in phase space and show them on the sky.

The groups were picked by eye from MOO_1142_members_phase_space_Main.pdf, after looking at the data.
Both contain good quality members within MAX_DISTANCE of the Main center, excluding the BCG:
  Positive velocity group:  0 to +2500 km/s (moving away from us relative to the cluster)
  Negative velocity group:  -2500 to 0 km/s (moving toward us relative to the cluster)
All other members are light gray, and the BCG is a yellow star.

The map has the same background as ../subgroups/velocity_subclusters_spatial.py: IntPz galaxy density,
INT_PZ >= 0.2 photz sources (black dots), XMM contours, and the 25" Main and 27" West circles. The
circles are black here, with the line styles used for the centers in the phase-space plot.

Writes beside this script:
  MOO_1142_velocity_groups_phase_space.pdf
  MOO_1142_velocity_groups_map.pdf

Usage: python velocity_groups.py
"""
import aplpy
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.lines import Line2D

import plot_phase_space as phase
from plot_phase_space import spatial

PHASE_PATH = phase.LOCATION / 'MOO_1142_velocity_groups_phase_space.pdf'
MAP_PATH = phase.LOCATION / 'MOO_1142_velocity_groups_map.pdf'

MAX_DISTANCE = 0.5                                    # Mpc from the XMM Main center
# Group: (lowest velocity, highest velocity, color), in km/s
GROUPS = {
    'Positive velocity group': (0, 2500, '#e8308c'),
    'Negative velocity group': (-2500, 0, '#2a78d6'),
}
OTHER_COLOR = 'lightgray'
MAP_SIZE_SCALE = 1.5                                  # map markers relative to the phase-space plot


def select_groups(distance, velocity, bcg):
    """Mask of the members in each group."""
    return {name: (distance < MAX_DISTANCE) & (velocity > low) & (velocity < high) & ~bcg
            for name, (low, high, _) in GROUPS.items()}


def marker_sets(members, groups):
    """(mask, marker, size, color) for every combination of group and facility, others first."""
    bcg = np.asarray(members['BCG'], dtype=bool)
    jwst = np.char.startswith(np.asarray(members['Source']).astype(str), 'J')
    other = ~np.any(list(groups.values()), axis=0) & ~bcg
    colored = [(other, OTHER_COLOR)] + [(mask, GROUPS[name][2]) for name, mask in groups.items()]
    return [(mask & (jwst if facility == 'JWST' else ~jwst), marker, size, color)
            for mask, color in colored for facility, (marker, size) in phase.FACILITIES.items()]


def legend_handles(members, groups, line_label='center'):
    """Legend entries shared by both figures; line_label says what the line styles mark."""
    star_size = phase.FACILITIES['Ground'][1]
    n_other = len(members) - 1 - sum(mask.sum() for mask in groups.values())
    handles = [phase.legend_marker('*', star_size, 'yellow', 'BCG')]
    handles += [phase.legend_marker('o', 60, GROUPS[name][2], f'{name} ({mask.sum()})')
                for name, mask in groups.items()]
    handles.append(phase.legend_marker('o', 60, OTHER_COLOR, f'Other members ({n_other})'))
    handles += [phase.legend_marker(marker, size, 'white', facility)
                for facility, (marker, size) in phase.FACILITIES.items()]
    handles += [Line2D([], [], color='black', linestyle=style, linewidth=1.5, label=f'{name} {line_label}')
                for name, style in phase.CENTER_LINESTYLES.items()]
    return handles


def plot_phase(members, centers, distance, velocity, groups):
    """Velocity against distance from Main, with the groups colored."""
    bcg = np.asarray(members['BCG'], dtype=bool)
    fig, ax = plt.subplots(figsize=(8.5, 6.5))
    ax.errorbar(distance, velocity, phase.velocity_errors(members), fmt='none', ecolor='gray',
                elinewidth=1, capsize=2, zorder=2)
    ax.axhline(0, color='black', linewidth=0.8, linestyle=':', zorder=1)
    for mask, marker, size, color in marker_sets(members, groups):
        ax.scatter(distance[mask], velocity[mask], marker=marker, s=size, color=color,
                   edgecolor='black', linewidth=0.7, zorder=3)
    ax.scatter(distance[bcg], velocity[bcg], marker='*', s=phase.BCG_SIZE, color='yellow',
               edgecolor='black', linewidth=1.3, zorder=4)
    for name, style in phase.CENTER_LINESTYLES.items():
        position = phase.projected_distance(centers[name], centers['Main'], members.meta['Z_BIWT'])
        ax.axvline(position, color='black', linestyle=style, linewidth=1.5, zorder=1)
    ax.set_xlim(-0.04, 1.05 * distance.max())
    ax.set_xlabel('Projected Distance from Main (Mpc)')
    ax.set_ylabel('Velocity Offset (km/s)')
    ax.legend(handles=legend_handles(members, groups), loc='upper right')
    fig.tight_layout()
    fig.savefig(PHASE_PATH, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_map(members, coords, circles, groups):
    """The groups on the galaxy density map with XMM contours."""
    with fits.open(spatial.DENSITY_PATH) as hdu:
        density = fits.PrimaryHDU(data=hdu[0].data, header=hdu[0].header)
    figure = plt.figure(figsize=spatial.FIGSIZE)
    img = aplpy.FITSFigure(data=density, figure=figure, subplot=spatial.fig_rect(
        spatial.LEFT, spatial.BOTTOM, spatial.PANEL, spatial.PANEL))
    img.recenter(x=spatial.by_eye_center.ra.deg, y=spatial.by_eye_center.dec.deg,
                 radius=spatial.RADIUS_ARCMIN / 60)
    img.show_contour(data=density, cmap=spatial.cmap, filled=True,
                     levels=spatial.build_density_levels(density.data))
    contour = img._layers['contour_set_1']
    contour.cmap.set_under('white')
    img.ax.tick_params(axis='both', which='both', direction='in', color='k')
    img.axis_labels.hide()
    ra, dec, sizes = spatial.get_photz_sources(Table.read(spatial.PHOTZ_PATH))
    img.show_markers(ra, dec, coords_frame='world', s=sizes, alpha=0.5, edgecolor='none',
                     facecolor='black')
    spatial.draw_xray_contours(img.ax, img._wcs, density.data.shape)

    for name, center, radius in circles:
        if name not in phase.CENTER_LINESTYLES:
            continue
        img.show_circles(center.ra.deg, center.dec.deg, radius / 3600, coords_frame='world',
                         edgecolor='black', facecolor='none', linewidth=2.2,
                         linestyle=phase.CENTER_LINESTYLES[name], zorder=4)
        img.show_markers(center.ra.deg, center.dec.deg, coords_frame='world', marker='x',
                         s=spatial.CENTER_MARKER_SIZE, c='black', linewidth=2.2, zorder=4)

    ra, dec = coords.ra.deg, coords.dec.deg
    for mask, marker, size, color in marker_sets(members, groups):
        if mask.any():
            # White outline so that the markers stand out from the density map
            img.show_markers(ra[mask], dec[mask], coords_frame='world', marker=marker,
                             s=size * MAP_SIZE_SCALE, facecolor='white', edgecolor='white',
                             linewidth=4, zorder=4.5)
            img.show_markers(ra[mask], dec[mask], coords_frame='world', marker=marker,
                             s=size * MAP_SIZE_SCALE, facecolor=color, edgecolor='black',
                             linewidth=0.8, zorder=5)
    bcg = np.asarray(members['BCG'], dtype=bool)
    img.show_markers(ra[bcg], dec[bcg], coords_frame='world', marker='*', s=phase.BCG_SIZE,
                     facecolor='yellow', edgecolor='black', linewidth=1.3, zorder=6)
    figure.legend(
        handles=legend_handles(members, groups, 'circle'), loc='center left', edgecolor='black', fancybox=False,
        bbox_to_anchor=(spatial.LEGEND_X / spatial.FIGSIZE[0],
                        (spatial.BOTTOM + spatial.PANEL / 2) / spatial.FIGSIZE[1]))
    density_cax = figure.add_axes(spatial.fig_rect(
        spatial.LEFT + spatial.PANEL + spatial.CBAR_GAP, spatial.BOTTOM, spatial.CBAR_THICKNESS,
        spatial.PANEL))
    figure.colorbar(contour, cax=density_cax).set_label('IntPz Surface Density', labelpad=8)
    spatial.add_scale_bar(img.ax, proj_plane_pixel_scales(img._wcs)[0])
    offset = coords.separation(spatial.by_eye_center).arcmin
    print(f'Members more than {spatial.RADIUS_ARCMIN}\' from the map center: '
          f'{list(members["ID"][offset > spatial.RADIUS_ARCMIN])}')
    figure.savefig(MAP_PATH, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)


def main():
    members, coords = spatial.read_members()
    circles = spatial.read_circles()
    centers = {name: center for name, center, _ in circles}
    distance = phase.projected_distance(coords, centers['Main'], members.meta['Z_BIWT'])
    velocity = np.asarray(members[phase.VELOCITY_COLUMN], dtype=float)
    groups = select_groups(distance, velocity, np.asarray(members['BCG'], dtype=bool))
    for name, mask in groups.items():
        print(f'\n{name}: {mask.sum()} members, mean {velocity[mask].mean():+.0f} km/s')
        for i in np.flatnonzero(mask):
            print(f'  {members["ID"][i]}  {distance[i]:.2f} Mpc  {velocity[i]:+.0f} km/s')
    plot_phase(members, centers, distance, velocity, groups)
    plot_map(members, coords, circles, groups)
    print(f'Saved {PHASE_PATH.name} and {MAP_PATH.name} to {phase.LOCATION}')


if __name__ == '__main__':
    main()
