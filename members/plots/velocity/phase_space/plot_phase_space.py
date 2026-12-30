"""Phase-space diagrams of the good quality spec-z members of MOO J1142+1527.

Velocity offset (delta_v_pec_nonrel_biweight) against projected distance from the XMM Main or West
subcluster center. Distances are proper Mpc from Planck18 at the biweight redshift (Z_BIWT in the
catalog header), the same conversion used for D_Mpc_biweight in get_pyrostat_info.py. That column is
not used here because it is measured from the MC1 galaxy density center (centers/MC1_centers.csv).

Velocity error bars are c * (redshift error) / (1 + Z_BIWT).

Marker shapes: square = JWST, star = ground based, large yellow star = BCG (a JWST redshift).
Vertical lines: West (dashed) and Main (dash-dotted), one at zero and the other at the projected
Main-West separation. Distances have no direction, so a galaxy on the second line is not
necessarily near that subcluster.

The 'regions' plots are colored by the Main, West, North, and East circles. The circles, and the rule
that a galaxy in more than one goes to the nearest center, come from
../subgroups/velocity_subclusters_spatial.py.

Writes beside this script, for <center> = Main and West:
  MOO_1142_members_phase_space_<center>.pdf
  MOO_1142_members_phase_space_<center>_regions.pdf
  MOO_1142_members_phase_space_<center>_gap.pdf      the first plot with GAP_RANGE shaded gray

Usage: python plot_phase_space.py
"""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.cosmology import Planck18
from matplotlib.lines import Line2D

LOCATION = Path(__file__).resolve().parent
sys.path.insert(0, str(LOCATION.parent / 'subgroups'))
import velocity_subclusters_spatial as spatial  # noqa: E402

VELOCITY_COLUMN = 'delta_v_pec_nonrel_biweight'
# Facility: (marker, scatter size)
FACILITIES = {'JWST': ('s', 60), 'Ground': ('*', 150)}
MEMBER_COLOR = 'black'                               # when not coloring by region
BCG_SIZE = 480
REGION_COLORS = {'Main': 'magenta', 'West': 'limegreen', 'North': 'gold', 'East': 'cyan'}
NO_REGION_COLOR = 'lightgray'
GAP_RANGE = (-890, 440)                              # km/s, shaded in the gap plot
CENTER_LINESTYLES = {'West': '--', 'Main': '-.'}


def projected_distance(coords, center, redshift):
    """Proper projected distance in Mpc, using Planck18 at the given redshift."""
    separation = coords.separation(center).to(u.arcmin)
    return (separation * Planck18.kpc_proper_per_arcmin(redshift)).to_value(u.Mpc)


def velocity_errors(members):
    """Lower and upper velocity errors in km/s, from the redshift errors."""
    scale = const.c.to_value('km/s') / (1 + members.meta['Z_BIWT'])
    return scale * np.array([np.asarray(members[f'Spec-z_err_{side}'], dtype=float)
                             for side in ('lo', 'hi')])


def legend_marker(marker, size, color, label):
    """Legend entry matching a scatter marker."""
    return Line2D([], [], ls='none', marker=marker, markersize=np.sqrt(size), markerfacecolor=color,
                  markeredgecolor='black', markeredgewidth=0.7, label=label)


def plot_phase_space(reference, by_region=False, shade_gap=False):
    """Plot the members against distance from the reference ('Main' or 'West') XMM center.

    by_region colors the members by subgroup circle; shade_gap shades GAP_RANGE in gray.
    """
    members, coords = spatial.read_members()
    redshift = members.meta['Z_BIWT']
    circles = spatial.read_circles()
    centers = {name: center for name, center, _ in circles}
    distance = projected_distance(coords, centers[reference], redshift)
    velocity = np.asarray(members[VELOCITY_COLUMN], dtype=float)
    bcg = np.asarray(members['BCG'], dtype=bool)
    jwst = np.char.startswith(np.asarray(members['Source']).astype(str), 'J')
    facility_masks = {'JWST': jwst & ~bcg, 'Ground': ~jwst & ~bcg}

    fig, ax = plt.subplots(figsize=(8.5, 6.5))
    ax.errorbar(distance, velocity, velocity_errors(members), fmt='none', ecolor='gray',
                elinewidth=1, capsize=2, zorder=2)
    if shade_gap:
        ax.axhspan(*GAP_RANGE, color='lightgray', alpha=0.6, linewidth=0, zorder=0)
    ax.axhline(0, color='black', linewidth=0.8, linestyle=':', zorder=1)

    handles = [legend_marker('*', FACILITIES['Ground'][1], 'yellow', 'BCG')]
    if by_region:
        assigned = spatial.assign_to_circles(coords, circles)
        colors = np.full(len(members), NO_REGION_COLOR, dtype=object)
        for index, (name, _, _) in enumerate(circles):
            colors[assigned == index] = REGION_COLORS[name.capitalize()]
            count = np.sum(assigned == index)
            note = ', with BCG' if np.any(bcg & (assigned == index)) else ''
            handles.append(legend_marker('o', 60, REGION_COLORS[name.capitalize()],
                                         f'{name.capitalize()} ({count}{note})'))
        handles.append(legend_marker('o', 60, NO_REGION_COLOR, f'No region ({np.sum(assigned == -1)})'))
    for name, (marker, size) in FACILITIES.items():
        mask = facility_masks[name]
        ax.scatter(distance[mask], velocity[mask], marker=marker, s=size,
                   c=list(colors[mask]) if by_region else MEMBER_COLOR, edgecolor='black', linewidth=0.7,
                   zorder=3)
        handles.append(legend_marker(marker, size, 'white' if by_region else MEMBER_COLOR,
                                     f'{name} ({mask.sum()})'))
    ax.scatter(distance[bcg], velocity[bcg], marker='*', s=BCG_SIZE, color='yellow',
               edgecolor='black', linewidth=1.3, zorder=4)

    for name, linestyle in CENTER_LINESTYLES.items():
        position = projected_distance(centers[name], centers[reference], redshift)
        color = REGION_COLORS[name] if by_region else 'black'
        ax.axvline(position, color=color, linestyle=linestyle, linewidth=1.5, zorder=1)
        handles.append(Line2D([], [], color=color, linestyle=linestyle, linewidth=1.5,
                              label=f'{name} center'))

    ax.set_xlim(-0.04, 1.05 * distance.max())
    ax.set_xlabel(f'Projected Distance from {reference} (Mpc)')
    ax.set_ylabel('Velocity Offset (km/s)')
    ax.legend(handles=handles, loc='upper right')
    fig.tight_layout()
    suffix = ('_regions' if by_region else '') + ('_gap' if shade_gap else '')
    output_path = LOCATION / f'MOO_1142_members_phase_space_{reference}{suffix}.pdf'
    fig.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'{len(members)} members -> {output_path}')


if __name__ == '__main__':
    for by_region in (False, True):
        for reference in ('Main', 'West'):
            plot_phase_space(reference, by_region)
    for reference in ('Main', 'West'):
        plot_phase_space(reference, shade_gap=True)
