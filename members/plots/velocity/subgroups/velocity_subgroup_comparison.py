"""Compare member velocities near the Main and West X-ray clumps for three ways of grouping galaxies.

Versions (good quality members only; no galaxy is ever in two groups):
  1. Nearest center, all members: every member goes to the nearer XMM center.
  2. Nearest center, inner 1': as version 1, but only members within 1' of the Main center.
  3. Circles: members inside the Main, West, North, and East circles. A member in more than one
     circle goes to the one with the nearest center.

Group centers, circles, and the assignment rule come from velocity_subclusters_spatial.py.

Writes beside this script:
  MOO_1142_subgroup_versions_map.pdf         which galaxies are in each group
  MOO_1142_subgroup_versions_velocities.pdf  every velocity, with means and medians (no bins)
and prints the same values as Markdown tables.

Usage: python velocity_subgroup_comparison.py
"""
from pathlib import Path
import warnings

import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.visualization.wcsaxes import SphericalCircle
from astropy.wcs import WCS, FITSFixedWarning
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.lines import Line2D

import velocity_subclusters_spatial as spatial

warnings.filterwarnings('ignore', category=FITSFixedWarning)

HERE = Path(__file__).resolve().parent
MAP_PATH = HERE / 'MOO_1142_subgroup_versions_map.pdf'
VELOCITY_PATH = HERE / 'MOO_1142_subgroup_versions_velocities.pdf'
VELOCITY_COLUMN = 'delta_v_pec_nonrel_biweight'
INNER_RADIUS = 60                                    # arcsec from the Main center, version 2
COLORS = {'Main': 'magenta', 'West': 'limegreen', 'North': 'gold', 'East': 'cyan', 'All': 'gray'}
N_RANDOM = 100000                                    # shuffles and bootstrap samples
SEED = 1142


def build_versions(coords):
    """List of (title, {group name: mask}) for the three versions."""
    circles = spatial.read_circles()
    centers = {name: center for name, center, _ in circles}
    to_main = coords.separation(centers['Main']).arcsec
    west = coords.separation(centers['West']).arcsec < to_main
    inner = to_main < INNER_RADIUS
    assigned = spatial.assign_to_circles(coords, circles)
    return [
        ('Nearest center, all members', {'Main': ~west, 'West': west}),
        ("Nearest center, within 1' of Main", {'Main': ~west & inner, 'West': west & inner}),
        ('Circles', {name.capitalize(): assigned == i for i, (name, _, _) in enumerate(circles)}),
    ]


def compare_west_main(west, main, rng):
    """West minus Main for the mean and median: value, bootstrap 95% range, and permutation p."""
    both = np.concatenate([west, main])
    shuffled = rng.permuted(np.tile(both, (N_RANDOM, 1)), axis=1)
    west_boot = rng.choice(west, (N_RANDOM, len(west)))
    main_boot = rng.choice(main, (N_RANDOM, len(main)))
    result = {}
    for name, center in (('mean', np.mean), ('median', np.median)):
        value = center(west) - center(main)
        null = center(shuffled[:, :len(west)], axis=1) - center(shuffled[:, len(west):], axis=1)
        p = (1 + np.sum(np.abs(null) >= abs(value) - 1e-9)) / (1 + N_RANDOM)
        low, high = np.quantile(center(west_boot, axis=1) - center(main_boot, axis=1), [.025, .975])
        result[name] = dict(value=value, low=low, high=high, p=p)
    return result


def print_tables(velocities, versions, comparisons):
    """Print Markdown tables of the group values and the West minus Main differences."""
    lines = ['# Subgroup velocities, MOO J1142+1527', '',
             f'Good quality members, `{VELOCITY_COLUMN}`, in km/s.', '', '## Each group', '',
             '| Version | Group | N | Mean | Median |', '|---|---|---|---|---|']
    rows = [('All members', 'All', velocities)]
    rows += [(title, name, velocities[mask]) for title, groups in versions
             for name, mask in groups.items()]
    for title, name, v in rows:
        lines.append(f'| {title} | {name} | {len(v)} | {np.mean(v):+.0f} | {np.median(v):+.0f} |')
    lines += ['', '## West minus Main', '',
              '| Version | N West / Main | Statistic | West - Main | Bootstrap 95% range | p |',
              '|---|---|---|---|---|---|']
    for (title, groups), comparison in zip(versions, comparisons):
        for name, c in comparison.items():
            lines.append(f'| {title} | {groups["West"].sum()} / {groups["Main"].sum()} | {name} | '
                         f'{c["value"]:+.0f} | {c["low"]:+.0f} to {c["high"]:+.0f} | {c["p"]:.2f} |')
    lines += ['', 'p is from a two-sided permutation test (velocities shuffled among the West and Main '
              'galaxies). The ranges are only rough for the circles, where Main has 4 galaxies.', '']
    print('\n'.join(lines))


def plot_velocities(velocities, versions, comparisons):
    """Every galaxy as a dot, with group means and medians, and the West minus Main differences."""
    fig, (ax, ax_diff) = plt.subplots(
        1, 2, figsize=(14, 7.5), width_ratios=[2.3, 1], layout='constrained')
    blocks = [('All members', {'All': np.ones(len(velocities), bool)})] + versions
    y, ticks, labels = 0, [], []
    for index, (title, groups) in enumerate(blocks):
        ax.text(-3950, y - 0.62, title, fontweight='bold', va='center')
        top = y
        for name, mask in groups.items():
            v = np.sort(velocities[mask])
            # Step close neighbors up and down so that they do not hide each other
            offset = np.array([-0.13, 0.05, 0.2])[np.arange(len(v)) % 3]
            ax.scatter(v, y + offset, s=60, color=COLORS[name], edgecolor='black', lw=0.6,
                       alpha=0.85, zorder=2)
            ax.plot([np.median(v)] * 2, [y - 0.36, y + 0.36], color='black', lw=3, zorder=3)
            ax.plot(np.mean(v), y, 'D', color='white', mec='black', mew=1.8, ms=10, zorder=4)
            ticks.append(y)
            labels.append(f'{name} ({len(v)})')
            y += 1
        if index:
            middle = (ticks[-1] + top) / 2
            for shift, marker, (kind, c) in zip((-0.2, 0.2), 'Ds', comparisons[index - 1].items()):
                ax_diff.errorbar(c['value'], middle + shift, fmt=marker, color='black', ms=9, capsize=4,
                                 mfc='white' if kind == 'mean' else 'black', mew=1.6,
                                 xerr=[[c['value'] - c['low']], [c['high'] - c['value']]])
                ax_diff.annotate(f'{kind}: {c["value"]:+.0f}, p = {c["p"]:.2f}', (c['value'], middle + shift),
                                 (0, 10 if shift < 0 else -18), textcoords='offset points', ha='center')
            ax_diff.text(0.02, top - 0.62, title, fontweight='bold', va='center',
                         transform=ax_diff.get_yaxis_transform())
        y += 0.9
    ax.set_yticks(ticks, labels)
    for a in (ax, ax_diff):
        a.set_ylim(y - 1.2, -1.1)
        a.axvline(0, color='gray', lw=1, ls=':', zorder=0)
        a.spines[['top', 'right']].set_visible(False)
    ax.set_xlim(-4000, 4000)
    ax_diff.set_yticks([])
    ax.set_xlabel(r'$\Delta v_{\rm biweight}$ (km/s)')
    ax_diff.set_xlabel('West minus Main (km/s)')
    ax.set_title('Every galaxy, with no bins')
    ax_diff.set_title('West minus Main, with 95 percent ranges')
    ax.legend(handles=[
        Line2D([], [], marker='D', color='white', mec='black', mew=1.8, ms=9, ls='none', label='Mean'),
        Line2D([], [], color='black', lw=3, label='Median')], loc='upper right', ncols=2)
    fig.savefig(VELOCITY_PATH, dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_maps(coords, versions):
    """One panel per version. Stars are colored by group; galaxies in no group are open."""
    circles = spatial.read_circles()
    centers = {name.capitalize(): center for name, center, _ in circles}
    with fits.open(spatial.DENSITY_PATH) as hdu:
        density, wcs = hdu[0].data, WCS(hdu[0].header).celestial
    scale = proj_plane_pixel_scales(wcs)[0] * 3600                     # arcsec per pixel
    # The line equally far from both X-ray centers, along which the nearest center changes
    angle = centers['Main'].position_angle(centers['West'])
    middle = centers['Main'].directional_offset_by(
        angle, centers['Main'].separation(centers['West']) / 2)
    border = [middle.directional_offset_by(angle + side * u.deg, 400 * u.arcsec) for side in (-90, 90)]

    fig = plt.figure(figsize=(19, 7))
    # Version 1 needs a wider field to include every member
    for index, ((title, groups), radius) in enumerate(zip(versions, (225, 85, 85))):
        ax = fig.add_subplot(1, 3, index + 1, projection=wcs)
        ax.set_aspect('equal')
        x0, y0 = wcs.world_to_pixel(middle)
        ax.set_xlim(x0 - radius / scale, x0 + radius / scale)
        ax.set_ylim(y0 - radius / scale, y0 + radius / scale)
        ax.contourf(density, levels=spatial.build_density_levels(density), cmap='Greys', alpha=0.45,
                    zorder=0)
        spatial.draw_xray_contours(ax, wcs, density.shape)
        sky = dict(transform=ax.get_transform('icrs'))
        if index < 2:
            ax.plot([b.ra.deg for b in border], [b.dec.deg for b in border], color='black', ls='--',
                    lw=1.8, zorder=4, scalex=False, scaley=False, **sky)
        if index == 1:
            ax.add_patch(SphericalCircle(centers['Main'], INNER_RADIUS * u.arcsec, ec='black', fc='none',
                                         lw=1.8, zorder=4, **sky))
        if index == 2:
            for name, center, size in circles:
                ax.add_patch(SphericalCircle(center, size * u.arcsec, ec=COLORS[name.capitalize()],
                                             fc='none', lw=2.5, zorder=4, **sky))
        unused = ~np.any(list(groups.values()), axis=0)
        if unused.any():
            ax.scatter(coords.ra.deg[unused], coords.dec.deg[unused], marker='*', s=130, fc='white',
                       ec='black', lw=0.9, zorder=5, **sky)
        for name, mask in groups.items():
            ax.scatter(coords.ra.deg[mask], coords.dec.deg[mask], marker='*', s=210, color=COLORS[name],
                       ec='black', lw=0.9, zorder=6, label=f'{name} ({mask.sum()})', **sky)
            ax.scatter(centers[name].ra.deg, centers[name].dec.deg, marker='X', s=420, color=COLORS[name],
                       ec='black', lw=1.3, zorder=4.5, **sky)
        handles, _ = ax.get_legend_handles_labels()
        if unused.any():
            handles.append(Line2D([], [], marker='*', ls='none', mfc='white', mec='black', ms=11,
                                  label=f'Not used ({unused.sum()})'))
        ax.legend(handles=handles, loc='upper right', framealpha=0.95)
        ax.set_title(f'{index + 1}. {title}')
        ax.set_xlabel(' ')
        ax.set_ylabel(' ')
        ax.coords[0].set_ticks(number=4)
        spatial.add_scale_bar(ax, scale / 3600)
    fig.savefig(MAP_PATH, dpi=300, bbox_inches='tight')
    plt.close(fig)


def main():
    specz, coords = spatial.read_members()
    velocities = np.asarray(specz[VELOCITY_COLUMN], dtype=float)
    versions = build_versions(coords)
    rng = np.random.default_rng(SEED)
    comparisons = [compare_west_main(velocities[g['West']], velocities[g['Main']], rng)
                   for _, g in versions]
    print_tables(velocities, versions, comparisons)
    plot_velocities(velocities, versions, comparisons)
    plot_maps(coords, versions)
    print(f'Saved {MAP_PATH.name} and {VELOCITY_PATH.name} to {HERE}')


if __name__ == '__main__':
    main()
