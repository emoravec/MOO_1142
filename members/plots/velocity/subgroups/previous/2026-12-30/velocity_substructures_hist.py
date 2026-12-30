"""Plot subgroup velocity histograms and their means over all good quality members.

Run this script to write MOO_1142_velocity_subgroups_hist.pdf beside it.
Only good quality (Q != 1) members are used, so "all members" means all good quality members.
All histograms use common 200 km/s bins, with each subgroup drawn as a narrow bar side by
side within every bin; dashed lines mark subgroup means and a
black dotted line marks the all-members mean. Counts and means for all members and each
subgroup are printed to the terminal.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator

SUBGROUP_DIR = Path(__file__).resolve().parent
SPECZ_PATH = (
    SUBGROUP_DIR.parents[2] / 'specz/pyrostat/MOO_1142+1527.speczs.goodQ.members.fits'
)
CATALOG_DIR = SUBGROUP_DIR / 'catalogs'
OUTPUT_PATH = SUBGROUP_DIR / 'MOO_1142_velocity_subgroups_hist.pdf'
BIN_WIDTH = 200
AXIS_LABEL_SIZE = 18
SUBGROUP_STYLES = {
    'MOO_1142_Main_speczs.fits': ('Main', 'magenta'),
    'MOO_1142_West_speczs.fits': ('West', 'limegreen'),
    'MOO_1142_east_speczs.fits': ('East', 'cyan'),
    'MOO_1142_north_speczs.fits': ('North', 'gold'),
}
EXTRA_COLORS = ('tab:blue', 'tab:orange', 'tab:purple', 'tab:brown', 'tab:pink')


def read_column(catalog, path, column):
    """Return a numeric catalog column, rejecting masked or non-finite values."""
    values = np.ma.asarray(catalog[column], dtype=float).filled(np.nan)
    if not np.all(np.isfinite(values)):
        raise ValueError(f'{path}: {column} contains masked or non-finite values')
    return values


def main():
    paths = sorted(CATALOG_DIR.glob('*.fits'))
    if not paths:
        raise FileNotFoundError(f'No subgroup FITS catalogs found in {CATALOG_DIR}')

    ordered_paths = [CATALOG_DIR / name for name in SUBGROUP_STYLES if (CATALOG_DIR / name) in paths]
    ordered_paths.extend(path for path in paths if path.name not in SUBGROUP_STYLES)
    members_catalog = Table.read(SPECZ_PATH)
    members = read_column(members_catalog, SPECZ_PATH, 'delta_v_pec_nonrel_biweight')
    member_redshifts = read_column(members_catalog, SPECZ_PATH, 'Spec-z')
    if not len(members):
        raise ValueError(f'{SPECZ_PATH}: no members; mean velocity is undefined')
    subgroups = []
    extra_index = 0
    for path in ordered_paths:
        if path.name in SUBGROUP_STYLES:
            label, color = SUBGROUP_STYLES[path.name]
        else:
            label = path.stem
            color = EXTRA_COLORS[extra_index % len(EXTRA_COLORS)]
            extra_index += 1
        catalog = Table.read(path)
        velocities = read_column(catalog, path, 'delta_v_pec_nonrel_biweight')
        redshifts = read_column(catalog, path, 'Spec-z')
        subgroups.append((label, color, velocities, redshifts))

    print('\nSpec-z summary:')
    print(f'{"Group":<14} {"N spec-z":>8} {"Mean Spec-z":>12} '
          f'{"Mean delta_v_pec_nonrel_biweight (km/s)":>40}')
    print(f'{"All members":<14} {len(members):>8d} {np.mean(member_redshifts):>12.5f} '
          f'{np.mean(members):>40.1f}')
    for label, _, velocities, redshifts in subgroups:
        mean_redshift = f'{np.mean(redshifts):.5f}' if len(redshifts) else 'n/a'
        mean_velocity = f'{np.mean(velocities):.1f}' if len(velocities) else 'n/a'
        print(f'{label:<14} {len(velocities):>8d} {mean_redshift:>12} {mean_velocity:>40}')

    all_velocities = np.concatenate([members, *(velocities for _, _, velocities, _ in subgroups)])
    if not len(all_velocities):
        raise ValueError('All member and subgroup catalogs are empty; cannot determine bin edges')
    lo = np.floor(all_velocities.min() / BIN_WIDTH) * BIN_WIDTH
    hi = np.floor(all_velocities.max() / BIN_WIDTH) * BIN_WIDTH + BIN_WIDTH
    bins = np.arange(lo, hi + BIN_WIDTH, BIN_WIDTH)

    figure, axis = plt.subplots(figsize=(12, 6))
    axis.hist(members, bins=bins, color='gray', alpha=0.5, edgecolor='black', label='All members')
    axis.axvline(
        np.mean(members), color='black', linestyle=':', linewidth=1.5, label='All-members mean',
    )
    # Each bin is split into one narrow bar per subgroup so overlapping subgroups stay visible
    group_fraction = 0.9
    bar_width = BIN_WIDTH * group_fraction / len(subgroups)
    group_start = bins[:-1] + BIN_WIDTH * (1 - group_fraction) / 2
    for index, (label, color, velocities, _) in enumerate(subgroups):
        counts, _ = np.histogram(velocities, bins=bins)
        axis.bar(
            group_start + index * bar_width, counts, width=bar_width, align='edge',
            color=color, edgecolor='black', linewidth=0.8, label=label, zorder=3,
        )
        if len(velocities):
            axis.axvline(np.mean(velocities), color=color, linestyle='--', linewidth=1.5)
        else:
            print(f'{label}: no sources; mean velocity is undefined')

    axis.set_xlabel(r'$\Delta v_{\rm biweight}$ (km/s)', fontsize=AXIS_LABEL_SIZE)
    axis.set_ylabel('N', fontsize=AXIS_LABEL_SIZE)
    axis.xaxis.set_major_locator(MultipleLocator(1000))
    axis.xaxis.set_minor_locator(MultipleLocator(BIN_WIDTH))
    axis.yaxis.set_major_locator(MaxNLocator(integer=True))
    axis.grid(True, alpha=0.3)
    handles, labels = axis.get_legend_handles_labels()
    handles.append(Line2D([], [], color='black', linestyle='--'))
    labels.append('Subgroup mean')
    axis.legend(handles, labels)

    figure.tight_layout()
    figure.savefig(OUTPUT_PATH, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved velocity histogram with {len(subgroups)} subgroups to {OUTPUT_PATH}')


if __name__ == '__main__':
    main()
