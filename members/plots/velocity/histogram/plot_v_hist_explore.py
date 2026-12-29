"""
Plots two-panel velocity histograms of cluster members.

Left panel: delta_v_pec_nonrel_biweight; right panel: delta_v_pec_nonrel_orig. Both use 500 km/s bins.
Runs for both the goodQ and the all members catalogs.

Based on members/specz/scripts/old/specz_velocity.py
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

from matplotlib.ticker import MultipleLocator
from astropy.table import Table
# -------------------------------------------------------------------------------------------- #
location = Path(__file__).resolve().parent
PYROSTAT = location.parents[2] / 'specz/pyrostat'

# (members file, output name stem, biweight reference redshift)
JOBS = [
    (PYROSTAT / 'MOO_1142+1527.speczs.goodQ.members.fits',
     'MOO_1142_members_good_hist', 1.1926),
    (PYROSTAT / 'MOO_1142+1527.speczs.all.members.fits',
     'MOO_1142_members_all_hist', 1.1937),
]

Z_ORIG = 1.189
MAJOR_TICK = 1000  # km/s
BIN_WIDTH = 500  # km/s; default, override with: python plot_v_hist_explore.py 200
# -------------------------------------------------------------------------------------------- #
def make_bins(bin_width, *arrays):
    """Bin edges in bin_width steps covering all arrays, aligned to multiples of bin_width."""
    vmin = min(a.min() for a in arrays)
    vmax = max(a.max() for a in arrays)
    lo = np.floor(vmin / bin_width) * bin_width
    hi = np.ceil(vmax / bin_width) * bin_width
    if hi == vmax:
        hi += bin_width  # numpy includes the right edge only in the last bin; keep max in its own bin
    return np.arange(lo, hi + bin_width, bin_width)


def plot_hist(members_file, stem, z_biweight, bin_width):
    """Make the two-panel delta_v histogram for one members catalog."""
    members = Table.read(members_file)
    panels = [('delta_v_pec_nonrel_biweight', f'Biweight z={z_biweight}'),
              ('delta_v_pec_nonrel_orig', f'Original z={Z_ORIG}')]
    data = {col: np.asarray(members[col], dtype=float) for col, _ in panels}
    bins = make_bins(bin_width, *data.values())

    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharex=True)
    for ax, (col, title) in zip(axes, panels):
        ax.hist(data[col], bins=bins, alpha=0.7, color='skyblue', edgecolor='black')
        ax.set_xlabel(r'$\Delta v$ (km/s)')
        ax.set_ylabel('N')
        ax.set_title(title)
        ax.tick_params(axis='x', which='both', direction='out')
        ax.xaxis.set_major_locator(MultipleLocator(MAJOR_TICK))
        ax.xaxis.set_minor_locator(MultipleLocator(bin_width))
        ax.grid(True, alpha=0.3)
    output_file = location / f'{stem}_bins={bin_width}kms.pdf'
    fig.tight_layout()
    fig.savefig(output_file, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'{members_file.name}: {len(members)} members -> {output_file}')


if __name__ == '__main__':
    bin_width = int(sys.argv[1]) if len(sys.argv) > 1 else BIN_WIDTH
    for job in JOBS:
        plot_hist(*job, bin_width)
