"""
Color-magnitude diagrams (CMDs) of the good quality spec-z members and the INT_PZ >= 0.3 photz
sources, marking which ones lie inside the Main and West subcluster circles. All magnitudes are AB.

Color = position on the sky, with the circle colors of the velocity/subgroups maps:
    Main = magenta, West = green, in neither circle = gray
Marker = type of source:
    large star outlined in black : good quality spec-z member (any INT_PZ)
    small filled circle          : INT_PZ >= 0.3 without a good quality spec-z (poor ones, Q = 1,
                                   are ignored)
    small open circle            : INT_PZ >= 0.3, but a good quality spec-z says it is not a member
The BCG has a black ring around it.
The gray cross in the upper right of each plot is the median 1-sigma error of the plotted sources.

The circle centers and radii, and the rule that a source in both circles goes to the nearer center,
come from velocity/subgroups/velocity_subclusters_spatial.py. Spec-z members are placed by their
spec-z position, as in the subgroup catalogs, and the other sources by their photz position. Spec-z
members with no match in the MC1 photometry have no magnitudes and cannot be plotted; the number in
each region is printed.

Usage: python plot_CMD_specz_spatial.py   (makes both plots)
"""
import sys

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

import plot_CMD_specz as cmd
sys.path.insert(0, str(cmd.BASE / 'members/plots/velocity/subgroups'))
import velocity_subclusters_spatial as spatial

plt.rc('font', **{'family': 'serif', 'size': 12})
# -------------------------------------------------------------------------------------------- #
INT_PZ_MIN = 0.3
REGIONS = ('Main', 'West')
ELSEWHERE = 'Elsewhere'
# Drawing order; the subcluster sources go on top
REGION_COLORS = {ELSEWHERE: '0.65', 'West': 'limegreen', 'Main': 'magenta'}
SIZE_PHOTZ, SIZE_MEMBER, SIZE_BCG_RING = 40, 190, 420
# -------------------------------------------------------------------------------------------- #
def get_regions(coords):
    """'Main', 'West' or ELSEWHERE for each position."""
    circles = [circle for circle in spatial.read_circles() if circle[0] in REGIONS]
    names = np.array([name for name, _, _ in circles] + [ELSEWHERE])
    return names[spatial.assign_to_circles(coords, circles)]  # -1 (no circle) is ELSEWHERE


def load_sources():
    """The photz catalog with, for each row, its region and masks for the three source types."""
    photz, specz_class, poor = cmd.load_sources()
    regions = get_regions(SkyCoord(cmd.column(photz, 'GAL_RA') * u.deg,
                                   cmd.column(photz, 'GAL_DEC') * u.deg))
    has_good = (specz_class != '') & ~poor
    member = has_good & np.isin(specz_class.astype(str), cmd.MEMBER_CLASSES)
    high = cmd.column(photz, 'INT_PZ') >= INT_PZ_MIN

    # Members use the region of their spec-z position
    specz, coords = spatial.read_members()
    specz_regions = get_regions(coords)
    region_of = dict(zip(cmd.text(specz, 'ID'), specz_regions))
    matched = Table.read(cmd.MATCHED_PATH)
    id_of = dict(zip(cmd.text(matched, 'GAL_ID'), cmd.text(matched, 'ID')))
    gal_ids = cmd.text(photz, 'GAL_ID')
    for row in np.flatnonzero(member):
        regions[row] = region_of[id_of[gal_ids[row]]]

    for name in REGION_COLORS:
        total, plotted = np.sum(specz_regions == name), np.sum(member & (regions == name))
        print(f'{name}: {plotted} of {total} good spec-z members have photometry')
    types = {'member': member, 'photz': high & ~has_good, 'non-member': high & has_good & ~member}
    return photz, regions, types, specz_class == 'BCG'


def plot_cmd(photz, regions, types, is_bcg, mag_band, color_bands):
    """Make and save one CMD."""
    blue, red = color_bands
    mag = cmd.column(photz, f'mag_{mag_band}')
    color = cmd.column(photz, f'mag_{blue}') - cmd.column(photz, f'mag_{red}')
    mag_err = cmd.column(photz, f'mag_{mag_band}_err')
    color_err = np.hypot(cmd.column(photz, f'mag_{blue}_err'), cmd.column(photz, f'mag_{red}_err'))
    finite = np.isfinite(mag) & np.isfinite(color)
    plotted = finite & np.any(list(types.values()), axis=0)

    fig, ax = plt.subplots(figsize=cmd.FIGSIZE)
    print(f'\n{mag_band} vs {blue}-{red}: {plotted.sum()} sources')
    handles = {}
    for i, (region, hue) in enumerate(REGION_COLORS.items()):
        # source type -> (legend label, marker, size, facecolor, edgecolor, linewidth, zorder)
        styles = {
            'member': ('spec-z member', '*', SIZE_MEMBER, hue, 'black', 0.8, 5),
            'photz': (rf'IntPz $\geq$ {INT_PZ_MIN}', 'o', SIZE_PHOTZ, hue, hue, 1.2, 3),
            'non-member': (rf'IntPz $\geq$ {INT_PZ_MIN}, spec-z non-member', 'o', SIZE_PHOTZ,
                           'none', hue, 1.2, 3),
        }
        for kind, (label, marker, size, face, edge, width, zorder) in styles.items():
            use = finite & types[kind] & (regions == region)
            print(f'  {region}, {kind}: {use.sum()}')
            ax.scatter(color[use], mag[use], s=size, marker=marker, facecolors=face,
                       edgecolors=edge, linewidths=width, zorder=zorder + 0.1 * i)
            handles[region, kind] = Line2D(
                [], [], ls='none', marker=marker, markersize=np.sqrt(size), mfc=face, mec=edge,
                mew=width, label=f'{region} {label} ({use.sum()})')
    ax.scatter(color[is_bcg], mag[is_bcg], s=SIZE_BCG_RING, facecolors='none', edgecolors='black',
               linewidths=1.3, zorder=6)
    bcg_handle = Line2D([], [], ls='none', marker='o', markersize=13, mfc='none', mec='black',
                        mew=1.3, label='BCG')

    # Legend above the plot: one column per region, one row per source type
    columns = [handles[region, kind] for region in (*REGIONS, ELSEWHERE)
               for kind in ('member', 'photz', 'non-member')]
    legend = ax.legend(handles=columns, ncol=3, loc='lower center', bbox_to_anchor=(0.5, 0.995),
                       fontsize=9, frameon=False, handletextpad=0.3, columnspacing=1.0)
    ax.add_artist(legend)
    legend.set_clip_on(False)  # otherwise bbox_inches='tight' crops it off
    ax.legend(handles=[bcg_handle], loc='upper left', fontsize=10, frameon=False,
              handletextpad=0.3)

    # Median error, drawn at its true length in the upper right corner
    x_low, x_high = cmd.padded_limits(color[plotted])
    y_bright, y_faint = cmd.padded_limits(mag[plotted])
    x_err, y_err = np.median(color_err[plotted]), np.median(mag_err[plotted])
    ax.errorbar(x_high - 0.04 * (x_high - x_low) - x_err,
                y_bright + 0.04 * (y_faint - y_bright) + y_err,
                xerr=x_err, yerr=y_err, color='gray', lw=1.2, capsize=2)
    ax.set_xlim(x_low, x_high)
    ax.set_ylim(y_faint, y_bright)  # inverted so that brighter sources are at the top

    ax.set_xlabel(f'{cmd.BAND_LABELS[blue]} $-$ {cmd.BAND_LABELS[red]} (AB)',
                  fontsize=cmd.LABEL_SIZE)
    ax.set_ylabel(f'{cmd.BAND_LABELS[mag_band]} (AB)', fontsize=cmd.LABEL_SIZE)
    ax.minorticks_on()
    ax.tick_params(which='both', direction='in', top=True, right=True)

    output_path = cmd.OUTPUT_DIR / f'MOO_1142.CMD.specz.{mag_band}_vs_{blue}-{red}.spatial.pdf'
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)
    print(f'  -> {output_path}')


def main():
    photz, regions, types, is_bcg = load_sources()
    for mag_band, color_bands in cmd.CMDS:
        plot_cmd(photz, regions, types, is_bcg, mag_band, color_bands)


if __name__ == '__main__':
    main()
