"""
Color-magnitude diagrams (CMDs) of the MC1 photz catalog with the spec-z sources marked, to look
for regions of the CMD that the spec-zs have missed. All magnitudes are AB.

Each CMD in CMDS is made three times, as magnitude (y, brighter upward) vs color (x):
  1. all           : every photz source (no INT_PZ cut), with every spec-z source marked
  2. members.allQ  : photz sources with INT_PZ >= 0.2, with all spec-z members marked, plus the
                     spec-z non-members that have INT_PZ >= 0.2
  3. members.goodQ : same as 2 but using only good quality spec-zs. A source whose only spec-z is
                     poor is drawn as a photz source without a spec-z.

Photz sources without a spec-z are gray circles. In the members plots:
    0.2 <= INT_PZ < 0.3 : open, light gray
    INT_PZ >= 0.3       : filled, darker gray
Spec-z sources:
    color and shape : member = red circle, member with INT_PZ < 0.2 = red triangle,
                      BCG = larger gold circle outlined in black, non-member = blue diamond,
                      star = black star
    fill            : good quality (Q = 2, 3, A/B) = filled, poor quality (Q = 1) = open
    The one SDSS source has no Q value. It is drawn as good, as in the goodQ spec-z catalog.
Each source is in one class only, so the Member counts leave out the BCG and the members with
INT_PZ < 0.2. All of them are kept in the members plots, whatever their INT_PZ. The two members
plots of a CMD have the same axis limits.
The gray cross in the upper right of each plot is the median 1-sigma error of the plotted sources.

Only spec-z sources with a match in the MC1 photometry (specz-photz/02_do_specz_photz_cross_match.py)
can be plotted; the others have no magnitudes.

Usage: python plot_CMD_specz.py   (makes every plot)
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from astropy.table import Table

plt.rc('font', **{'family': 'serif', 'size': 12})
# -------------------------------------------------------------------------------------------- #
BASE = Path('/Users/emoravec/Documents/Research/MOO_1142')
PHOTZ_PATH = BASE / 'members/photz/MC1_cat/catalogs/MOO_1142+1527_photometry_mags.fits'
MATCHED_PATH = BASE / 'members/specz-photz/2026-12-31.MOO_1142+1527.specz.photz.fits'
MEMBERS_PATH = BASE / 'members/specz/pyrostat/MOO_1142+1527.speczs.all.members.fits'
OUTPUT_DIR = BASE / 'members/plots/photz_specz/CMD'

# (magnitude on y, color on x as (blue band, red band)); names are the mag_X catalog columns
CMDS = (
    ('ch2', ('ch1', 'ch2')),
    ('z', ('z', 'ch1')),
)
SAMPLES = ('all', 'members.allQ', 'members.goodQ')
BAND_LABELS = {'g': 'g', 'r': 'r', 'z': 'z', 'ch1': '[3.6]', 'ch2': '[4.5]'}

INT_PZ_MIN, INT_PZ_FILLED = 0.2, 0.3
SIZE_PHOTZ = 35
LIGHT_GRAY, DARK_GRAY = '0.68', '0.55'
MEMBER_COLOR = '#d62839'
LOW_MEMBER = rf'Member IntPz $<$ {INT_PZ_MIN}'
# spec-z class -> (marker, size, color). The order puts good above poor in the 4-column legend.
SPECZ_STYLES = {
    'Member': ('o', 60, MEMBER_COLOR),
    LOW_MEMBER: ('^', 80, MEMBER_COLOR),
    'Non-member': ('D', 45, '#2a78d6'),
    'BCG': ('o', 130, 'gold'),
    'Star': ('*', 120, 'black'),
}
MEMBER_CLASSES = ('Member', LOW_MEMBER, 'BCG')
FIGSIZE = (8, 6.5)
LABEL_SIZE = 16  # axis labels
# -------------------------------------------------------------------------------------------- #
def column(catalog, name):
    """Catalog column as a plain float array (masked values become NaN)."""
    return np.asarray(np.ma.filled(catalog[name], np.nan), dtype=float)


def text(catalog, name):
    """Catalog column as an array of stripped strings (masked values become '')."""
    return np.char.strip(np.asarray(np.ma.filled(catalog[name].astype(str), '')).astype(str))


def padded_limits(values, padding=0.08):
    """Minimum and maximum of values, widened on each side by padding times their range."""
    low, high = values.min(), values.max()
    return low - padding * (high - low), high + padding * (high - low)


def load_sources():
    """The photz catalog and, for each of its rows, the spec-z class ('' if none) and poor flag."""
    photz = Table.read(PHOTZ_PATH)
    matched = Table.read(MATCHED_PATH)
    member_ids = text(Table.read(MEMBERS_PATH), 'ID')

    # Row in the photz catalog of each spec-z source
    row_of = {gal_id: row for row, gal_id in enumerate(text(photz, 'GAL_ID'))}
    if len(row_of) != len(photz):
        raise ValueError('GAL_ID is not unique in the photz catalog')
    rows = [row_of[gal_id] for gal_id in text(matched, 'GAL_ID')]

    matched_class = np.where(np.isin(text(matched, 'ID'), member_ids), 'Member', 'Non-member').astype(object)
    low_int_pz = column(matched, 'INT_PZ') < INT_PZ_MIN
    matched_class[(matched_class == 'Member') & low_int_pz] = LOW_MEMBER
    matched_class[np.asarray(matched['BCG'], dtype=bool)] = 'BCG'
    matched_class[np.char.lower(text(matched, 'Type')) == 'star'] = 'Star'

    specz_class = np.full(len(photz), '', dtype=object)
    specz_class[rows] = matched_class
    poor = np.zeros(len(photz), dtype=bool)
    poor[rows] = np.isin(text(matched, 'Q'), ('1', '1.0'))
    return photz, specz_class, poor


def plot_cmd(photz, specz_class, poor, mag_band, color_bands, sample):
    """Make and save one CMD for one of the SAMPLES."""
    blue, red = color_bands
    mag = column(photz, f'mag_{mag_band}')
    color = column(photz, f'mag_{blue}') - column(photz, f'mag_{red}')
    mag_err = column(photz, f'mag_{mag_band}_err')
    color_err = np.hypot(column(photz, f'mag_{blue}_err'), column(photz, f'mag_{red}_err'))
    int_pz = column(photz, 'INT_PZ')

    # Sources that set the axis limits, so that both members plots of a CMD have the same ones
    in_view = np.isfinite(mag) & np.isfinite(color)
    if sample != 'all':
        in_view &= (int_pz >= INT_PZ_MIN) | np.isin(specz_class.astype(str), MEMBER_CLASSES)

    if sample == 'members.goodQ':
        specz_class = np.where(poor, '', specz_class)  # ignore the poor spec-zs
    no_specz = specz_class == ''
    plotted = np.isfinite(mag) & np.isfinite(color)
    if sample != 'all':
        plotted &= (int_pz >= INT_PZ_MIN) | np.isin(specz_class.astype(str), MEMBER_CLASSES)

    # (legend label, selection, marker, size, facecolor, edgecolor), in drawing order
    if sample == 'all':
        groups = [('Photz (all IntPz), no spec-z', no_specz, 'o', SIZE_PHOTZ, LIGHT_GRAY, LIGHT_GRAY)]
    else:
        high = int_pz >= INT_PZ_FILLED
        no_label = 'no good spec-z' if sample == 'members.goodQ' else 'no spec-z'
        groups = [
            (rf'{INT_PZ_MIN} $\leq$ IntPz $<$ {INT_PZ_FILLED}, {no_label}', no_specz & ~high,
             'o', SIZE_PHOTZ, 'none', LIGHT_GRAY),
            (rf'IntPz $\geq$ {INT_PZ_FILLED}, {no_label}', no_specz & high,
             'o', SIZE_PHOTZ, DARK_GRAY, DARK_GRAY),
        ]
    n_photz_groups = len(groups)
    for label, (marker, size, hue) in SPECZ_STYLES.items():
        in_class = specz_class == label
        groups.append((f'{label}, good', in_class & ~poor, marker, size, hue, hue))
        groups.append((f'{label}, poor', in_class & poor, marker, size, 'none', hue))

    fig, ax = plt.subplots(figsize=FIGSIZE)
    photz_handles, specz_handles = [], []
    print(f'\n{mag_band} vs {blue}-{red}, {sample}: {plotted.sum()} sources')
    for i, (label, in_group, marker, size, face, edge) in enumerate(groups):
        use = plotted & in_group
        if not use.any():
            continue
        is_specz = i >= n_photz_groups
        # Filled spec-z markers get a thin white outline so that overlapping ones stay separate
        outline, width = edge, 1.5 if is_specz else 1.0
        if label.startswith('BCG'):
            outline = 'black'
        elif is_specz and face != 'none':
            outline, width = 'white', 0.6
        ax.scatter(color[use], mag[use], s=size, marker=marker, facecolors=face,
                   edgecolors=outline, linewidths=width, zorder=3 + 0.1 * i)
        handle = Line2D([], [], ls='none', marker=marker, markersize=np.sqrt(size), mfc=face,
                        mec=outline, mew=width, label=f'{label} ({use.sum()})')
        (specz_handles if is_specz else photz_handles).append(handle)
        print(f'  {label}: {use.sum()}')

    # Legends above the plot: photz sources on the top row, spec-z sources below
    style = dict(loc='lower center', fontsize=10, frameon=False, handletextpad=0.3,
                 columnspacing=1.2)
    n_columns = min(len(specz_handles), 4)
    n_rows = int(np.ceil(len(specz_handles) / n_columns))
    photz_legend = ax.legend(handles=photz_handles, ncol=len(photz_handles),
                             bbox_to_anchor=(0.5, 1.0 + 0.04 * n_rows), **style)
    ax.add_artist(photz_legend)
    photz_legend.set_clip_on(False)  # otherwise bbox_inches='tight' crops this row off
    ax.legend(handles=specz_handles, ncol=n_columns, bbox_to_anchor=(0.5, 0.995), **style)

    # Median error, drawn at its true length in the upper right corner
    x_low, x_high = padded_limits(color[in_view])
    y_bright, y_faint = padded_limits(mag[in_view])
    x_err, y_err = np.median(color_err[plotted]), np.median(mag_err[plotted])
    ax.errorbar(x_high - 0.04 * (x_high - x_low) - x_err,
                y_bright + 0.04 * (y_faint - y_bright) + y_err,
                xerr=x_err, yerr=y_err, color='gray', lw=1.2, capsize=2)
    ax.set_xlim(x_low, x_high)
    ax.set_ylim(y_faint, y_bright)  # inverted so that brighter sources are at the top

    ax.set_xlabel(f'{BAND_LABELS[blue]} $-$ {BAND_LABELS[red]} (AB)', fontsize=LABEL_SIZE)
    ax.set_ylabel(f'{BAND_LABELS[mag_band]} (AB)', fontsize=LABEL_SIZE)
    ax.minorticks_on()
    ax.tick_params(which='both', direction='in', top=True, right=True)

    output_path = OUTPUT_DIR / f'MOO_1142.CMD.specz.{mag_band}_vs_{blue}-{red}.{sample}.pdf'
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)
    print(f'  -> {output_path}')


def main():
    photz, specz_class, poor = load_sources()
    for mag_band, color_bands in CMDS:
        for sample in SAMPLES:
            plot_cmd(photz, specz_class, poor, mag_band, color_bands, sample)


if __name__ == '__main__':
    main()
