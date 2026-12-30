"""
Same plot as MOO_1142.ch2.F814W.all.specz.core.pdf (see specz_images.py), plus the duplicate source
that was removed from the spec-z catalogs on 2026-12-29, shown as a green star. Also makes a 30"
wide close-up centered midway between the two sources of the pair:
    J114243.4p152706  Q = 2  z = 1.1900  Source = KG
Its duplicate J114243.3p152705 (Q = 3, z = 1.1947, Source = KG) is 1.44" away. It was kept in the
catalog, so it is one of the pink 'Ground' stars.

Usage: python specz_images_dup_pair2.py
"""
import numpy as np
from astropy.table import Table

# specz_images must come first: it makes the facility script importable
from specz_images import BASE, load_ch2, load_hst, plot_specz_images
from plot_photz_specz_members_facility import STAR_SIZE

# Last version of the full catalog that still has the duplicate
OLD_SPECZ_PATH = BASE / 'members/specz/old_catalogs/2026-11-12.MOO_1142+1527.speczs.all.fits'
DUPLICATE_ID = 'J114243.4p152706'
KEPT_ID = 'J114243.3p152705'
DUPLICATE_COLOR = 'green'
OUTPUT_NAME = 'MOO_1142.ch2.F814W.all.specz.{view}.dup_pair2.pdf'


def get_source(source_id):
    """The row of one source in the old catalog, as a table of length 1."""
    old_specz = Table.read(OLD_SPECZ_PATH)
    source = old_specz[np.char.strip(np.asarray(old_specz['ID']).astype(str)) == source_id]
    if len(source) != 1:
        raise ValueError(f'Expected exactly one {source_id} in {OLD_SPECZ_PATH}, found {len(source)}')
    return source


if __name__ == '__main__':
    duplicate, kept = get_source(DUPLICATE_ID), get_source(KEPT_ID)
    for source in (duplicate, kept):
        print(source['ID', 'RA', 'Dec', 'Spec-z', 'Source', 'Q'])
    pair_center = [float(duplicate[c][0] + kept[c][0]) / 2 for c in ('RA', 'Dec')]

    ch2, hst = load_ch2(), load_hst()
    for view in ('core', 'closeup'):
        plot_specz_images(
            'all', view, ch2, hst,
            extra_groups=[(duplicate, DUPLICATE_COLOR, '*', STAR_SIZE, 'Removed duplicate')],
            output_name=OUTPUT_NAME.format(view=view),
            center=pair_center,
        )
