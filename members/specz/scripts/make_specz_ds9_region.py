"""Write a DS9 region file for all Pyrostat spectroscopic members."""
from pathlib import Path

from astropy.table import Table

SPECZ_DIR = Path(__file__).resolve().parents[1]
INPUT_PATH = SPECZ_DIR / 'pyrostat' / 'MOO_1142+1527.speczs.all.members.fits'
OUTPUT_PATH = SPECZ_DIR / 'pyrostat' / 'speczs_ds9_regions.reg'


def is_q_one(value):
    """Return whether a FITS Q value represents exactly 1."""
    if isinstance(value, bytes):
        value = value.decode().strip()
    try:
        return float(value) == 1
    except (TypeError, ValueError):
        return False


def main():
    members = Table.read(INPUT_PATH)
    good_quality = []
    q_one = []

    for member in members:
        is_poor_quality = is_q_one(member['Q'])
        color = 'red' if is_poor_quality else 'green'
        region = (
            f'fk5;circle({member["RA"]:.8f},{member["Dec"]:.8f},1") '
            f'# color={color}'
        )
        (q_one if is_poor_quality else good_quality).append(region)

    lines = [
        '# Region file format: DS9 version 4.1',
        'global width=1',
        *good_quality,
        *q_one,
    ]
    OUTPUT_PATH.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(
        f'Wrote {len(good_quality) + len(q_one)} regions '
        f'({len(good_quality)} green, {len(q_one)} red) to {OUTPUT_PATH}'
    )


if __name__ == '__main__':
    main()
