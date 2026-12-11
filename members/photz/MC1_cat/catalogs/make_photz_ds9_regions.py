"""Write a DS9 region file for photometric sources with INT_PZ >= 0.2."""
from pathlib import Path

import numpy as np
from astropy.table import Table

CATALOG_DIR = Path(__file__).resolve().parent
INPUT_PATH = CATALOG_DIR / 'MOO_1142+1527.fits'
OUTPUT_PATH = CATALOG_DIR / 'MOO_1142_photz_Intpz0p2_ds9_regions.reg'


def main():
    catalog = Table.read(INPUT_PATH)
    ra = np.asarray(np.ma.filled(catalog['GAL_RA'], np.nan), dtype=float)
    dec = np.asarray(np.ma.filled(catalog['GAL_DEC'], np.nan), dtype=float)
    int_pz = np.asarray(np.ma.filled(catalog['INT_PZ'], np.nan), dtype=float)
    selected = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(int_pz) & (int_pz >= 0.2)

    lines = [
        '# Region file format: DS9 version 4.1',
        'global color=blue width=1',
    ]
    lines.extend(
        f'fk5;circle({source_ra:.8f},{source_dec:.8f},2")'
        for source_ra, source_dec in zip(ra[selected], dec[selected])
    )
    OUTPUT_PATH.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(f'Wrote {int(selected.sum())} blue regions to {OUTPUT_PATH}')


if __name__ == '__main__':
    main()
