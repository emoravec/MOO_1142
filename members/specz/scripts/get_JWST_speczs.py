"""
Select JWST spec-z sources (Source starting with "J") and write four FITS tables to extra/:
  1. JWST_all_specz_within1am_BCG.fits     - all JWST sources within 1' of the BCG
  2. JWST_specz_members.fits               - JWST Pyrostat members
  3. JWST_specz_members_within1am_BCG.fits - JWST Pyrostat members within 1' of the BCG
  4. JWST_specz_of_interest.fits           - unique sources in 1 and 2 combined; the
                                             member-only columns are blank for non-members
Each output keeps the input columns and adds sep_BCG_arcsec, the separation from the BCG.
"""
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
# -------------------------------------------------------------------------------------------- #
specz_dir = Path(__file__).resolve().parent.parent
all_path = specz_dir / '2026-11-12.MOO_1142+1527.speczs.all.fits'
members_path = specz_dir / 'pyrostat' / 'MOO_1142+1527.speczs.all.members.fits'
out_dir = specz_dir / 'extra'

MAX_SEP = 1 * u.arcmin


def read_JWST_sources(path):
    """Return the JWST rows of a catalog with their separations from its BCG."""
    tbl = Table.read(path)
    bcg = tbl[tbl['BCG'] == 1]
    if len(bcg) != 1:
        raise ValueError(f"Expected exactly one BCG in {path.name}, found {len(bcg)}")
    print(f"{path.name}: BCG is {bcg['ID'][0]}")

    coords = SkyCoord(tbl['RA'], tbl['Dec'], unit=u.deg)
    bcg_coord = SkyCoord(bcg['RA'][0], bcg['Dec'][0], unit=u.deg)
    tbl['sep_BCG_arcsec'] = coords.separation(bcg_coord).to(u.arcsec)

    is_JWST = [str(source).strip().startswith('J') for source in tbl['Source']]
    return tbl[is_JWST]


def write_table(tbl, name):
    tbl.write(out_dir / name, overwrite=True)
    print(f"Wrote {len(tbl)} rows to {out_dir / name}")


JWST_all = read_JWST_sources(all_path)
JWST_members = read_JWST_sources(members_path)

max_sep_arcsec = MAX_SEP.to_value(u.arcsec)
JWST_all_within1am = JWST_all[JWST_all['sep_BCG_arcsec'] <= max_sep_arcsec]
write_table(JWST_all_within1am,
            'JWST_all_specz_within1am_BCG.fits')
write_table(JWST_members, 'JWST_specz_members.fits')
write_table(JWST_members[JWST_members['sep_BCG_arcsec'] <= max_sep_arcsec],
            'JWST_specz_members_within1am_BCG.fits')

# Keep the member version of sources in both tables, since it has the extra member columns
member_IDs = set(JWST_members['ID'])
not_member = [ID not in member_IDs for ID in JWST_all_within1am['ID']]
JWST_of_interest = vstack([JWST_members, JWST_all_within1am[not_member]])
if len(set(JWST_of_interest['ID'])) != len(JWST_of_interest):
    raise ValueError("Duplicate IDs in the combined JWST table")
JWST_of_interest.sort('Spec-z')
write_table(JWST_of_interest, 'JWST_specz_of_interest.fits')
