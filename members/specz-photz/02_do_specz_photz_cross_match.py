"""
Cross match the spec-z catalog (reference) with the MC1 photo-z/photometry catalog
within 1.5" and write the matched sources, with all columns from both catalogs, to
YYYY-MM-DD.MOO_1142+1527.specz.photz.fits (today's date).

Matching rules
- Closest pairs are accepted first, so a spec-z source with several photometry
  sources within the radius gets the closest one that is available.
- Matches are one-to-one: once a photometry source is matched to a spec-z source it
  cannot be matched to any other.
- Spec-z sources without a match are not in the output.

sep_spec_phot_as = separation between the spec-z and photometry positions in arcsec.
The radius was chosen with 01_explore_cross_match_specz_w_photz.py.

Run with the MOO_1142 conda environment:
/Users/emoravec/opt/anaconda3/envs/MOO_1142/bin/python 02_do_specz_photz_cross_match.py
"""
import sys
from datetime import date
from pathlib import Path

import numpy as np

from astropy.coordinates import SkyCoord
from astropy.table import Table, hstack
from astropy import units as u

out_dir = Path(__file__).resolve().parent
members_dir = out_dir.parent
# Reuse the matching function written for the ground/JWST cross match
sys.path.insert(0, str(members_dir / 'specz' / 'cross_match_ground_JWST'))
from cross_match_utils import closest_unique_matches
# -------------------------------------------------------------------------------------------- #
RADIUS = 1.5  # arcsec

specz_path = members_dir / 'specz' / '2026-12-29.MOO_1142+1527.speczs.all.fits'
photz_path = members_dir / 'photz' / 'MC1_cat' / 'catalogs' / 'MOO_1142+1527_photometry_mags.fits'
out_path = out_dir / f'{date.today().isoformat()}.MOO_1142+1527.specz.photz.fits'

specz = Table.read(specz_path)
photz = Table.read(photz_path)
specz_coord = SkyCoord(specz['RA'], specz['Dec'], unit=u.deg, frame='icrs')
photz_coord = SkyCoord(photz['GAL_RA'], photz['GAL_DEC'], unit=u.deg, frame='icrs')

specz_i, photz_i, sep = closest_unique_matches(specz_coord, photz_coord, RADIUS)

# Report every source with more than one candidate, so the choices can be checked.
cand_s, cand_p, cand_sep, _ = photz_coord.search_around_sky(specz_coord, RADIUS * u.arcsec)
accepted = set(zip(specz_i, photz_i))
for cand, label, ids in [(cand_s, 'Spec-z', specz['ID']), (cand_p, 'Photometry', photz['GAL_ID'])]:
    sources, counts = np.unique(cand, return_counts=True)
    for source in sources[counts > 1]:
        print(f'{label} source {ids[source]} has multiple candidates within {RADIUS}":')
        for k in np.flatnonzero(cand == source):
            s, p = cand_s[k], cand_p[k]
            status = 'accepted' if (s, p) in accepted else 'not matched'
            print(f'  spec-z {specz["ID"][s]} (z = {specz["Spec-z"][s]:.4f}) / phot {photz["GAL_ID"][p]} '
                  f'(sep = {cand_sep[k].arcsec:.3f}"): {status}')

# Place the matched rows side by side: spec-z columns, separation, photometry columns.
matched = specz[specz_i]
matched['sep_spec_phot_as'] = sep
matched['sep_spec_phot_as'].unit = u.arcsec
matched = hstack([matched, photz[photz_i]], metadata_conflicts='silent')
matched.sort('Spec-z')

matched.write(out_path, overwrite=True)
print(f'Wrote {len(matched)} matches (r <= {RADIUS}") of {len(specz)} spec-z sources to {out_path}')
