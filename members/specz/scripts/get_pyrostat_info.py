"""Match pyrostat members catalogs to the spectroscopic redshift catalogs.

For each source in a pyrostat members.dat file, find the nearest source on the
sky in the corresponding speczs FITS catalog, check that the Spec-z agrees, and
save the full catalog row, match details, and velocities relative to three
reference redshifts (biweight, original, and BCG), along with projected
distances from the new MC1 center at each reference redshift.
"""
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy import constants as const
from astropy.coordinates import SkyCoord
from astropy.cosmology import Planck18
from astropy.table import Table

BASE = '/Users/emoravec/Documents/Research/MOO_1142/members/specz/'
PYROSTAT = BASE + 'pyrostat/'
CENTER_FILE = Path(__file__).resolve().parents[3] / 'centers/MC1_centers.csv'

# (members file, speczs catalog, output file, biweight reference redshift)
JOBS = [
    (PYROSTAT + 'm1142.20260110.all.goodQ.members.dat',
     BASE + '2026-11-12.MOO_1142+1527.speczs.all.goodQ.fits',
     PYROSTAT + 'MOO_1142+1527.speczs.goodQ.members.fits', 1.1926),
    (PYROSTAT + 'm1142.20260110.all.members.dat',
     BASE + '2026-11-12.MOO_1142+1527.speczs.all.fits',
     PYROSTAT + 'MOO_1142+1527.speczs.all.members.fits', 1.1937),
]

Z_ORIG = 1.189
# Accept matches within 2 arcseconds whose redshifts differ by at most 0.0005.
SEP_TOL = 2 * u.arcsec
Z_TOL = 0.0005


def calculate_velocity(z):
    """Convert redshift to relativistic velocity in km/s."""
    c = const.c.to('km/s').value
    return c * (((1 + z)**2 - 1) / ((1 + z)**2 + 1))


def calculate_delta_velocity(z_galaxy, z_reference):
    """Return reference minus galaxy velocity, rounded to integer km/s."""
    delta_velocity = calculate_velocity(z_reference) - calculate_velocity(z_galaxy)
    return np.rint(delta_velocity).astype(int)


def match_members(members_file, catalog_file, output_file, z_biweight):
    """Find each member's nearest catalog source and save the accepted matches.

    The members file is a text table with a commented header; the catalog is a
    FITS table. Only the nearest source is checked against the separation and
    redshift tolerances. Members that fail either check are reported and skipped.

    The output FITS table contains the complete catalog rows, plus their
    separations in arcseconds, zero-based row indices in the members table, and
    velocities calculated from the matched FITS redshifts relative to the
    supplied biweight redshift, Z_ORIG, and the redshift of the catalog's single
    BCG == 1 source (an error is raised otherwise). Projected distances from
    MC1_new_center use Planck18 at the same three reference redshifts. An
    existing output file is overwritten.
    """
    members = Table.read(members_file, format='ascii.commented_header')
    catalog = Table.read(catalog_file)

    # RA and Dec are in degrees. Find the closest catalog position for each member.
    cat_coords = SkyCoord(catalog['RA'] * u.deg, catalog['Dec'] * u.deg)
    mem_coords = SkyCoord(members['RA'] * u.deg, members['Dec'] * u.deg)
    idx, sep, _ = mem_coords.match_to_catalog_sky(cat_coords)

    # Keep member indices only when both the position and redshift checks pass.
    keep = []
    for i, (j, s) in enumerate(zip(idx, sep)):
        dz = abs(members['Spec-z'][i] - catalog['Spec-z'][j])
        if s > SEP_TOL:
            print(f'WARNING: row {i} (RA={members["RA"][i]}, Dec={members["Dec"][i]}) '
                  f'nearest match is {s.arcsec:.2f} arcsec away (> {SEP_TOL}); skipping')
        elif dz > Z_TOL:
            print(f'WARNING: row {i} (RA={members["RA"][i]}, Dec={members["Dec"][i]}) '
                  f'Spec-z mismatch: members={members["Spec-z"][i]}, '
                  f'catalog={catalog["Spec-z"][j]} (|dz|={dz:.5f}); skipping')
        else:
            keep.append(i)

    # Select the full catalog rows in member order and record how they matched.
    keep = np.array(keep, dtype=int)
    out = catalog[idx[keep]]
    out['sep_arcsec'] = sep[keep].arcsec
    out['members_row'] = keep
    # Follow the original velocity calculation, including its sign and rounding.
    out['delta_v_biweight'] = calculate_delta_velocity(out['Spec-z'], z_biweight)
    out['delta_v_orig'] = calculate_delta_velocity(out['Spec-z'], Z_ORIG)
    # The BCG redshift comes from the full catalog, so it is available even if
    # the BCG itself was not matched to a member.
    bcg_rows = catalog[np.asarray(catalog['BCG']) == 1]
    if len(bcg_rows) != 1:
        raise ValueError(f'{catalog_file}: expected exactly one source with '
                         f'BCG == 1, found {len(bcg_rows)}')
    z_bcg = bcg_rows['Spec-z'][0]
    out['delta_v_BCG'] = calculate_delta_velocity(out['Spec-z'], z_bcg)

    # Read the new MC1 center and require exactly one reference position.
    center_table = Table.read(CENTER_FILE, format='ascii.csv')
    if len(center_table) != 1:
        raise ValueError(f'{CENTER_FILE}: expected exactly one center, found {len(center_table)}')
    # The center coordinates are in degrees; measure sky separation from each matched source.
    center = SkyCoord(center_table['MC1_new_center_ra'][0] * u.deg,
                      center_table['MC1_new_center_dec'][0] * u.deg)
    angular_distance = center.separation(cat_coords[idx[keep]]).to(u.arcmin)
    # Convert angular separation to proper projected Mpc using the same redshift
    # as each velocity offset and the Planck18 physical scale at that redshift.
    for suffix, redshift in (('biweight', z_biweight), ('orig', Z_ORIG), ('BCG', z_bcg)):
        out[f'D_Mpc_{suffix}'] = (angular_distance * Planck18.kpc_proper_per_arcmin(redshift)).to(u.Mpc)

    out['delta_v_biweight'].unit = u.km / u.s
    out['delta_v_orig'].unit = u.km / u.s
    out['delta_v_BCG'].unit = u.km / u.s
    out.write(output_file, overwrite=True)
    print(f'{members_file}: matched {len(keep)}/{len(members)} -> {output_file}')
    print(f'  delta_v_biweight reference z = {z_biweight}')
    print(f'  delta_v_orig reference z = {Z_ORIG}')
    print(f'  delta_v_BCG reference z = {z_bcg} ({bcg_rows["ID"][0]})')


if __name__ == '__main__':
    # Process the good-quality and complete member lists separately.
    for job in JOBS:
        match_members(*job)
