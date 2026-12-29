"""Match pyrostat members catalogs to the spectroscopic redshift catalogs.

For each source in a pyrostat members.dat file, find the nearest source on the
sky in the corresponding speczs FITS catalog, check that the Spec-z agrees, and
save the full catalog row, match details, and velocities relative to three
reference redshifts (biweight, original, and BCG), along with projected
distances from the new MC1 center at each reference redshift.

Each velocity is calculated with three methods, giving nine columns named
delta_v_<method>_<reference>, where <reference> is biweight, orig, or BCG:

  literal_rel  Difference of two relativistic velocities, one per redshift.
               Kept for comparison only: at z ~ 1.19 it is too small by a factor
               of about 0.57. POSITIVE = moving toward us.
  pec_nonrel   c * (z_gal - z_ref) / (1 + z_ref), the standard cluster formula.
               POSITIVE = moving away from us.
  pec_rel      Relativistic version of pec_nonrel. POSITIVE = moving away from us.

NOTE: the sign of literal_rel is opposite to that of the other two methods.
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
     BASE + '2026-12-29.MOO_1142+1527.speczs.all.goodQ.fits',
     PYROSTAT + 'MOO_1142+1527.speczs.goodQ.members.fits', 1.1926),
    (PYROSTAT + 'm1142.20260110.all.members.dat',
     BASE + '2026-12-29.MOO_1142+1527.speczs.all.fits',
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


def calculate_delta_velocity_literal_relativistic(z_galaxy, z_reference):
    """Return v(z_reference) - v(z_galaxy), rounded to integer km/s.

    This is the original calculation: each redshift is converted to a
    relativistic velocity and the two are subtracted. Relativistic velocities do
    not subtract linearly, so the result is too small by a factor of about 0.57
    at z ~ 1.19. Kept for comparison only.

    Sign (reference minus galaxy, OPPOSITE to the two pec functions):
        positive = galaxy moving toward us relative to the reference (blueshifted)
        negative = galaxy moving away from us relative to the reference (redshifted)
    """
    delta_velocity = calculate_velocity(z_reference) - calculate_velocity(z_galaxy)
    return np.rint(delta_velocity).astype(int)


def calculate_delta_velocity_pec_nonrel(z_galaxy, z_reference):
    """Return c * z_pec, rounded to integer km/s.

    z_pec = (z_galaxy - z_reference) / (1 + z_reference) is the redshift of the
    galaxy as seen from the reference frame. Assumes |delta_v| << c, with no
    limit on z_reference. This is Eq. 4 of arXiv:2610.40534 and Eq. 16 of Davis &
    Scrimgeour 2014 (arXiv:1405.0105).

    Sign (galaxy minus reference):
        positive = galaxy moving away from us relative to the reference (redshifted)
        negative = galaxy moving toward us relative to the reference (blueshifted)
    """
    c = const.c.to('km/s').value
    z_pec = (z_galaxy - z_reference) / (1 + z_reference)
    return np.rint(c * z_pec).astype(int)


def calculate_delta_velocity_pec_rel(z_galaxy, z_reference):
    """Return the relativistic Doppler velocity of z_pec, rounded to integer km/s.

    Same z_pec as calculate_delta_velocity_pec_nonrel, converted to a velocity
    with the relativistic Doppler formula for line-of-sight motion (Eq. 8 of
    Davis & Scrimgeour 2014, arXiv:1405.0105). Equivalent to
    c * [(1+z_gal)^2 - (1+z_ref)^2] / [(1+z_gal)^2 + (1+z_ref)^2].

    Sign (galaxy minus reference):
        positive = galaxy moving away from us relative to the reference (redshifted)
        negative = galaxy moving toward us relative to the reference (blueshifted)
    """
    z_pec = (z_galaxy - z_reference) / (1 + z_reference)
    return np.rint(calculate_velocity(z_pec)).astype(int)


# Output column method name -> (function, short description for the FITS file)
VELOCITY_METHODS = {
    'literal_rel': (calculate_delta_velocity_literal_relativistic,
                    'v_rel(z_ref)-v_rel(z_gal); positive = toward us'),
    'pec_nonrel': (calculate_delta_velocity_pec_nonrel,
                   'c(z_gal-z_ref)/(1+z_ref); positive = away from us'),
    'pec_rel': (calculate_delta_velocity_pec_rel,
                'relativistic Doppler of z_pec; positive = away from us'),
}


def match_members(members_file, catalog_file, output_file, z_biweight):
    """Find each member's nearest catalog source and save the accepted matches.

    The members file is a text table with a commented header; the catalog is a
    FITS table. Only the nearest source is checked against the separation and
    redshift tolerances. Members that fail either check are reported and skipped.

    The output FITS table contains the complete catalog rows, plus their
    separations in arcseconds, zero-based row indices in the members table, and
    velocities calculated from the matched FITS redshifts relative to the
    supplied biweight redshift, Z_ORIG, and the redshift of the catalog's single
    BCG == 1 source (an error is raised otherwise). Every method in
    VELOCITY_METHODS is applied at each of the three reference redshifts, which
    are saved in the FITS header as Z_BIWT, Z_ORIG, and Z_BCG. Projected distances from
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
    # The BCG redshift comes from the full catalog, so it is available even if
    # the BCG itself was not matched to a member.
    bcg_rows = catalog[np.asarray(catalog['BCG']) == 1]
    if len(bcg_rows) != 1:
        raise ValueError(f'{catalog_file}: expected exactly one source with '
                         f'BCG == 1, found {len(bcg_rows)}')
    z_bcg = bcg_rows['Spec-z'][0]
    references = {'biweight': z_biweight, 'orig': Z_ORIG, 'BCG': z_bcg}

    # Save every velocity method at every reference redshift.
    for method, (calculate, description) in VELOCITY_METHODS.items():
        for suffix, z_reference in references.items():
            column = f'delta_v_{method}_{suffix}'
            out[column] = calculate(out['Spec-z'], z_reference)
            out[column].unit = u.km / u.s
            out[column].description = description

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
    for suffix, redshift in references.items():
        out[f'D_Mpc_{suffix}'] = (angular_distance * Planck18.kpc_proper_per_arcmin(redshift)).to(u.Mpc)

    # FITS header keywords are limited to eight characters.
    out.meta['Z_BIWT'] = (z_biweight, 'biweight reference redshift')
    out.meta['Z_ORIG'] = (Z_ORIG, 'original reference redshift')
    out.meta['Z_BCG'] = (float(z_bcg), 'BCG reference redshift')
    out.write(output_file, overwrite=True)
    print(f'{members_file}: matched {len(keep)}/{len(members)} -> {output_file}')
    print(f'  biweight reference z = {z_biweight}')
    print(f'  orig reference z = {Z_ORIG}')
    print(f'  BCG reference z = {z_bcg} ({bcg_rows["ID"][0]})')


if __name__ == '__main__':
    # Process the good-quality and complete member lists separately.
    for job in JOBS:
        match_members(*job)
