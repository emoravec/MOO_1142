"""
Cross match the spec-z catalog (reference) with the MC1 photo-z/photometry catalog
over a range of matching radii (0.1" to 2.5" in 0.1" steps). Left panel: number of
spec-z sources with a photometry match vs. radius. Right panel: standard deviation
of the matched-pair separations vs. radius.

A second figure compares the real matches with chance matches. Chance matches are
made by shifting the whole photometry catalog on the sky and repeating the same
matching. The shifts are much larger than the match radius, so true pairs cannot be
recovered, but small enough that the catalogs still cover the same field. The result
is averaged over several shift sizes and directions. The chance level is probably an
overestimate for the real catalog, where most photometry sources close to a spec-z
source are already taken by their true match.

Same method as specz/cross_match_ground_JWST/01_explore_cross_match_ground_w_JWST.py:
matches are one-to-one, accepting the closest pairs first.

Run with the MOO_1142 conda environment:
/Users/emoravec/opt/anaconda3/envs/MOO_1142/bin/python 01_explore_cross_match_specz_w_photz.py
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy import units as u

out_dir = Path(__file__).resolve().parent
members_dir = out_dir.parent
# Reuse the matching function written for the ground/JWST cross match
sys.path.insert(0, str(members_dir / 'specz' / 'cross_match_ground_JWST'))
from cross_match_utils import closest_unique_matches
# -------------------------------------------------------------------------------------------- #
specz_path = members_dir / 'specz' / '2026-12-29.MOO_1142+1527.speczs.all.fits'
photz_path = members_dir / 'photz' / 'MC1_cat' / 'catalogs' / 'MOO_1142+1527_photometry_mags.fits'
pdf_path = out_dir / 'cross_match_specz_w_photz.pdf'
chance_pdf_path = out_dir / 'cross_match_specz_w_photz_chance.pdf'

ADOPTED_RADIUS = 1.5  # arcsec, marked on the chance-match figure
SHIFTS = [10, 15, 20, 25, 30]  # arcsec, sizes of the shifts for the chance matches
SHIFT_ANGLES = np.arange(0, 360, 30)  # deg east of north, directions of the shifts

specz = Table.read(specz_path)
photz = Table.read(photz_path)
print(f'{len(specz)} spec-z sources, {len(photz)} photometry sources')

specz_coord = SkyCoord(specz['RA'], specz['Dec'], unit=u.deg, frame='icrs')
photz_coord = SkyCoord(photz['GAL_RA'], photz['GAL_DEC'], unit=u.deg, frame='icrs')

radii = np.round(np.arange(0.1, 2.5 + 0.05, 0.1), 1)
n_match = np.zeros(len(radii), dtype=int)
std_sep = np.full(len(radii), np.nan)
for i, r in enumerate(radii):
    # Search all pairs within this radius and accept closest unused sources first.
    _, _, sep = closest_unique_matches(specz_coord, photz_coord, r)
    n_match[i] = len(sep)
    # The sample standard deviation requires at least two accepted pairs.
    if n_match[i] > 1:
        std_sep[i] = np.std(sep, ddof=1)
    print(f'r = {r:.1f}": {n_match[i]} matches, std = {std_sep[i]:.3f}"')

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
ax1.plot(radii, n_match, 'o-')
ax1.set_xlabel('Match radius [arcsec]')
ax1.set_ylabel('Number of matches')
ax1.yaxis.set_major_locator(MultipleLocator(10))
ax1.xaxis.set_major_locator(MultipleLocator(0.5))
ax1.xaxis.set_minor_locator(MultipleLocator(0.1))

ax2.plot(radii, std_sep, 'o-')
ax2.set_xlabel('Match radius [arcsec]')
ax2.set_ylabel('Std. [arcsec]')
ax2.yaxis.set_major_locator(MultipleLocator(0.1))
ax2.xaxis.set_major_locator(MultipleLocator(0.5))
ax2.xaxis.set_minor_locator(MultipleLocator(0.1))
ax2.grid(True)

fig.tight_layout()
fig.savefig(pdf_path)
print(f'Saved {pdf_path}')

# -------------------------------------------------------------------------------------------- #
# Real matches vs. chance matches
max_radius = radii[-1]
bins = np.arange(0, max_radius + 0.01, 0.25)
_, _, real_sep = closest_unique_matches(specz_coord, photz_coord, max_radius)
real_hist = np.histogram(real_sep, bins)[0]

chance_hist, chance_cumul = [], []
for shift in SHIFTS:
    for angle in SHIFT_ANGLES:
        # A true shift on the sky, so the cos(Dec) factor in RA is accounted for
        shifted_coord = photz_coord.directional_offset_by(angle * u.deg, shift * u.arcsec)
        _, _, sep = closest_unique_matches(specz_coord, shifted_coord, max_radius)
        chance_hist.append(np.histogram(sep, bins)[0])
        chance_cumul.append([(sep <= r).sum() for r in radii])
chance_hist, chance_cumul = np.array(chance_hist), np.array(chance_cumul)
hist_mean = chance_hist.mean(axis=0)
cumul_mean, cumul_std = chance_cumul.mean(axis=0), chance_cumul.std(axis=0, ddof=1)

print(f'\nChance matches: mean and std of {len(chance_cumul)} shifts of the photometry catalog')
for i, r in enumerate(radii):
    print(f'r = {r:.1f}": {n_match[i]} real, {cumul_mean[i]:.1f} +/- {cumul_std[i]:.1f} chance')
i_adopted = np.argmin(np.abs(radii - ADOPTED_RADIUS))
print(f'Mean chance matches within {ADOPTED_RADIUS}" for each shift size:')
for shift, group in zip(SHIFTS, chance_cumul.reshape(len(SHIFTS), len(SHIFT_ANGLES), -1)):
    print(f'  {shift}": {group[:, i_adopted].mean():.1f}')

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
ax1.stairs(real_hist, bins, fill=True, color='C0', alpha=0.5, label='Real matches')
ax1.stairs(hist_mean, bins, color='C1', lw=2, label='Chance matches (mean)')
ax1.set_xlabel('Separation [arcsec]')
ax1.set_ylabel('Number of matches per 0.25 arcsec')

ax2.plot(radii, n_match, 'o-', color='C0', label='Real matches')
ax2.plot(radii, cumul_mean, 's-', color='C1', label='Chance matches (mean)')
ax2.fill_between(radii, np.clip(cumul_mean - cumul_std, 0, None), cumul_mean + cumul_std,
                 color='C1', alpha=0.3, lw=0, label=r'Chance matches ($\pm1\sigma$)')
ax2.set_xlabel('Match radius [arcsec]')
ax2.set_ylabel('Number of matches within radius')

for ax in (ax1, ax2):
    ax.axvline(ADOPTED_RADIUS, color='k', ls='--', lw=1, label=f'Adopted radius ({ADOPTED_RADIUS} arcsec)')
    ax.set_xlim(0, max_radius + 0.05)
    ax.set_ylim(bottom=0)
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
ax1.legend(loc='upper right')
ax2.legend(loc='center right')

fig.tight_layout()
fig.savefig(chance_pdf_path)
print(f'Saved {chance_pdf_path}')
