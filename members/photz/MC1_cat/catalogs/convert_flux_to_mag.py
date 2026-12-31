#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Convert the photometry in the MC1 photo-z catalog from fluxes to AB magnitudes
(all bands) and Vega magnitudes (Spitzer bands only).

Input : MOO_1142+1527.fits (F_X, DF_X = fluxes and 1-sigma errors in uJy)
Output: MOO_1142+1527_photometry_mags.fits
        = every input column, plus mag_X and mag_X_err for each band:
          F_G, F_R, F_Z (Legacy Survey) -> mag_g, mag_r, mag_z
          F_1, F_2 (Spitzer/IRAC)       -> mag_ch1, mag_ch2
          and the Spitzer bands in Vega     -> mag_ch1_Vega, mag_ch2_Vega

Notes
- All magnitudes are AB unless the column name ends in _Vega.
- The Vega magnitudes have the same errors as the AB ones, so use mag_ch1_err
  and mag_ch2_err for both.
- A flux <= 0 has no defined magnitude, so mag and mag_err are set to NaN.
- No Galactic extinction correction is applied here, and the input catalog does
  not say whether one was already applied to the fluxes.

Run with the MOO_1142 conda environment:
/Users/emoravec/opt/anaconda3/envs/MOO_1142/bin/python convert_flux_to_mag.py
"""
from pathlib import Path

import numpy as np
from astropy.io import fits

CAT_DIR = Path(__file__).resolve().parent
IN_CAT = CAT_DIR / "MOO_1142+1527.fits"
OUT_CAT = CAT_DIR / "MOO_1142+1527_photometry_mags.fits"

# band name in the input catalog (F_X, DF_X) -> name of the new magnitude column
BANDS = {"G": "mag_g", "R": "mag_r", "Z": "mag_z", "1": "mag_ch1", "2": "mag_ch2"}

# AB zero point for fluxes in uJy.
# The AB system defines magnitude 0 as a flux density of 3631 Jy in any band:
#     mag = -2.5*log10(F / 3631 Jy)
# The catalog fluxes are in uJy, and 3631 Jy = 3.631e9 uJy, so
#     mag = -2.5*log10(F / 3.631e9)
#         = 2.5*log10(3.631e9) - 2.5*log10(F)
#         = 23.9 - 2.5*log10(F)            (23.90007 before rounding)
# This depends only on the flux units, not the telescope, so it is the same for
# the Legacy Survey and Spitzer. (Raw Legacy Survey/DECaLS catalogs use 22.5
# instead because their fluxes are in nanomaggies; 1 nanomaggy = 3.631 uJy.)
AB_ZEROPOINT_UJY = 23.9

# Vega magnitudes for the Spitzer/IRAC bands.
# In the Vega system, magnitude 0 is the flux density F0 of Vega in that band,
# instead of 3631 Jy as in AB, so F0 is different for each band:
#     m_Vega = -2.5*log10(F / F0)
#     m_AB   = -2.5*log10(F / 3631 Jy)
# Subtracting the two, the source flux F cancels:
#     m_Vega = m_AB - 2.5*log10(3631 / F0)
# which gives m_Vega = m_AB - 2.779 (ch1) and m_AB - 3.264 (ch2).
# The offset is a constant, so the magnitude errors are the same as in AB.
#
# Source of F0: IRAC Instrument Handbook v4.0, Section 4.3, Table 4.2
# https://irsa.ipac.caltech.edu/data/SPITZER/docs/irac/iracinstrumenthandbook/14/
# F0 = 280.9 +/- 4.1 Jy (ch1) and 179.7 +/- 2.6 Jy (ch2). That ~1.5% uncertainty
# is a ~0.016 mag systematic shared by all galaxies; it is not in mag_X_err.
AB_ZERO_FLUX_JY = 3631.0
VEGA_ZERO_FLUX_JY = {"mag_ch1": 280.9, "mag_ch2": 179.7}


def flux_to_mag(flux, flux_err):
    """Return the AB magnitude and its 1-sigma error for fluxes in uJy."""
    flux = np.asarray(flux, dtype=float)
    flux_err = np.asarray(flux_err, dtype=float)
    mag = np.full(flux.shape, np.nan)
    mag_err = np.full(flux.shape, np.nan)
    good = flux > 0  # the log is undefined otherwise; those rows stay NaN

    mag[good] = AB_ZEROPOINT_UJY - 2.5 * np.log10(flux[good])

    # Standard error propagation: mag_err = |d(mag)/dF| * DF
    # Using log10(F) = ln(F)/ln(10):
    #     mag       = 23.9 - (2.5/ln(10)) * ln(F)
    #     d(mag)/dF = -(2.5/ln(10)) / F
    #     mag_err   = (2.5/ln(10)) * (DF/F) = 1.0857 * DF/F
    # This assumes DF << F, so treat errors for S/N = F/DF < 3 with caution.
    # It includes only the catalog flux errors, not zero point uncertainty.
    mag_err[good] = (2.5 / np.log(10)) * (flux_err[good] / flux[good])
    return mag, mag_err


def ab_to_vega(mag_ab, vega_zero_flux_jy):
    """Convert AB magnitudes to Vega, given the band's Vega zero-magnitude flux in Jy."""
    return mag_ab - 2.5 * np.log10(AB_ZERO_FLUX_JY / vega_zero_flux_jy)


def main():
    with fits.open(IN_CAT) as hdulist:
        table = hdulist[1]
        new_columns = []
        vega_columns = []
        for band, mag_name in BANDS.items():
            flux, flux_err = table.data[f"F_{band}"], table.data[f"DF_{band}"]
            mag, mag_err = flux_to_mag(flux, flux_err)
            new_columns += [
                fits.Column(name=mag_name, format="E", unit="mag", array=mag),
                fits.Column(name=f"{mag_name}_err", format="E", unit="mag", array=mag_err),
            ]
            if mag_name in VEGA_ZERO_FLUX_JY:
                mag_vega = ab_to_vega(mag, VEGA_ZERO_FLUX_JY[mag_name])
                vega_columns.append(
                    fits.Column(name=f"{mag_name}_Vega", format="E", unit="mag", array=mag_vega)
                )
            print(f"{mag_name}: {np.isfinite(mag).sum()} converted, "
                  f"{np.isnan(mag).sum()} set to NaN (flux <= 0), "
                  f"{((flux > 0) & (flux < 3 * flux_err)).sum()} with 0 < S/N < 3")

        # keep the original columns and header, and add the new columns at the end
        out = fits.BinTableHDU.from_columns(
            table.columns + fits.ColDefs(new_columns + vega_columns), header=table.header
        )
        out.header.add_history("mag_X, mag_X_err: AB mags from F_X, DF_X (convert_flux_to_mag.py)")
        out.header.add_history("mag = 23.9 - 2.5*log10(F_X); err = (2.5/ln(10))*DF_X/F_X; F in uJy")
        out.header.add_history("mag_X, mag_X_err are NaN where F_X <= 0")
        out.header.add_history("mag_chN_Vega = mag_chN - 2.5*log10(3631/F0); errors same as mag_chN_err")
        out.header.add_history("F0 = 280.9 Jy (ch1), 179.7 Jy (ch2): IRAC Handbook v4.0, Table 4.2")
        fits.HDUList([hdulist[0].copy(), out]).writeto(OUT_CAT, overwrite=True)
    print(f"Wrote {OUT_CAT}")


if __name__ == "__main__":
    main()
