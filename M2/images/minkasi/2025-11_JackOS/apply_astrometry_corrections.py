"""
Apply the M2 pointing correction to the MOO 1142 minkasi cutouts.

The M2 maps are offset from the FIRST position of the central radio source
(11:42:47.421 +15:27:11.48, Ruppin et al. 2020) by
    M2 point source - FIRST = (+1.796", -2.226")
i.e. the maps sit 1.8" too far EAST and 2.2" too far SOUTH (see
profile_fitting/M2/2026_12_14_X-ray_Peak_Joint_Fit/README.md). The correction is
the opposite of that offset: everything moves 1.796" WEST and 2.226" NORTH.

Only CRVAL1/CRVAL2 change; the pixel values are not touched or resampled.
Each output is written next to its input with "_corrected" added to the name.
"""
from pathlib import Path

import numpy as np
from astropy.io import fits

# Measured pointing offset, M2 - FIRST, in arcsec on the sky (+ = east, + = north)
OFFSET_EAST = 1.796
OFFSET_NORTH = -2.226
DEC_SOURCE = 15.4532  # deg, Dec of the FIRST source; converts arcsec on sky to RA

HERE = Path(__file__).resolve().parent
FILES = [
    "cutouts/MOO_1142_PS_sub_4p5_by_eye_ctr.fits",
    "cutouts/MOO_1142_signal_4p5_by_eye_ctr.fits",
    "cutouts/smoothed/MOO_1142_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec.fits",
    "cutouts/smoothed/MOO_1142_signal_4p5_by_eye_ctr_smoothed_10arcsec.fits",
]

# Subtract the offset to correct for it
dra = -OFFSET_EAST / 3600 / np.cos(np.radians(DEC_SOURCE))  # -0.0005176 deg
ddec = -OFFSET_NORTH / 3600                                 # +0.0006183 deg

for name in FILES:
    infile = HERE / name
    outfile = infile.with_name(f"{infile.stem}_corrected.fits")

    with fits.open(infile) as hdul:
        h = hdul[0].header
        h["CRVAL1"] += dra
        h["CRVAL2"] += ddec
        h.add_history("Astrometry corrected to FIRST: shifted "
                      f"{OFFSET_EAST}\" W, {-OFFSET_NORTH}\" N")
        hdul.writeto(outfile, overwrite=True)

    print(f"Wrote {outfile.relative_to(HERE)}")
