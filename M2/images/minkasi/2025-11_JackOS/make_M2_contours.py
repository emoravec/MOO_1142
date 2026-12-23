"""
Save MUSTANG-2 (M2) contours of the smoothed MOO 1142 images to ECSV files.

Each file has one row per contour vertex with columns level, segment, ra_deg, dec_deg
(world coordinates), so the contours can be drawn on any WCS without the FITS image.

Created in 2026-04
"""
from __future__ import annotations

from datetime import date
from pathlib import Path

import contourpy
import numpy as np

from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

# -------------------------------------------------------------------------------------------- #
location = Path(__file__).resolve().parent
smoothed_dir = location / "cutouts/smoothed"
contour_dir = smoothed_dir / "contours"

# Images to contour: name of the FITS file stem -> output name prefix
IMAGES = {
	"MOO_1142_signal_4p5_by_eye_ctr_smoothed_10arcsec": "M2_signal_4p5_by_eye_ctr_smoothed_10arcsec",
	"MOO_1142_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec": "M2_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec",
	# Astrometry-corrected versions, from apply_astrometry_corrections.py
	"MOO_1142_signal_4p5_by_eye_ctr_smoothed_10arcsec_corrected": "M2_signal_4p5_by_eye_ctr_smoothed_10arcsec_corrected",
	"MOO_1142_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec_corrected": "M2_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec_corrected",
}
# Contour levels (Compton y): multiples of SZ_STEP, so negative and positive levels share one interval.
# 12 negative levels reach -5.4e-4, just above the data minimum of about -5.4e-4
SZ_STEP = 4.5e-5
SZ_LEVELS_NEG = np.round(SZ_STEP * np.arange(-12, 0), 12)
SZ_LEVELS_POS = np.round(SZ_STEP * np.arange(1, 6), 12)
LEVELS = np.concatenate([SZ_LEVELS_NEG, SZ_LEVELS_POS])

# -------------------------------------------------------------------------------------------- #
def contour_table(fits_path: Path, levels: np.ndarray) -> Table:
	"""Contour vertices of a FITS image in world coordinates, one row per vertex."""
	with fits.open(fits_path) as hdul:
		data = np.ma.masked_invalid(np.squeeze(hdul[0].data))
		wcs = WCS(hdul[0].header, naxis=2)

	generator = contourpy.contour_generator(z=data)
	level_col, segment_col, ra_col, dec_col = [], [], [], []
	segment = 0
	for level in levels:
		for line in generator.lines(level):
			ra, dec = wcs.pixel_to_world_values(line[:, 0], line[:, 1])
			level_col.extend([level] * len(line))
			segment_col.extend([segment] * len(line))
			ra_col.extend(ra)
			dec_col.extend(dec)
			segment += 1

	table = Table(
		{"level": level_col, "segment": segment_col, "ra_deg": ra_col, "dec_deg": dec_col}
	)
	table["level"].unit = "Compton y"
	table["ra_deg"].unit = "deg"
	table["dec_deg"].unit = "deg"
	table.meta.update(
		{
			"source": fits_path.name,
			"smoothing": "none (raw file)",
			"levels": [float(level) for level in levels],
			"created": date.today().isoformat(),
		}
	)
	return table

def main():
	contour_dir.mkdir(parents=True, exist_ok=True)
	for fits_stem, out_stem in IMAGES.items():
		table = contour_table(smoothed_dir / f"{fits_stem}.fits", LEVELS)
		out_path = contour_dir / f"{out_stem}_contours.ecsv"
		table.write(out_path, format="ascii.ecsv", overwrite=True)
		print(f"{out_path.name}: {len(set(table['segment']))} segments, {len(table)} vertices")

if __name__ == "__main__":
	main()
