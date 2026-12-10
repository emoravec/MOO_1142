"""
Plot MUSTANG-2 (M2) images for MOO 1142 in a two-panel APLpy figure.

Created in 2026-04
"""
from __future__ import annotations

from matplotlib import cm, colors
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

import aplpy

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

# -------------------------------------------------------------------------------------------- #
location = Path(__file__).resolve().parent
m2_sig = location / "cutouts/smoothed/MOO_1142_signal_4p5_by_eye_ctr_smoothed_10arcsec.fits"
m2_ps_sub = location / "cutouts/smoothed/MOO_1142_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec.fits"

# Image centers
# from Table 2
main_cluster = SkyCoord('11h42m47.4384s 15d27m12.96s', unit=(u.hourangle,u.deg))
west_cluster = SkyCoord('11h42m45.216s 15d27m20.16s', unit=(u.hourangle,u.deg))
by_eye_center = SkyCoord('11:42:46.45 15:27:12.38', unit=(u.hourangle,u.deg))
# Size of image
RA_WIDTH = 2.5 * u.arcmin
DEC_HEIGHT = 2.5 * u.arcmin
# M2 image display parameters
M2_VMIN = -0.0006 # native image with no smoothing: -0.0008
M2_VMAX = 6E-5 # native image with no smoothing: 0.0006
# Contours saved by make_M2_contours.py
M2_SIG_CONTOURS = location / "cutouts/smoothed/contours/M2_signal_4p5_by_eye_ctr_smoothed_10arcsec_contours.ecsv"
M2_PS_SUB_CONTOURS = location / "cutouts/smoothed/contours/M2_PS_sub_4p5_by_eye_ctr_smoothed_10arcsec_contours.ecsv"

# BCG
BCG_PATH = location.parents[3] / 'members/BCG/MOO_1142_MC1_BCG.fits'
bcg = Table.read(BCG_PATH)
bcg = SkyCoord(float(bcg['GAL_RA'][0]), float(bcg['GAL_DEC'][0]), unit='deg')

# -------------------------------------------------------------------------------------------- #
def style_panel(panel: aplpy.FITSFigure, show_y_axis: bool = True) -> None:
	"""Apply common styling to an APLpy panel."""
	panel.ticks.set_color("black")
	panel.tick_labels.set_font(size=11)
	panel.axis_labels.set_font(size=12)
	panel.frame.set_color("black")
	if not show_y_axis:
		panel.axis_labels.hide_y()
		panel.tick_labels.hide_y()

def show_points_of_interest(panel: aplpy.FITSFigure) -> None:
	"""Overlay the BCG and subcluster centers on a panel."""
	panel.show_markers(bcg.ra, bcg.dec, coords_frame='world', s=100, marker='*', edgecolor='yellow', linewidth=1, zorder=10)
	# panel.show_markers(main_cluster.ra, main_cluster.dec, coords_frame='world', s=100, marker='x', facecolor='k', linewidth=2)
	# panel.show_markers(west_cluster.ra, west_cluster.dec, coords_frame='world', s=100, marker='+', facecolor='k', linewidth=2)

def add_signal_contours(
	panel: aplpy.FITSFigure,
	contour_path: Path,
	color: str = "black",
	negative_only: bool = False,
) -> None:
	"""Overlay saved M2 contours: negative levels dashed, positive levels solid (unless negative_only)."""
	contours = Table.read(contour_path)
	for segment in np.unique(contours["segment"]):
		vertices = contours[contours["segment"] == segment]
		negative = vertices["level"][0] < 0
		if negative_only and not negative:
			continue
		panel.ax.plot(
			vertices["ra_deg"],
			vertices["dec_deg"],
			transform=panel.ax.get_transform("world"),
			color=color,
			linestyle="dashed" if negative else "solid",
			linewidth=1.2,
			zorder=5,
		)

def main():
	# Figure
	fig = plt.figure(figsize=(12, 5.4))

	# M2 signal
	left_panel = aplpy.FITSFigure(
		str(m2_sig),
		figure=fig,
		subplot=[0.07, 0.12, 0.41, 0.8],
		convention="calabretta",
	)
	left_panel.show_colorscale(
		stretch="linear",
		cmap="RdBu_r",
		#cmap=plt.cm.nipy_spectral,
		vmin=M2_VMIN,
		vmax=M2_VMAX,
		smooth=None,
	)
	left_panel.recenter(
		by_eye_center.ra,
		by_eye_center.dec,
		width=RA_WIDTH.to_value(u.deg),
		height=DEC_HEIGHT.to_value(u.deg),
	)
	left_panel.axis_labels.set_xtext("Right Ascension")
	left_panel.axis_labels.set_ytext("Declination")
	style_panel(left_panel)

	# M2 point source subtracted
	right_panel = aplpy.FITSFigure(
		str(m2_ps_sub),
		figure=fig,
		subplot=[0.54, 0.12, 0.41, 0.8],
		convention="calabretta",
	)
	right_panel.show_colorscale(
		stretch="linear",
		cmap="RdBu_r",
		#cmap=plt.cm.nipy_spectral,
		vmin=M2_VMIN,
		vmax=M2_VMAX,
		smooth=None,
	)
	right_panel.recenter(
		by_eye_center.ra,
		by_eye_center.dec,
		width=RA_WIDTH.to_value(u.deg),
		height=DEC_HEIGHT.to_value(u.deg),
	)
	right_panel.axis_labels.set_xtext("Right Ascension")
	style_panel(right_panel, show_y_axis=False)

	colorbar_axis = fig.add_axes([0.96, 0.12, 0.02, 0.8])
	colorbar = fig.colorbar(
		cm.ScalarMappable(norm=colors.Normalize(vmin=M2_VMIN, vmax=M2_VMAX), cmap="RdBu_r"),
		cax=colorbar_axis,
	)
	colorbar.set_label("Compton y")

	# Signal contours on the signal panel
	add_signal_contours(left_panel, M2_SIG_CONTOURS)
	add_signal_contours(right_panel, M2_PS_SUB_CONTOURS, negative_only=True)

	# Show points of interest
	show_points_of_interest(left_panel)
	show_points_of_interest(right_panel)

	# Save/show plot
	fig.savefig(location / "cutouts/plots/MOO_1142_M2_sig_PS_sub_BCG.pdf", dpi=300)
	#plt.show()

if __name__ == "__main__":
	main()