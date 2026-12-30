"""
Plot spec-z sources on the Spitzer/IRAC ch2 (left) and HST F814W (right) images in 2 panel figures.
Sources are marked by facility exactly as in ../photz_specz/plot_photz_specz_members_facility.py
(the markers are imported from that script, so changing them there changes them here too).

Source sets:
    'members' : good quality (Q > 1) spec-z members
    'all'     : all spec-z sources, members and non-members
    'jwst'    : the JWST spec-z sources of interest, members and non-members
Views (the two panels always show the same area of sky):
    'core'         : zoomed in on the cluster core, centered by eye as in the facility script
    'intermediate' : for 'members' and 'jwst', a 4.5' box around all but the furthest out source;
                     for 'all', the corners of the ch2 image just touch the edges of the plot
    'wide'         : large enough to show the full extent of both images and the furthest out source

Usage: python specz_images.py [members|all|jwst]   (no argument plots every set, i.e. 9 PDFs)
"""
from pathlib import Path
import sys

import aplpy
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from matplotlib.lines import Line2D
from matplotlib.patheffects import Normal, Stroke
from reproject import reproject_interp
from reproject.mosaicking import find_optimal_celestial_wcs
from scipy.ndimage import gaussian_filter

BASE = Path('/Users/emoravec/Documents/Research/MOO_1142')
sys.path.insert(0, str(BASE / 'members/plots/photz_specz'))
from plot_photz_specz_members_facility import add_scale_bar, by_eye_center, split_by_type
# -------------------------------------------------------------------------------------------- #
CH2_PATH = BASE / 'spz/MOO_1142+1527_irac_ch2.fits'
HST_PATH = BASE / 'HST/MOO-J1142_v12345_F814W.fits'
SPECZ_PATHS = {
    'members': BASE / 'members/specz/pyrostat/MOO_1142+1527.speczs.goodQ.members.fits',
    'all': BASE / 'members/specz/2026-12-29.MOO_1142+1527.speczs.all.fits',
    'jwst': BASE / 'members/specz/extra/JWST_specz_of_interest.fits',
}
OUTPUT_DIR = BASE / 'members/plots/specz_images'
OUTPUT_NAMES = {
    'members': 'MOO_1142.ch2.F814W.goodQ.specz.members.{view}.pdf',
    'all': 'MOO_1142.ch2.F814W.all.specz.{view}.pdf',
    'jwst': 'MOO_1142.ch2.F814W.JWST.specz.of.interest.{view}.pdf',
}

# Display range of each image, in units of the background noise (sigma) relative to the background
# level. Raise the upper number to see more structure in bright sources, lower it to bring out
# faint ones.
STRETCH = 'arcsinh'
CH2_SIGMA_RANGE = (-2, 25)
HST_SIGMA_RANGE = (0, 12)
# Gaussian sigma (in 0.04" pixels) used to smooth the displayed HST image so that faint galaxies
# stand out from the noise; 0 turns smoothing off
HST_SMOOTH_PIXELS = 2

VIEWS = ('core', 'intermediate', 'wide')
CORE_RADIUS_ARCMIN = 1.25
# Center (11:42:45.95 +15:27:27) and radius of the 'intermediate' view of the members and the JWST sources
MEMBERS_INTERMEDIATE_CENTER = ((11 + 42 / 60 + 45.95 / 3600) * 15, 15 + 27 / 60 + 27 / 3600)
MEMBERS_INTERMEDIATE_RADIUS_ARCMIN = 2.25
WIDE_PADDING = 1.05  # blank margin around the 'wide' view
# The 'closeup' view needs a center, so it is only made by scripts that import this one
CLOSEUP_RADIUS_ARCSEC = 15
# Scale bar length (arcsec) and marker area relative to the facility script, for each view
SCALE_BARS = {'closeup': 5, 'core': 30, 'intermediate': 60, 'wide': 60}
MARKER_SCALES = {'closeup': 2.0, 'core': 2.0, 'intermediate': 1.0, 'wide': 0.6}
MARKER_LINEWIDTH = 1.2
# Thin black outline that keeps the yellow BCG marker visible on the light images
BCG_OUTLINE = [Stroke(linewidth=MARKER_LINEWIDTH + 1.6, foreground='black'), Normal()]
FIGSIZE = (16, 8)
# left, bottom, width, height; the panels must be square for both to show the same area of sky
PANELS = [[0.06, 0.08, 0.42, 0.84], [0.55, 0.08, 0.42, 0.84]]
# -------------------------------------------------------------------------------------------- #
def load_ch2():
    """Read the ch2 image and resample it to north up (it is rotated by ~64 deg on disk)."""
    with fits.open(CH2_PATH) as hdu:
        image = (hdu[0].data, WCS(hdu[0].header).celestial)
    wcs, shape = find_optimal_celestial_wcs([image], auto_rotate=False)
    data, _ = reproject_interp(image, wcs, shape_out=shape)
    return fits.PrimaryHDU(data=data, header=wcs.to_header())


def load_hst():
    """Read and smooth the HST image (already north up); pixels with no exposure become NaN."""
    with fits.open(HST_PATH) as hdu:
        exposed = hdu['WHT'].data > 0
        data = np.where(exposed, hdu['SCI'].data, 0).astype('float32')
        header = WCS(hdu['SCI'].header).celestial.to_header()
    if HST_SMOOTH_PIXELS:
        # Dividing by the smoothed mask keeps the image edges from fading out
        weight = gaussian_filter(exposed.astype('float32'), HST_SMOOTH_PIXELS)
        data = gaussian_filter(data, HST_SMOOTH_PIXELS) / np.where(exposed, weight, 1)
    data[~exposed] = np.nan
    return fits.PrimaryHDU(data=data, header=header)


def get_display_range(data, sigma_range):
    """Turn a range in background sigma into image units."""
    # Every 5th pixel is plenty for the background statistics and much faster for HST
    sample = data[::5, ::5]
    _, median, sigma = sigma_clipped_stats(sample[np.isfinite(sample)])
    return median + sigma_range[0] * sigma, median + sigma_range[1] * sigma


def get_wide_view(specz, images):
    """Center and radius (deg) of the square that encloses every source and both images."""
    ra, dec = [np.asarray(specz['RA'], dtype=float)], [np.asarray(specz['Dec'], dtype=float)]
    for hdu in images:
        corners = WCS(hdu.header).calc_footprint(axes=hdu.data.shape[::-1])
        ra.append(corners[:, 0])
        dec.append(corners[:, 1])
    ra, dec = np.concatenate(ra), np.concatenate(dec)
    ra_center, dec_center = (ra.min() + ra.max()) / 2, (dec.min() + dec.max()) / 2
    half_width = np.ptp(ra) / 2 * np.cos(np.radians(dec_center))
    return ra_center, dec_center, WIDE_PADDING * max(half_width, np.ptp(dec) / 2)


def get_image_view(hdu):
    """Center and radius (deg) of the square that just encloses the data of a north up image."""
    has_data = np.isfinite(hdu.data)
    rows, columns = np.flatnonzero(has_data.any(axis=1)), np.flatnonzero(has_data.any(axis=0))
    # Outer edges of the first and last pixels that have data
    x0, x1 = columns[0] - 0.5, columns[-1] + 0.5
    y0, y1 = rows[0] - 0.5, rows[-1] + 0.5
    wcs = WCS(hdu.header)
    ra, dec = wcs.all_pix2world((x0 + x1) / 2, (y0 + y1) / 2, 0)
    radius = max(x1 - x0, y1 - y0) / 2 * proj_plane_pixel_scales(wcs)[0]
    return float(ra), float(dec), radius


def get_view(source_set, view, specz, ch2, hst, center=None):
    """Center RA, Dec and radius (all in deg) of the area of sky shown in both panels."""
    if view == 'closeup':
        return (*center, CLOSEUP_RADIUS_ARCSEC / 3600)
    if view == 'core':
        return (*by_eye_center, CORE_RADIUS_ARCMIN / 60)
    if view == 'wide':
        return get_wide_view(specz, [ch2, hst])
    if source_set in ('members', 'jwst'):
        return (*MEMBERS_INTERMEDIATE_CENTER, MEMBERS_INTERMEDIATE_RADIUS_ARCMIN / 60)
    return get_image_view(ch2)


def add_specz_markers(img, specz, marker_scale, extra_groups=()):
    """
    Overlay the spec-z sources as open markers by facility and return the legend entries.
    extra_groups are drawn on top, as (sources, color, marker, size, label) like split_by_type.
    """
    handles = []
    for sources, color, marker, size, label in [*split_by_type(specz), *extra_groups]:
        if not len(sources):
            continue
        effects = BCG_OUTLINE if label == 'BCG' else None
        img.show_markers(
            np.asarray(sources['RA'], dtype=float),
            np.asarray(sources['Dec'], dtype=float),
            coords_frame='world',
            s=size * marker_scale,
            marker=marker,
            facecolor='none',
            edgecolor=color,
            linewidth=MARKER_LINEWIDTH,
            path_effects=effects,
        )
        # Legend markersize is a width in points, the square root of the scatter size
        handles.append(Line2D(
            [], [], ls='none', marker=marker, markersize=np.sqrt(size),
            markerfacecolor='none', markeredgecolor=color, markeredgewidth=MARKER_LINEWIDTH,
            label=label, path_effects=effects,
        ))
    return handles


def plot_specz_images(
    source_set, view, ch2, hst, extra_groups=(), output_name=None, center=None,
):
    """
    Make the 2 panel figure for one source set (see SPECZ_PATHS) and view (see VIEWS).
    extra_groups adds sources that are not in the catalog (see add_specz_markers) and output_name
    replaces the default file name. center is the (RA, Dec) in deg of the 'closeup' view.
    """
    specz = Table.read(SPECZ_PATHS[source_set])
    ra, dec, radius = get_view(source_set, view, specz, ch2, hst, center)

    figure = plt.figure(figsize=FIGSIZE)
    panels = [
        (ch2, 'Spitzer/IRAC ch2 (4.5 $\\mu$m)', CH2_SIGMA_RANGE),
        (hst, 'HST WFC3/UVIS F814W', HST_SIGMA_RANGE),
    ]
    for (hdu, title, sigma_range), position in zip(panels, PANELS):
        img = aplpy.FITSFigure(hdu, figure=figure, subplot=position)
        vmin, vmax = get_display_range(hdu.data, sigma_range)
        # Inverted grayscale: dark sources on a light sky, so the colored markers stand out
        img.show_grayscale(vmin=vmin, vmax=vmax, stretch=STRETCH, invert=True)
        img.recenter(ra, dec, radius=radius)
        handles = add_specz_markers(img, specz, MARKER_SCALES[view], extra_groups)
        # Below the panel, so that the legend never hides a source
        img.ax.legend(
            handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.05), ncol=len(handles),
            frameon=False,
        )
        img.ax.tick_params(axis='both', which='both', direction='in', color='k')
        img.axis_labels.hide()
        img.set_title(title)
        add_scale_bar(img.ax, proj_plane_pixel_scales(img._wcs)[0], SCALE_BARS[view])

    output_path = OUTPUT_DIR / (output_name or OUTPUT_NAMES[source_set].format(view=view))
    figure.savefig(output_path, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(figure)
    print(f'Saved figure to: {output_path}')


if __name__ == '__main__':
    source_sets = sys.argv[1:] or list(SPECZ_PATHS)
    for source_set in source_sets:
        if source_set not in SPECZ_PATHS:
            sys.exit(f'Unknown source set {source_set!r}, choose from {list(SPECZ_PATHS)}')

    ch2_hdu, hst_hdu = load_ch2(), load_hst()
    for source_set in source_sets:
        counts = {label: len(s) for s, *_, label in split_by_type(Table.read(SPECZ_PATHS[source_set]))}
        print(f'{source_set}: {counts}')
        for view in VIEWS:
            plot_specz_images(source_set, view, ch2_hdu, hst_hdu)
