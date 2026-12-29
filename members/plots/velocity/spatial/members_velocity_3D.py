"""
Interactive 3D plot of the spec-z members: position offset from the BCG (RA, Dec) versus
delta_v_pec_nonrel_biweight, using the same velocity colors and good/poor quality split as the right panel
of plot_members_galdens_velocity.py.

Good quality (Q != 1) members are stars and poor quality (Q == 1) members are filled triangles;
their size grows with |delta_v| and the colors follow a symmetric-log RdBu_r scale. The BCG is a
square with the same velocity color and size scaling. The XMM Main and West peaks (x) and the MC1 center (cross) are placed at zero
velocity with the coordinates and colors of plot_galaxies_ICM_centers.py. Hovering a point shows
its ID, Spec-z, Q, RA, Dec and delta_v (or the name and RA, Dec of a center).

Plotly has no star or triangle 3D marker, so these shapes are text glyphs (always facing the
camera) over invisible markers that provide the hover boxes.

Usage: python members_velocity_3D.py
Saves an HTML file in the 3D folder next to this script and opens it in the browser.
"""
from pathlib import Path
import sys

import numpy as np
import plotly.graph_objects as go
from astropy.coordinates import SkyCoord
from astropy.table import Table
from matplotlib import colormaps
from matplotlib.colors import SymLogNorm, to_hex

# Reuse the paths and the quality split of the photz/spec-z plot so the figures stay consistent
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'photz_specz'))
from plot_photz_specz_members import SPECZ_PATHS, split_by_quality  # noqa: E402

# Coordinates, colors and shapes of the ICM/galaxy centers come from the multi-wavelength figure
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'multi-wavelength_figures/scripts'))
from plot_galaxies_ICM_centers import (  # noqa: E402
    MARKERS as CENTER_MARKERS,
    MC1_CENTERS_PATH,
    XRAY_MAIN,
    XRAY_WEST,
)

OUTPUT_PATH = Path(__file__).resolve().parent / '3D' / 'MOO_1142_specz_members_velocity_3D.html'

# Same velocity scale as the 2D right panel
VELOCITY_RANGE = (-4500, 4500)
VELOCITY_LINTHRESH = 350
VELOCITY_TICKS = [-4000, -1000, 0, 1000, 4000]

VELOCITY_CMAP = colormaps['RdBu_r']

# Glyph font sizes in pixels for |delta_v| = 0 up to the colorbar limit (triangles look larger
# than stars at equal size, so their range is smaller)
STAR_SIZE_RANGE = (22, 44)
TRIANGLE_SIZE_RANGE = (16, 34)
# The BCG is a native Plotly square marker (diameter in pixels)
BCG_SIZE_RANGE = (18, 36)
# Plotly draws a cross smaller than an x of the same size, so the sizes differ to look equal
CENTER_MARKER_SIZES = {'x': 6, 'cross': 10}
# Plotly 3D symbols of the center markers (the XMM peaks are x's here, unlike the 2D figure)
CENTER_SYMBOLS = {'xmm_main': 'x', 'xmm_west': 'x', 'mc1': 'cross'}
# The same shapes as text for the legend entries
CENTER_LEGEND_GLYPHS = {'xmm_main': '\u2715', 'xmm_west': '\u2715', 'mc1': '\u271a'}
# Size of the invisible markers that receive the hover
HOVER_MARKER_SIZE = 10
STAR, TRIANGLE = '\u2605', '\u25b2'
# Hollow twins of the filled glyphs, drawn in black over them to give the black outline
OUTLINE_GLYPHS = {STAR: '\u2606', TRIANGLE: '\u25b3'}

HOVER_TEMPLATE = (
    '<b>%{customdata[0]}</b><br>'
    'Spec-z = %{customdata[1]:.4f}<br>'
    'Q = %{customdata[2]}<br>'
    'RA = %{customdata[3]:.5f}<br>'
    'Dec = %{customdata[4]:.5f}<br>'
    'Δv = %{customdata[5]:.0f} km/s'
    '<extra></extra>'
)
# -------------------------------------------------------------------------------------------- #
def get_offsets(sources, bcg):
    """Offsets from the BCG in arcmin: x increases toward the East, y toward the North."""
    ra_bcg, dec_bcg = float(bcg['RA'][0]), float(bcg['Dec'][0])
    ra = np.asarray(sources['RA'], dtype=float)
    dec = np.asarray(sources['Dec'], dtype=float)
    d_ra = (ra - ra_bcg) * np.cos(np.deg2rad(dec_bcg)) * 60
    d_dec = (dec - dec_bcg) * 60
    return d_ra, d_dec


def get_customdata(sources):
    """Columns shown in the hover box, in the order used by HOVER_TEMPLATE."""
    return np.column_stack([
        [str(i).strip() for i in sources['ID']],
        np.asarray(sources['Spec-z'], dtype=float),
        [str(q).strip() for q in sources['Q']],
        np.asarray(sources['RA'], dtype=float),
        np.asarray(sources['Dec'], dtype=float),
        np.asarray(sources['delta_v_pec_nonrel_biweight'], dtype=float),
    ]).astype(object)


def glyph_trace(x, y, z, glyph, colors, sizes, group, customdata, color_values=None):
    """
    Filled text glyphs (stars, triangles) over invisible markers that provide the hover boxes,
    plus a black hollow copy of the glyph on top as the outline. Returns both traces.
    """
    marker = dict(size=HOVER_MARKER_SIZE, opacity=0)
    if color_values is not None:
        # Gives the figure its colorbar; the markers themselves stay invisible
        marker.update(color=color_values, coloraxis='coloraxis')
    fill = go.Scatter3d(
        x=x, y=y, z=z,
        mode='markers+text',
        legendgroup=group,
        showlegend=False,
        text=glyph,
        textposition='middle center',
        textfont=dict(color=colors, size=sizes),
        customdata=customdata,
        hovertemplate=HOVER_TEMPLATE,
        marker=marker,
    )
    outline = go.Scatter3d(
        x=x, y=y, z=z,
        mode='text',
        legendgroup=group,
        showlegend=False,
        text=OUTLINE_GLYPHS[glyph],
        textposition='middle center',
        textfont=dict(color='black', size=sizes),
        hoverinfo='skip',
    )
    return [fill, outline]


def legend_entry(group, glyph, color):
    """Legend entry showing the glyph in its name (toggles the group); its marker is transparent."""
    return go.Scatter3d(
        x=[None], y=[None], z=[None],
        mode='markers',
        name=f'<span style="color:{color}">{glyph}</span> {group}',
        legendgroup=group,
        marker=dict(color='rgba(0,0,0,0)'),
    )


def make_member_trace(sources, bcg, norm, group, glyph, size_range):
    """Spec-z members as glyphs colored by delta_v and sized by |delta_v|."""
    delta_v = np.asarray(sources['delta_v_pec_nonrel_biweight'], dtype=float)
    d_ra, d_dec = get_offsets(sources, bcg)
    size_min, size_max = size_range
    fraction = np.clip(np.abs(delta_v) / VELOCITY_RANGE[1], 0, 1)
    colors = [to_hex(VELOCITY_CMAP(value)) for value in norm(delta_v)]
    return glyph_trace(
        d_ra, d_dec, delta_v, glyph, colors, size_min + (size_max - size_min) * fraction,
        group, get_customdata(sources), color_values=norm(delta_v),
    )


def make_bcg_trace(bcg, norm, group='BCG'):
    """
    The BCG as a square at the origin of the offsets, colored and sized by delta_v, plus an open
    black square on top as the outline (filled 3D markers do not draw their own outline).
    """
    delta_v = np.asarray(bcg['delta_v_pec_nonrel_biweight'], dtype=float)
    size_min, size_max = BCG_SIZE_RANGE
    fraction = np.clip(np.abs(delta_v) / VELOCITY_RANGE[1], 0, 1)
    sizes = size_min + (size_max - size_min) * fraction
    fill = go.Scatter3d(
        x=[0], y=[0], z=delta_v,
        mode='markers',
        legendgroup=group,
        showlegend=False,
        customdata=get_customdata(bcg),
        hovertemplate=HOVER_TEMPLATE,
        marker=dict(
            symbol='square', size=sizes, color=norm(delta_v), coloraxis='coloraxis', opacity=1,
        ),
    )
    outline = go.Scatter3d(
        x=[0], y=[0], z=delta_v,
        mode='markers',
        legendgroup=group,
        showlegend=False,
        hoverinfo='skip',
        marker=dict(
            symbol='square-open', size=sizes, color='black', opacity=1, line=dict(color='black', width=6),
        ),
    )
    return [fill, outline]


def get_center_coords():
    """XMM Main, XMM West and MC1 center as SkyCoords, keyed as in CENTER_MARKERS."""
    mc1_row = Table.read(MC1_CENTERS_PATH, format='ascii.csv')[0]
    return {
        'xmm_main': XRAY_MAIN,
        'xmm_west': XRAY_WEST,
        'mc1': SkyCoord(
            float(mc1_row['MC1_new_center_ra']), float(mc1_row['MC1_new_center_dec']), unit='deg'
        ),
    }


def make_center_traces(bcg):
    """The XMM peaks (x) and the MC1 center (cross) at zero velocity."""
    traces = []
    for key, coord in get_center_coords().items():
        label, color, _, _ = CENTER_MARKERS[key]
        symbol = CENTER_SYMBOLS[key]
        d_ra, d_dec = get_offsets({'RA': [coord.ra.deg], 'Dec': [coord.dec.deg]}, bcg)
        hover = (
            f'<b>{label}</b><br>RA = {coord.ra.deg:.5f}<br>Dec = {coord.dec.deg:.5f}<extra></extra>'
        )
        traces.append(go.Scatter3d(
            x=d_ra, y=d_dec, z=[0], mode='markers', legendgroup=label, showlegend=False,
            hovertemplate=hover,
            marker=dict(symbol=symbol, size=CENTER_MARKER_SIZES[symbol], color=color),
        ))
        traces.append(legend_entry(label, CENTER_LEGEND_GLYPHS[key], color))
    return traces


def build_figure():
    """The 3D figure (also used by members_velocity_3D_gif.py)."""
    specz = Table.read(SPECZ_PATHS['all'])
    is_bcg = np.asarray(specz['BCG'], dtype=bool)
    if is_bcg.sum() != 1:
        raise ValueError(f'Expected exactly one BCG in the spec-z table, found {is_bcg.sum()}')
    bcg = specz[is_bcg]
    good, poor = split_by_quality(specz[~is_bcg])

    norm = SymLogNorm(
        linthresh=VELOCITY_LINTHRESH, linscale=1, vmin=VELOCITY_RANGE[0], vmax=VELOCITY_RANGE[1]
    )
    figure = go.Figure([
        *make_member_trace(good, bcg, norm, 'Q != 1', STAR, STAR_SIZE_RANGE),
        *make_member_trace(poor, bcg, norm, 'Q == 1', TRIANGLE, TRIANGLE_SIZE_RANGE),
        *make_bcg_trace(bcg, norm),
        legend_entry('Q != 1', STAR, 'black'),
        legend_entry('Q == 1', TRIANGLE, 'black'),
        legend_entry('BCG', '\u25a0', 'black'),
        *make_center_traces(bcg),
    ])

    # The colors are the normalized (symlog) velocities, so the colorbar ticks are placed at the
    # normalized positions but labeled with the velocities
    figure.update_layout(
        title='MOO 1142+1527 spec-z members',
        coloraxis=dict(
            colorscale='RdBu_r',
            cmin=0,
            cmax=1,
            colorbar=dict(
                title='Δv [km/s]',
                x=0.99,
                xanchor='right',
                tickmode='array',
                tickvals=[float(norm(tick)) for tick in VELOCITY_TICKS],
                ticktext=[str(tick) for tick in VELOCITY_TICKS],
            ),
        ),
        legend=dict(x=0.01, xanchor='left', y=0.99, yanchor='top'),
        scene=dict(
            xaxis=dict(title='ΔRA [arcmin] (East)', autorange='reversed'),
            yaxis=dict(title='ΔDec [arcmin] (North)'),
            zaxis=dict(title='Δv [km/s]'),
            # Keep the sky plane square and the velocity axis at half the height
            aspectmode='manual',
            aspectratio=dict(x=1, y=1, z=0.6),
        ),
    )
    return figure


def members_velocity_3D():
    """Build the interactive figure, save it to OUTPUT_PATH and open it in the browser."""
    figure = build_figure()
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    figure.write_html(OUTPUT_PATH, auto_open=True)
    print(f'Saved figure to: {OUTPUT_PATH}')


if __name__ == '__main__':
    members_velocity_3D()
