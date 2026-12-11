"""
GIF of the 3D spec-z member velocity plot (members_velocity_3D.py) seen from a camera that orbits
the cluster, for presentations.

The camera makes one full turn in azimuth at a low elevation, so the plot is seen mostly side-on
(velocity axis vertical). The elevation oscillates around ELEVATION_MEAN_DEG by
ELEVATION_SWING_DEG for a little depth; set ELEVATION_SWING_DEG = 0 for a flat spin. The last
frame leads back into the first, so the GIF loops seamlessly.

Usage: python members_velocity_3D_gif.py
Frames are rendered with Kaleido (a headless Chrome), which takes a few seconds per frame.
"""
import io
from pathlib import Path
import warnings

import kaleido
import numpy as np
from PIL import Image

from members_velocity_3D import build_figure

warnings.filterwarnings('ignore', message='The kopts argument is ignored')

OUTPUT_PATH = Path(__file__).resolve().parent / '3D' / 'MOO_1142_specz_members_velocity_3D.gif'

N_FRAMES = 180
FRAME_DURATION_S = 0.05
WIDTH, HEIGHT = 1000, 700
# Distance of the camera from the center in Plotly scene units
CAMERA_DISTANCE = 1.9
ELEVATION_MEAN_DEG = 8
ELEVATION_SWING_DEG = 6
# Azimuth of the first frame (that of the default HTML view)
START_AZIMUTH_DEG = 45
# -------------------------------------------------------------------------------------------- #
def camera_eye(frame):
    """Camera position for a frame: azimuth turns 360 deg, elevation oscillates once."""
    phase = 2 * np.pi * frame / N_FRAMES
    azimuth = np.deg2rad(START_AZIMUTH_DEG) + phase
    elevation = np.deg2rad(ELEVATION_MEAN_DEG + ELEVATION_SWING_DEG * np.sin(phase))
    return dict(
        x=CAMERA_DISTANCE * np.cos(elevation) * np.cos(azimuth),
        y=CAMERA_DISTANCE * np.cos(elevation) * np.sin(azimuth),
        z=CAMERA_DISTANCE * np.sin(elevation),
    )


def members_velocity_3D_gif():
    """Render the frames and save the GIF to OUTPUT_PATH."""
    figure = build_figure()
    # Reuse one browser for every frame instead of starting it each time
    kaleido.start_sync_server()
    try:
        frames = []
        for frame in range(N_FRAMES):
            figure.update_layout(scene_camera=dict(eye=camera_eye(frame)))
            png = figure.to_image(format='png', width=WIDTH, height=HEIGHT)
            # Each frame gets its own 256-color palette so the colorbar stays smooth
            frames.append(Image.open(io.BytesIO(png)).convert('RGB').convert(
                'P', palette=Image.Palette.ADAPTIVE, colors=256, dither=Image.Dither.NONE
            ))
            print(f'Rendered frame {frame + 1}/{N_FRAMES}', end='\r')
    finally:
        kaleido.stop_sync_server()

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(
        OUTPUT_PATH, save_all=True, append_images=frames[1:], duration=int(FRAME_DURATION_S * 1000),
        loop=0, disposal=1,
    )
    print(f'\nSaved GIF to: {OUTPUT_PATH}')


if __name__ == '__main__':
    members_velocity_3D_gif()
