"""Plot velocity offset against projected MC1 distance for the good quality spec-z members."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

LOCATION = Path(__file__).resolve().parent
MEMBERS_FILE = LOCATION.parents[2] / 'specz/pyrostat/MOO_1142+1527.speczs.goodQ.members.fits'
OUTPUT_FILE = LOCATION / 'MOO_1142_members_phase_space.pdf'


def plot_phase_space():
    """Plot the good quality members using the biweight distance and velocity."""
    members = Table.read(MEMBERS_FILE)
    bcg = np.asarray(members['BCG'], dtype=bool)
    distance = np.asarray(members['D_Mpc_biweight'], dtype=float)
    velocity = np.asarray(members['delta_v_pec_nonrel_biweight'], dtype=float)

    fig, ax = plt.subplots(figsize=(7, 6))
    for mask, marker, label, color, size in (
        (~bcg, 'o', 'Members', 'black', 55),
        (bcg, '*', 'BCG', 'C2', 150),
    ):
        ax.scatter(distance[mask], velocity[mask], marker=marker, label=label, color=color, s=size)
    ax.axhline(0, color='black', linewidth=0.8, linestyle='--')
    ax.set_xlabel('Projected clustercentric distance (Mpc)')
    ax.set_ylabel('Velocity Offset (km/s)')
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT_FILE, format='pdf', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'{MEMBERS_FILE.name}: {len(members)} members -> {OUTPUT_FILE}')


if __name__ == '__main__':
    plot_phase_space()
