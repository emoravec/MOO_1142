"""
Compare the M2 residual maps (minkasi niter_1) of several WITCH fits of MOOJ1142 side by side, on one colour scale.

Each map is smoothed with an inverse-variance weighted gaussian, and a second row shows the smoothed residual over its
white-noise error (from the weights map, so it ignores correlated noise and overstates the S/N of large scales).
Panels are on RA/Dec axes with east (increasing RA) to the left. The main cluster centre, the point source and the
west subcluster centre are marked, with a circle of the XMM subcluster r_c.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import yaml
from astropy.io import fits
from astropy.wcs import WCS
from matplotlib.patches import Circle
from scipy.ndimage import gaussian_filter

ARCSEC = 1 / 3600.0


def load(run_dir: Path) -> tuple[np.ndarray, np.ndarray, fits.Header]:
    """
    Load a run's M2 residual map and weights.

    Parameters
    ----------
    run_dir : Path
        The fit's output directory (holding mustang2/residual).

    Returns
    -------
    resid : np.ndarray
        Residual map in K_RJ.
    weights : np.ndarray
        Its white-noise weights (1 / variance per pixel).
    header : fits.Header
        The map header.
    """
    d = run_dir / "mustang2" / "residual"
    with fits.open(d / "niter_1.fits") as h:
        resid, header = h[0].data.astype(float), h[0].header
    return resid, fits.getdata(d / "weights.fits").astype(float), header


def smooth(
    m: np.ndarray, w: np.ndarray, sigma_pix: float
) -> tuple[np.ndarray, np.ndarray]:
    """
    Inverse-variance weighted gaussian smoothing.

    Parameters
    ----------
    m : np.ndarray
        Map.
    w : np.ndarray
        Weights (1 / variance), 0 off the map.
    sigma_pix : float
        Gaussian sigma in pixels.

    Returns
    -------
    sm : np.ndarray
        Smoothed map, NaN where there is no weight.
    err : np.ndarray
        Its white-noise error.
    """
    num = gaussian_filter(m * w, sigma_pix)
    den = gaussian_filter(w, sigma_pix)
    # Var of sum_i k_i w_i m_i / sum_i k_i w_i is sum_i k_i^2 w_i / (sum_i k_i w_i)^2, and convolving with k^2 is
    # convolving with a gaussian of sigma / sqrt(2) times 1 / (4 pi sigma^2)
    k2 = gaussian_filter(w, sigma_pix / np.sqrt(2)) / (4 * np.pi * sigma_pix**2)
    ok = den > 1e-3 * den.max()
    sm = np.where(ok, num / np.where(ok, den, 1), np.nan)
    err = np.where(ok, np.sqrt(k2) / np.where(ok, den, 1), np.nan)
    return sm, err


def centres(run_dir: Path) -> dict[str, tuple[float, float]]:
    """
    RA/Dec (deg) of the main cluster, point source and subcluster of a run, from its config and MCMC results.

    Parameters
    ----------
    run_dir : Path
        The fit's output directory.

    Returns
    -------
    dict[str, tuple[float, float]]
        Map name -> (ra, dec).
    """
    cfg = yaml.safe_load(open(run_dir / "config.yaml"))
    ra0 = float(cfg["coords"]["x0"].split("*")[0].strip("("))
    dec0 = float(cfg["coords"]["y0"].split("*")[0].strip("("))
    res = yaml.safe_load(open(run_dir / "results_mcmc.yaml"))

    def at(dx: float, dy: float) -> tuple[float, float]:
        # WITCH offsets: arcsec, x positive towards increasing RA
        return ra0 + dx * ARCSEC / np.cos(np.radians(dec0)), dec0 + dy * ARCSEC

    sub = res["cluster_model"]["structures"]["sph_isobeta"]["parameters"]
    ps = res["ps_model"]["structures"]["ps_gauss"]["parameters"]
    return {
        "main": at(0.0, 0.0),
        "ps": at(ps["dx_g"]["value"][0], ps["dy_g"]["value"][0]),
        "sub": at(sub["x0"]["value"][0], sub["y0"]["value"][0]),
    }


def main() -> None:
    """Plot the residual comparison."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--run",
        nargs=2,
        action="append",
        metavar=("LABEL", "DIR"),
        required=True,
        help="A fit to show: its label and output directory. Repeat for each fit.",
    )
    p.add_argument("--out", type=Path, required=True, help="Output PNG")
    p.add_argument(
        "--smooth", type=float, default=10.0, help="Smoothing FWHM in arcsec"
    )
    p.add_argument(
        "--half", type=float, default=150.0, help="Half width of the panels in arcsec"
    )
    p.add_argument(
        "--rc", type=float, default=23.9, help="Radius of the subcluster circle (arcsec)"
    )
    p.add_argument("--vlim", type=float, default=None, help="Colour limit in uK_RJ")
    p.add_argument("--debug", action="store_true", help="Only the first run")
    args = p.parse_args()
    runs = args.run[:1] if args.debug else args.run

    maps = []
    for label, d in runs:
        resid, w, hdr = load(Path(d))
        pix = abs(hdr["CDELT1"]) * 3600
        sm, err = smooth(resid, w, args.smooth / 2.3548 / pix)
        maps.append((label, sm, err, hdr, centres(Path(d))))

    # Cutout around the main cluster centre, offset removed using the cutout's median
    hdr = maps[0][3]
    wcs = WCS(hdr).celestial
    cx, cy = wcs.world_to_pixel_values(*maps[0][4]["main"])
    half = int(round(args.half / pix))
    sl = (
        slice(int(cy) - half, int(cy) + half + 1),
        slice(int(cx) - half, int(cx) + half + 1),
    )
    cut_wcs = wcs[sl]
    cuts = []
    for label, sm, err, _, cen in maps:
        c = sm[sl] - np.nanmedian(sm[sl])
        cuts.append((label, c * 1e6, c / err[sl], cen))
    vlim = args.vlim or np.nanpercentile(np.abs(np.array([c[1] for c in cuts])), 99.5)
    print(f"colour limit {vlim:.0f} uK_RJ, pixel {pix:.1f}\", smoothing FWHM {args.smooth}\"")

    n = len(cuts)
    fig, axs = plt.subplots(
        2,
        n,
        figsize=(4.6 * n + 1.2, 9.4),
        subplot_kw={"projection": cut_wcs},
        squeeze=False,
    )
    for j, (label, uk, snr, cen) in enumerate(cuts):
        for i, (img, lim, cmap) in enumerate(
            [(uk, vlim, "RdBu_r"), (snr, 5.0, "RdBu_r")]
        ):
            ax = axs[i, j]
            ax.imshow(img, origin="lower", cmap=cmap, vmin=-lim, vmax=lim)
            ax.contour(
                snr, levels=[-4, -3, 3, 4], colors="k", linewidths=0.5, alpha=0.6
            )
            if cut_wcs.pixel_scale_matrix[0, 0] > 0:
                ax.invert_xaxis()
            tr = ax.get_transform("world")
            ax.plot(*cen["main"], "+", color="k", ms=12, mew=1.5, transform=tr)
            ax.plot(*cen["ps"], "x", color="g", ms=8, mew=1.5, transform=tr)
            ax.plot(*cen["sub"], "+", color="m", ms=12, mew=1.5, transform=tr)
            ax.add_patch(
                Circle(
                    cen["sub"],
                    args.rc * ARCSEC,
                    edgecolor="m",
                    facecolor="none",
                    lw=1.0,
                    ls="--",
                    transform=tr,
                )
            )
            ax.coords[0].set_ticks(number=3)
            ax.set_xlabel("RA")
            ax.set_ylabel("Dec" if j == 0 else " ")
            if j:
                ax.coords[1].set_ticklabel_visible(False)
            if i == 0:
                ax.set_title(label, pad=10)
        if j == n - 1:
            fig.colorbar(
                axs[0, j].images[0], ax=axs[0, :], label=r"residual ($\mu$K$_{\rm RJ}$)", shrink=0.85
            )
            fig.colorbar(
                axs[1, j].images[0], ax=axs[1, :], label="S/N (white noise)", shrink=0.85
            )
    fig.suptitle(
        f"MOOJ1142 M2 residuals, smoothed to {args.smooth:.0f}\" FWHM; + main centre, x point source, "
        f"magenta: subcluster centre and r = {args.rc}\"; contours at S/N ±3, ±4",
        fontsize=10,
    )
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    print(f"saved {args.out}")


if __name__ == "__main__":
    main()
