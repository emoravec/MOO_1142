"""
Compare the SZ and X-ray pressure profiles of MOO 1142 and represent the error with 90% confidence intervals.

Same as compare_xray_SZ_pressure_profiles_errors.py, but the SZ side comes from the MCMC chains of the
M2 + ACT joint fit (WITCH's samples_mcmc.npz) instead of draws from the M2 fit covariance.
Set the two paths below (xmm_state_path, m2_samples_path) and run: python compare_xray_SZ_pressure_profiles_joint_fit.py

Created in 2026-12.
"""
from __future__ import annotations

# Standard-library imports.
import builtins
from datetime import date
import sys
from pathlib import Path

from astropy import units as u
from astropy.cosmology import Planck18

import dill
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import numpy.random._pickle as numpy_random_pickle
import scipy.special

try:
    from .profile_models import gNFW, iso_beta
except ImportError:
    from profile_models import gNFW, iso_beta

# -------------------------------------------------------------------------------------------- #
location = Path(__file__).resolve().parent

# Globally relevant constants and parameters.
z = 1.189
kpc_per_arcsec = Planck18.kpc_proper_per_arcmin(z).to(u.kpc / u.arcsec).value
R_values = np.arange(0.1, 100.0, 0.1)
PROFILE_SAMPLE_COUNT = 1000

# XMM profile information
xmm_fit_dir = location.parent / "XMM/Barbavara_fit_2026-04"
xmm_state_path = xmm_fit_dir / "gnfw_circ+beta_circ_acfixed_NESTED/pmc_final.state"
ALPHA_MAIN = 2.26
GAMMA_MAIN = 0.465
F_S_MAIN = 1.632e4
F_S_SUB = 2.597e5
KT_MAIN_KEV = 6.76
KT_SUB_KEV = 7.13
XMM_PIXEL_SCALE_ARCSEC = 2.5

# M2 + ACT joint fit information: the fit's samples_mcmc.npz (in the fit/ folder of the Dropbox package).
# The joint fit fixes the main cluster gNFW alpha and gamma to the XMM values above.
m2_samples_path = location.parent / "fit/samples_mcmc.npz"
M2_LABEL = "M2+ACT joint"

# Where the figure goes.
output_dir = location / "plots/pressure"
# -------------------------------------------------------------------------------------------- #
def load_xmm_state(state_path: Path) -> dict:
    # Provenance: standalone 90% CL script.
    # Intent: load the saved pocoMC state outside the original notebook session by patching the
    # legacy objects expected by the serialized RNG payload.
    """Load the saved pocoMC state with compatibility shims for this environment."""
    sys.modules["__builtin__"] = builtins
    original_randomstate_ctor = numpy_random_pickle.__randomstate_ctor
    original_bitgen_ctor = numpy_random_pickle.__bit_generator_ctor

    def patched_randomstate_ctor(bit_generator_name: str = "MT19937", *args):
        # Ignore extra pickle args so older numpy random-state payloads still load.
        return original_randomstate_ctor(bit_generator_name)

    def patched_bitgen_ctor(bit_generator_name: str = "MT19937", *args):
        # Ignore extra pickle args for the bit-generator payload as well.
        return original_bitgen_ctor(bit_generator_name)

    numpy_random_pickle.__randomstate_ctor = patched_randomstate_ctor
    numpy_random_pickle.__bit_generator_ctor = patched_bitgen_ctor
    try:
        with state_path.open("rb") as file_handle:
            return dill.load(file_handle)
    finally:
        numpy_random_pickle.__randomstate_ctor = original_randomstate_ctor
        numpy_random_pickle.__bit_generator_ctor = original_bitgen_ctor

def get_xmm_posterior_samples(state_path: Path, sample_count: int) -> np.ndarray:
    # Provenance: adapted from radial_profile_and_uncert_n.ipynb posterior access.
    # Intent: reconstruct the same posterior tail used for the notebook pressure-profile summaries,
    # but from the serialized state instead of a live sampler object.
    """Return the tail of the saved posterior samples used for the notebook profiles."""
    state = load_xmm_state(state_path)
    samples = state["particles"].get("x", flat=True)
    return samples[-sample_count:]

def compute_profile_percentiles(
    p_profiles_main: list[np.ndarray],
    p_profiles_sub: list[np.ndarray],
) -> dict[str, np.ndarray]:
    """Summarize main and subcluster pressure-profile ensembles with 90% intervals."""
    p_p5_main, p_p50_main, p_p95_main = np.percentile(p_profiles_main, [5, 50, 95], axis=0)
    p_p5_sub, p_p50_sub, p_p95_sub = np.percentile(p_profiles_sub, [5, 50, 95], axis=0)

    return {
        "P_p5_main": p_p5_main,
        "P_p50_main": p_p50_main,
        "P_p95_main": p_p95_main,
        "P_p5_sub": p_p5_sub,
        "P_p50_sub": p_p50_sub,
        "P_p95_sub": p_p95_sub,
    }

def compute_xmm_pressure_profiles(samples: np.ndarray, r_vals: np.ndarray) -> dict[str, np.ndarray]:
    # Provenance: adapted from radial_profile_and_uncert_n.ipynb, posterior-profile construction.
    # Intent: turn each posterior sample into a main-cluster and west-subcluster pressure profile,
    # then summarize the ensemble with the same 5/50/95 percentile curves used in the notebook.
    """Build the XMM median and 90% interval pressure profiles for both subclusters."""
    p_profiles_main = []
    p_profiles_sub = []

    for sample in samples:
        # Match the posterior parameter ordering used by the saved notebook fit.
        (
            x_main_mcmc,
            y_main_mcmc,
            x_sub_mcmc,
            y_sub_mcmc,
            rs_main_mcmc,
            rc_sub_mcmc,
            beta_main_mcmc,
            beta_sub_mcmc,
            a_main_mcmc,
            a_sub_mcmc,
            a_bkg_mcmc,
        ) = sample

        # Keep the notebook normalization and shape conventions, with radii converted to arcsec.
        main_profile = gNFW(
            r=r_vals,
            p_0=np.sqrt(a_main_mcmc / F_S_MAIN) * KT_MAIN_KEV,
            r_s=rs_main_mcmc * XMM_PIXEL_SCALE_ARCSEC,
            alpha=ALPHA_MAIN,
            beta=beta_main_mcmc / 2.0,
            gamma=GAMMA_MAIN,
        )
        sub_profile = iso_beta(
            r=r_vals,
            p_0=np.sqrt(
                a_sub_mcmc * scipy.special.gamma(3.0 * beta_sub_mcmc)
                / (F_S_SUB * scipy.special.gamma(3.0 * beta_sub_mcmc - 0.5))
            )
            * KT_SUB_KEV,
            r_c=rc_sub_mcmc * XMM_PIXEL_SCALE_ARCSEC,
            beta=beta_sub_mcmc,
        )

        p_profiles_main.append(main_profile)
        p_profiles_sub.append(sub_profile)

    return compute_profile_percentiles(p_profiles_main, p_profiles_sub)

def get_M2_posterior_samples(samples_path: Path, sample_count: int) -> dict[str, np.ndarray]:
    """
    Draw sample_count posterior samples of the pressure-profile parameters from a WITCH samples_mcmc.npz.

    The file's "samples" array is the MCMC chains with the burn-in removed, one column per fitted parameter,
    named by par_names[to_fit]. The subcluster isobeta comes before the main cluster gNFW, so the first
    "beta" column is the subcluster's and the last is the main cluster's.
    """
    npz = np.load(samples_path)
    names = list(npz["par_names"][npz["to_fit"].astype(bool)])
    samples = npz["samples"]
    print(f"M2 + ACT joint fit: {samples.shape[0]} posterior samples of {names}")

    rng = np.random.default_rng(0)
    rows = rng.choice(samples.shape[0], size=sample_count, replace=False)
    beta_columns = [i for i, name in enumerate(names) if name == "beta"]
    columns = {
        "r_c_sub": names.index("r"),
        "beta_sub": beta_columns[0],
        "amp_sub": names.index("amp"),
        "P0_main": names.index("P0"),
        "r_s_main": names.index("r_s"),
        "beta_main": beta_columns[-1],
    }
    return {key: samples[rows, column] for key, column in columns.items()}

def report_M2_fit_parameters(m2_samples: dict[str, np.ndarray]) -> None:
    """Print the M2 + ACT pressure-profile parameters: median and 16th/84th percentiles."""
    print("M2 + ACT joint fit parameters (median +84th -16th percentile):")
    for name, values in m2_samples.items():
        p16, p50, p84 = np.percentile(values, [16, 50, 84])
        print(name, ':', np.round(p50, 4), '+', np.round(p84 - p50, 4), '-', np.round(p50 - p16, 4))

def compute_M2_pressure_profiles(
    m2_samples: dict[str, np.ndarray],
    r_vals: np.ndarray,
    *,
    report_fit_parameters: bool = True,
) -> dict[str, np.ndarray]:
    """Build the M2 + ACT median and 90% interval pressure profiles from the posterior samples."""
    if report_fit_parameters:
        report_M2_fit_parameters(m2_samples)

    p_profiles_main = []
    p_profiles_sub = []

    for i in range(len(m2_samples["P0_main"])):
        pressure_main = gNFW(
            r_vals,
            p_0=m2_samples["P0_main"][i],
            r_s=m2_samples["r_s_main"][i],
            alpha=ALPHA_MAIN,
            beta=m2_samples["beta_main"][i],
            gamma=GAMMA_MAIN,
        )
        pressure_sub = iso_beta(
            r_vals,
            p_0=m2_samples["amp_sub"][i],
            r_c=m2_samples["r_c_sub"][i],
            beta=m2_samples["beta_sub"][i],
        )

        p_profiles_main.append(pressure_main)
        p_profiles_sub.append(pressure_sub)

    return compute_profile_percentiles(p_profiles_main, p_profiles_sub)

def format_radius_axes(
    axis: plt.Axes,
    kpc_per_arcsec: float,
    *,
    hide_leftmost_label: bool = False,
    hide_rightmost_label: bool = False,
) -> None:
    # Provenance: adapted from compare_xray_SZ_pressure_profiles.py, shared radius-axis formatting.
    # Intent: keep both panels on the same arcsec and kpc axis scheme while allowing the seam labels
    # to be suppressed where the panels touch.
    """Apply the shared arcsec and kpc radius axis formatting."""
    bottom_tick_labels = ["10", "20", "30", "40", "50", "60", "70", "80", "90"]
    if hide_leftmost_label:
        bottom_tick_labels[0] = ""
    if hide_rightmost_label:
        bottom_tick_labels[-1] = ""

    axis.set_xlim(10, 90)
    axis.set_xlabel('r (")')
    axis.set_xticks([10, 20, 30, 40, 50, 60, 70, 80, 90])
    axis.set_xticklabels(bottom_tick_labels)

    axis_top = axis.secondary_xaxis("top", functions=(lambda x: x * kpc_per_arcsec, lambda x: x / kpc_per_arcsec))
    axis_top.set_xlabel("r (kpc)")
    axis_top.set_xticks([100, 200, 300, 400, 500, 600, 700])
    axis_top.set_xticklabels(["100", "200", "300", "400", "500", "600", "700"])

def format_shared_pressure_axes(left_axis: plt.Axes, right_axis: plt.Axes) -> None:
    # Provenance: standalone 90% CL script, shared two-panel layout.
    # Intent: place one effective pressure scale between the panels while preserving readable ticks on
    # the outer left and right edges of the combined figure.
    """Apply the shared log-pressure axis styling for the two-panel figure."""
    def configure_pressure_ticks(axis: plt.Axes, *, show_left: bool, show_right: bool) -> None:
        axis.set_yscale("log")
        axis.set_ylim(1e-7, 1e0)
        axis.yaxis.set_major_locator(mticker.LogLocator(base=10.0))
        axis.yaxis.set_minor_locator(mticker.LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1))
        axis.yaxis.set_major_formatter(mticker.LogFormatterMathtext(base=10.0))
        axis.tick_params(
            axis="y",
            which="both",
            left=show_left,
            labelleft=show_left,
            right=show_right,
            labelright=show_right,
        )

    left_axis.set_ylim(1e-7, 1e0)
    left_axis.set_ylabel("P (keV cm$^{-3}$)")
    left_axis.set_zorder(2)
    left_axis.patch.set_visible(False)
    configure_pressure_ticks(left_axis, show_left=True, show_right=False)

    configure_pressure_ticks(right_axis, show_left=False, show_right=False)
    right_axis.spines["left"].set_visible(False)

    center_axis = left_axis.secondary_yaxis("right", functions=(lambda y: y, lambda y: y))
    configure_pressure_ticks(center_axis, show_left=False, show_right=True)
    center_axis.tick_params(axis="y", which="both", labelright=False)

    outer_right_axis = right_axis.secondary_yaxis("right", functions=(lambda y: y, lambda y: y))
    configure_pressure_ticks(outer_right_axis, show_left=False, show_right=True)
# -------------------------------------------------------------------------------------------- #
def main() -> None:
    output_date = date.today().isoformat()

    # Read in the M2 + ACT joint fit chains and summarize the pressure-profile uncertainty.
    m2_samples = get_M2_posterior_samples(m2_samples_path, PROFILE_SAMPLE_COUNT)
    m2_profiles = compute_M2_pressure_profiles(m2_samples, R_values)

    # Load the XMM posterior samples and compute the pressure profiles for each sample, then summarize with the median and 90% interval curves.
    xmm_samples = get_xmm_posterior_samples(xmm_state_path, PROFILE_SAMPLE_COUNT)
    xmm_profiles = compute_xmm_pressure_profiles(xmm_samples, R_values)

    # Make figure
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), sharey=True, gridspec_kw={"wspace": 0.0})

    ax1.set_title("Main Cluster Pressure Profile")
    ax1.loglog(R_values, m2_profiles["P_p50_main"], c="blue", label=M2_LABEL)
    ax1.fill_between(R_values, m2_profiles["P_p5_main"], m2_profiles["P_p95_main"], color="blue", alpha=0.3)
    ax1.loglog(R_values, xmm_profiles["P_p50_main"], c="red", label="XMM")
    ax1.fill_between(R_values, xmm_profiles["P_p5_main"], xmm_profiles["P_p95_main"], color="red", alpha=0.3)
    ax1.legend()
    format_radius_axes(ax1, kpc_per_arcsec, hide_rightmost_label=True)

    ax2.set_title("West Subcluster Pressure Profile")
    ax2.loglog(R_values, m2_profiles["P_p50_sub"], c="blue", label=M2_LABEL)
    ax2.fill_between(R_values, m2_profiles["P_p5_sub"], m2_profiles["P_p95_sub"], color="blue", alpha=0.3)
    ax2.loglog(R_values, xmm_profiles["P_p50_sub"], c="red", label="XMM")
    ax2.fill_between(R_values, xmm_profiles["P_p5_sub"], xmm_profiles["P_p95_sub"], color="red", alpha=0.3)
    ax2.legend()
    format_radius_axes(ax2, kpc_per_arcsec)
    format_shared_pressure_axes(ax1, ax2)

    fig.subplots_adjust(wspace=0.0, top=0.82)  # room for the titles above the kpc axes
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / f"{output_date}_MOO_1142_main+west_pressure_profiles_w_errors.png"
    plt.savefig(output_path, dpi=300)
    print("Saved", output_path)
    #plt.show()

if __name__ == "__main__":
    main()
