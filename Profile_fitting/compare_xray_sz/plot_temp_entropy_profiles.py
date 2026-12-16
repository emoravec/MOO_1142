"""
Combines the Xray (density - n_e) and SZ (pressure - P_e) profiles to calculate the temperature and entropy profiles of MOO 1142.

The SZ pressure profile comes from the M2 + ACT joint fit samples and the X-ray density profile from the XMM posterior
(main cluster divided by XRAY_RENORM_CORRECTION). The temperature and entropy are computed for each pair of posterior
samples and shown as the median with 90% confidence intervals.

Created in 2026-02, updated in 2026-12
"""
from astropy.coordinates import SkyCoord
from astropy.cosmology import Planck18
from astropy import units as u

from datetime import date
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from pathlib import Path

try:
    from .compare_xray_SZ_pressure_profiles_errors import (
        ALPHA_MAIN,
        F_S_MAIN,
        GAMMA_MAIN,
        PROFILE_SAMPLE_COUNT,
        XMM_PIXEL_SCALE_ARCSEC,
        XRAY_RENORM_CORRECTION,
        get_M2_posterior_samples,
        get_xmm_posterior_samples,
        m2_samples_path,
        report_M2_fit_parameters,
        xmm_state_path,
    )
    from .profile_models import gNFW
except ImportError:
    from compare_xray_SZ_pressure_profiles_errors import (
        ALPHA_MAIN,
        F_S_MAIN,
        GAMMA_MAIN,
        PROFILE_SAMPLE_COUNT,
        XMM_PIXEL_SCALE_ARCSEC,
        XRAY_RENORM_CORRECTION,
        get_M2_posterior_samples,
        get_xmm_posterior_samples,
        m2_samples_path,
        report_M2_fit_parameters,
        xmm_state_path,
    )
    from profile_models import gNFW

# -------------------------------------------------------------------------------------------- #
location = Path(__file__).resolve().parent

def kb_temperature_profile(pressure_profile, density_profile):
    """Calculate the temperature profile from the pressure and density profiles."""
    return pressure_profile / density_profile

def entropy_profile(pressure_profile, density_profile):
    """Calculate the entropy profile from the pressure and density profiles."""
    return pressure_profile / (density_profile ** (5/3))

r = np.arange(0.1, 100, 0.1)  # radius in arcsec; starts above 0 because the profiles diverge at the center
main_avg_spec_temp_keV = 6.76
pos_avg_spec_temp_keV = main_avg_spec_temp_keV + 0.75
neg_avg_spec_temp_keV = main_avg_spec_temp_keV - 0.54

binned_temp_radii = np.array([6.76, 15.35, 26.69, 53.12])
binned_temp_radii_bins = np.array([0, 11, 21, 36, 94])
binned_temp_kt_deproj = np.array([5.75, 8.37, 6.98, 5.25])
binned_temp_kt_lower = np.array([-0.96, -1.45, -1.33, -0.85])
binned_temp_kt_upper = np.array([1.12, 1.90, 1.93, 1.35])
# -------------------------------------------------------------------------------------------- #
### MAIN CLUSTER ###
# SZ pressure samples (M2 + ACT joint fit) and X-ray density samples (XMM posterior, renorm-corrected).
# The two posteriors are independent, so the i-th samples are paired to propagate the errors.
m2_samples = get_M2_posterior_samples(m2_samples_path, PROFILE_SAMPLE_COUNT)
report_M2_fit_parameters(m2_samples)
pressure_samples_main = np.array([
    gNFW(r, p_0=m2_samples["P0_main"][i], r_s=m2_samples["r_s_main"][i], alpha=ALPHA_MAIN,
         beta=m2_samples["beta_main"][i], gamma=GAMMA_MAIN)
    for i in range(PROFILE_SAMPLE_COUNT)
])

xmm_samples = get_xmm_posterior_samples(xmm_state_path, PROFILE_SAMPLE_COUNT)
# Posterior columns: x, y, x_sub, y_sub, rs_main, rc_sub, beta_main, beta_sub, a_main, a_sub, a_bkg
density_samples_main = np.array([
    gNFW(r, p_0=np.sqrt(sample[8] / F_S_MAIN), r_s=sample[4] * XMM_PIXEL_SCALE_ARCSEC, alpha=ALPHA_MAIN,
         beta=sample[6] / 2.0, gamma=GAMMA_MAIN) / XRAY_RENORM_CORRECTION
    for sample in xmm_samples
])

# Thermodynamic profiles for main cluster: median and 90% interval
temperature_p5, temperature_p50, temperature_p95 = np.percentile(
    kb_temperature_profile(pressure_samples_main, density_samples_main), [5, 50, 95], axis=0)
entropy_p5, entropy_p50, entropy_p95 = np.percentile(
    entropy_profile(pressure_samples_main, density_samples_main), [5, 50, 95], axis=0)

# -------------------------------------------------------------------------------------------- #
# Create figure with 2 horizontal subplots
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Cosmology for kpc conversion
z = 1.189  # MOO 1142 biweight redshift
kpc_per_arcsec = Planck18.kpc_proper_per_arcmin(z).to(u.kpc / u.arcsec).value

# Plot kB Temperature profile
ax1.loglog(r, temperature_p50, c='k')
ax1.fill_between(r, temperature_p5, temperature_p95, color='k', alpha=0.25)
# add average spectral temperature
ax1.axhline(y=main_avg_spec_temp_keV, color='red', linestyle='--')
ax1.axhspan(neg_avg_spec_temp_keV, pos_avg_spec_temp_keV, color='red', alpha=0.3)

# add binned spectral temperatures (x bars span the bin edges)
ax1.errorbar(binned_temp_radii, binned_temp_kt_deproj,
             xerr=[binned_temp_radii - binned_temp_radii_bins[:-1],
                   binned_temp_radii_bins[1:] - binned_temp_radii],
             yerr=[np.abs(binned_temp_kt_lower), binned_temp_kt_upper],
             fmt='o', color='blue', ecolor='blue', capsize=3, zorder=3)

# Format x-axis
ax1.set_xlim(5, 9e1)
ax1.set_xlabel('r (")')
ax1.set_ylim(2, 12)
ax1.set_yticks(np.arange(2, 13, 1))
ax1.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'))
ax1.set_ylabel('k$_{B}$ T$_{e}$ (keV)')
ax1.tick_params(axis='y', which='both', right=True, labelright=False)

# misc plot properties
ax1.set_title('Main Subcluster Temperature Profile')
ax1.legend().remove()

# Format x-axis labels as regular numbers
ax1.set_xticks([5, 10, 20, 30, 40, 50, 60, 70, 80, 90])
ax1.set_xticklabels(['5', '10', '20', '30', '40', '50', '60', '70', '80', '90'])

# Add secondary x-axis for main cluster
ax1_top = ax1.secondary_xaxis('top', functions=(lambda x: x * kpc_per_arcsec, 
                                                 lambda x: x / kpc_per_arcsec))
ax1_top.set_xlabel('r (kpc)')
ax1_top.set_xticks([100, 200, 300, 400, 500, 600, 700])
ax1_top.set_xticklabels(['100', '200', '300', '400', '500', '600', '700'])

# Plot entropy profile
ax2.loglog(r, entropy_p50, c='k')
ax2.fill_between(r, entropy_p5, entropy_p95, color='k', alpha=0.25)

# Format x-axis
ax2.set_xlim(5, 9e1)
ax2.set_xlabel('r (")')
ax2.set_ylim(10**1, 10**3)
ax2.set_ylabel('K (keV cm$^{-2}$)')
ax2.tick_params(axis='y', which='both', right=True, labelright=False)

# misc plot properties
ax2.legend().remove()
ax2.set_title('Main Subcluster Entropy Profile')

# Format x-axis labels as regular numbers
ax2.set_xticks([5, 10, 20, 30, 40, 50, 60, 70, 80, 90])
ax2.set_xticklabels(['5', '10', '20', '30', '40', '50', '60', '70', '80', '90'])

# Add secondary x-axis for subcluster
ax2_top = ax2.secondary_xaxis('top', functions=(lambda x: x * kpc_per_arcsec, 
                                                 lambda x: x / kpc_per_arcsec))
ax2_top.set_xlabel('r (kpc)')
ax2_top.set_xticks([100, 200, 300, 400, 500, 600, 700])
ax2_top.set_xticklabels(['100', '200', '300', '400', '500', '600', '700'])

plt.tight_layout()
plt.savefig(location / f'plots/{date.today().isoformat()}_MOO_1142_temp_entropy_profiles_main.png', dpi=300)
#plt.show()