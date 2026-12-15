From Jack in Slack 2026-12-14 "Ok stuff is ready for you. In the usual dropbox, `X-ray Peak Joint Fit 12-14-26`. `fit/samples_mcmc.npz` has the final fit chains. The `samples` key gives the full flattened, burn-in removed chains. If for some reason you need the raw chains they’re under `chains`. The plotting script is in `scripts/compare_xray_SZ_pressure_profiles_joint_fit.py`. Note that requires `profile_models.py` as a dependency. Plug in the path to the chains \(XMM and M2\) and then python run it."

# MOOJ1142: joint M2 + ACT fit, XMM astrometry, subcluster position free

WITCH run `joint_gpu_rmap10_xmm_astrometry_sub_free_1gpu` (GPU job 1529366, 2026-12-10), config
`configs/MOOJ1142_Joint/MOOJ1142_joint_gpu_rmap10_xmm_astrometry_sub_free.yaml` (base
`MOOJ1142_joint_gpu_rmap10_xmm_astrometry.yaml`, both in `configs/`; `fit/config.yaml` is the fully resolved config).

Joint M2 + ACT fit on the 10' grid: gNFW main cluster + spherical isobeta west subcluster + point source (M2 and ACT,
position tied). Noise re-estimated after every LM round, then Metropolis-Hastings (4 chains x 40000 steps, vmap).

## Positions (arcsec from the map centre, the XMM main peak 11:42:47.4384 +15:27:12.96; x east positive)

Everything is put in the M2 frame through the point source, the FIRST radio source in the BCG
(11:42:47.421 +15:27:11.48, Ruppin et al. 2020, ApJ 893, 74). The M2 pointing offset is M2 point source - FIRST =
(+1.796, -2.226)".

| component | position | |
|---|---|---|
| point source (M2 and ACT) | (+1.536, -3.865) | fixed: where the M2 fits put the point source, i.e. on the BCG |
| main cluster (gNFW) | (+1.788, -2.385) | fixed: XMM main peak + the M2 pointing offset, so main - point source = XMM's (+0.25, +1.48)" |
| subcluster (isobeta) | (-29.52 +- 0.65, +2.47 +- 0.42) | fitted |

Subcluster - main = (-31.31 +- 0.66, +4.85 +- 0.42)", against XMM's (-32.13, +7.20)": about 2.4" south.
The point source has no beam convolution (a bare gaussian, sigma fitted), as in all fits before the
point-source-beam test.

## MCMC medians (16/84 percentiles) and R-hat, first 8000 steps of each chain dropped

| parameter | value | R-hat |
|---|---|---|
| sub x0 (") | -29.52 +0.65 -0.66 | 1.002 |
| sub y0 (") | 2.47 +0.43 -0.41 | 1.001 |
| sub r (") | 18.7 +- 1.8 | 1.001 |
| sub beta | 0.859 +0.063 -0.052 | 1.002 |
| sub amp | 0.111 +0.009 -0.008 | 1.001 |
| main P0 (keV cm^-3) | 0.141 +0.048 -0.035 | 1.028 |
| main r_s (") | 14.2 +3.0 -2.6 | 1.014 |
| main beta (gamma 0.465, alpha 2.26 fixed) | 2.83 +0.31 -0.24 | 1.004 |
| M2 point source sigma (") | 5.08 +0.13 -0.12 | 1.011 |
| M2 point source amp (K_RJ) | 1.525e-3 +- 5e-5 (1.45 +- 0.09 mJy at 90 GHz) | 1.014 |
| ACT point source amp (uK_CMB) | 26 +- 12 (2.3 +- 1.0 mJy at 97 GHz) | 1.003 |

MH acceptance 9-10%.

## Model comparison (aic.yaml; chi^2 refit under the data-only noise, so comparable across models)

| model | k | chi^2 - 42969500 | dAIC |
|---|---|---|---|
| **this fit** | 11 | 4.66 | **0** |
| all centroids free | 15 | 1.86 | +5.2 |
| main at map centre, subcluster free | 13 | 9.64 | +9.0 |
| XMM astrometry, all positions fixed | 9 | 22.28 | +13.6 |
| gas peak on the BCG, subcluster at the XMM offset | 9 | 35.41 | +26.7 |

## Contents

- `fit/samples_mcmc.npz`: `chains` (4, 40000, 22) all parameters, every step; `samples` (128000, 9) the fitted
  parameters after burn-in, chains concatenated; `par_names`, `to_fit`, `acceptance_rates`.
- `fit/results_mcmc.yaml` / `results_final_fit.yaml`: the MCMC medians and errors; `aic.yaml`: the AIC refit.
- `fit/corner.png`: WITCH's corner plot of the fitted parameters.
- `fit/fit_log_job1529366.txt`: the job log.
- `multiscale/`: M2 + ACT multiscale maps (`multiscale.png` signal, `multiscale_residual.png`, `multiscale_model.png`)
  and their FITS, east left. They come from the joint needlet maps of
  `configs/MOOJ1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps.yaml` (this fit's MCMC medians; CPU job 3089386,
  `scripts/moo1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps.sh`) and were made with
  `scripts/make_multiscale.sh` (minkasi `analysis/multiscale_map.py`, branch needlet-joint-api). The signal map is
  data only, so it is the same for every fit. The large-scale pattern in the residual is the primary CMB in ACT, which
  the model doesn't include; it is the same in the residual of the earlier joint fit. `joint_maps.png` is the
  quick-look panel of the joint needlet maps (signal, model, residual; detrended M2, hence cleaner than
  `plots/m2_residuals.png`), and `joint_model_transfer.png` the mapmaker's radial transfer of the model.
- `plots/m2_residuals.png`: the M2-only residual (minkasi postfit map, not detrended, hence the large-scale gradient),
  smoothed to 10" FWHM, and its white-noise S/N; + main centre, x point source, magenta subcluster centre and XMM r_c.
- `plots/pressure/`: pressure profiles of this fit and XMM only, main cluster and subcluster, with the corner plots
  and profile covariances. The XMM main-cluster profile uses the beta/2 conversion ("XMM (beta/2)"); isothermal kT
  6.76 keV (main) and 7.13 keV (subcluster).
- `scripts/`: the scripts that made the plots (below).

## How the plots were made

Pressure profiles (`scripts/compare_xray_SZ_pressure_profiles_plot_cov.py`, from the moo1142 repo). The XMM chains are
a pocoMC state; `run_plot_cov_noTorch.py` + `xmm_state_noTorch.py` let it load without pocomc/torch installed (edit the
scratch path in `run_plot_cov_noTorch.py`, or run the main script directly where pocomc is installed):

```
python run_plot_cov_noTorch.py --xmm-state /project/rrg-rbond-ac/jorlo/XRAY/pmc_final.state --run none \
  --extra-run "M2+ACT joint, XMM astrometry, sub free" <fit dir> --halve-xmm-beta --outdir plots/pressure
```

M2 residuals (`scripts/m2_residual_compare.py`):

```
python m2_residual_compare.py --run "M2+ACT joint, XMM astrometry, sub free" <fit dir> --out plots/m2_residuals.png
```

where `<fit dir>` is
`/scratch/jorlo/MUSTANG/Reductions/MOOJ1142/mustang2+act/cluster_model_sph_isobeta-gnfw_rs+ps_model_ps_gauss+ps_act_ps_gauss/joint_gpu_rmap10_xmm_astrometry_sub_free_1gpu/x0-y0-r-beta-amp-P0-r_s-beta-sigma-amp_g-amp_g`.
