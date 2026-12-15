#!/bin/bash
# Multiscale (M2 + ACT) signal, residual and model maps of the MOOJ1142 joint fit with XMM astrometry and the subcluster
# position free (joint_gpu_rmap10_xmm_astrometry_sub_free_1gpu), from the joint needlet maps of
# configs/MOOJ1142_Joint/MOOJ1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps.yaml.
# Same settings as the joint_gpu_needlet_rmap10 multiscale maps. Light: run on a login node.
# Usage: bash make_multiscale.sh [OUTDIR]
# Environment first: the module system doesn't survive set -u
source /cvmfs/soft.computecanada.ca/config/profile/bash.sh 2>/dev/null || true
module load python/3.12.4 StdEnv/2023 gcc/14.3 openmpi/5.0.8 mpi4py/4.1.0 2>/dev/null
source /home/jorlo/venvs/witch/bin/activate
set -euo pipefail
export MPLBACKEND=Agg

R=/scratch/jorlo/MUSTANG/Reductions/MOOJ1142/mustang2+act/cluster_model_sph_isobeta-gnfw_rs+ps_model_ps_gauss+ps_act_ps_gauss
F=$(ls -d $R/joint_gpu_rmap10_xmm_astrometry_sub_free_1gpu/*/ | head -1)   # the fit (its ACT residual and model)
N=$R/joint_gpu_needlet_rmap10_xmm_astrometry_sub_free_maps/not_fit/needlet  # the joint needlet maps
O=${1:-$N/figures/multiscale}
A=/scratch/jorlo/MUSTANG/M2-TODs/MOOJ1142_act36/act/MOOJ1142_act_planck_s08_s22_f090_daynight
MS=/home/jorlo/dev/minkasi/analysis/multiscale_map.py
mkdir -p "$O/act_residual" "$O/act_model"

# WITCH's ACT postfit maps carry CDELT=1 deg: restage their data with the cutout's header, plus its ivar
python - <<EOF
from astropy.io import fits
hdr = fits.getheader("${A}_map.fits")
for kind, src in [("residual", "residual"), ("model", "truth")]:
    data = fits.getdata("${F}act/MOOJ1142_act_planck_s08_s22_f090_daynight_" + src + ".fits")
    fits.writeto(f"$O/act_{kind}/MOOJ1142_{kind}_map.fits", data, hdr, overwrite=True)
    fits.writeto(f"$O/act_{kind}/MOOJ1142_{kind}_ivar.fits", fits.getdata("${A}_ivar.fits"), fits.getheader("${A}_ivar.fits"), overwrite=True)
    print("staged", kind, data.shape)
EOF

COMMON="--hits $N/signal_hits.fits --freq 9.0e10 --smooth 10 --show-hits 120 --feather-hits 300 --smooth-ref-hits 3000 --outline"
cd "$O"
python $MS --joint $N/signal_final.fits --act-glob "${A}_ivar.fits" $COMMON \
    --out $O/multiscale.png --fits $O/MOOJ1142_multiscale.fits
python $MS --joint $N/residual_final.fits --act-glob "$O/act_residual/*_ivar.fits" $COMMON \
    --title "MOOJ1142 residual, M2 + ACT" --out $O/multiscale_residual.png --fits $O/MOOJ1142_multiscale_residual.fits
python $MS --joint $N/model_final.fits --act-glob "$O/act_model/*_ivar.fits" $COMMON --match none --stretch linear \
    --title "MOOJ1142 model, M2 + ACT" --out $O/multiscale_model.png --fits $O/MOOJ1142_multiscale_model.fits
ls -l "$O"
