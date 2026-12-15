#!/bin/bash
# Joint needlet maps (signal, residual, model, truth) of the MOOJ1142 joint M2 + ACT GPU fit with XMM astrometry and the subcluster free
# (configs/MOOJ1142_Joint/MOOJ1142_joint_gpu_rmap10_xmm_astrometry_sub_free.yaml, subdir joint_gpu_rmap10_xmm_astrometry_sub_free_1gpu), from its MCMC medians.
# Mapmaking only (fit: False), see configs/MOOJ1142_Joint/MOOJ1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps.yaml.
# Layout as moo1142_joint_needlet_mcmc.sh (1 M2 TOD per rank + 1 ACT rank) but 27 ranks per node instead of 36:
# the 10' model needs more memory per rank than the 7' one, on top of the ~10 GB needlet peak (768 GB / 27 = 28 GB per rank).
# Submit from the CPU login node (tri-login*): sbatch /scratch/jorlo/moo1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps.sh
#SBATCH --job-name=moo1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps
#SBATCH --account=def-rbond
#SBATCH --nodes=4
#SBATCH --ntasks=107
#SBATCH --ntasks-per-node=27
#SBATCH --cpus-per-task=7
#SBATCH --time=03:00:00               # the 7' run's maps took ~24 min on 107 ranks
#SBATCH --output=/scratch/jorlo/%x_%j.txt
#SBATCH --mail-type=FAIL,END
#SBATCH --exclude=tri[1096-1097]      # Lmod/CVMFS missing in batch shells on 2026-10-30

source /cvmfs/soft.computecanada.ca/config/profile/bash.sh 2>/dev/null
if ! type module >/dev/null 2>&1; then
    echo "ERROR: module command not available on $(hostname), CVMFS/Lmod not set up" >&2
    exit 1
fi

module load python/3.12.4
module load StdEnv/2023 gcc/14.3 openmpi/5.0.8
module load mpi4py/4.1.0
source /home/jorlo/venvs/witch/bin/activate
python -c "import mpi4py, witch.external.joint.funcs, minkasi.needlet.joint" \
    || { echo "ERROR: witch/minkasi needlet environment is broken on $(hostname)" >&2; exit 1; }

export WITCH_DATROOT=/scratch/jorlo/MUSTANG/M2-TODs
export WITCH_OUTROOT=/scratch/jorlo/MUSTANG/Reductions
# joint_map.options.cache in the config: the response cache of the first rmap10 maps run (same TODs and grid)
mkdir -p /scratch/jorlo/MUSTANG/needlet_cache/MOOJ1142_rmap10_maps

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export FLEXIBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=true intra_op_parallelism_threads=$SLURM_CPUS_PER_TASK"
export JAX_PLATFORMS=cpu

export MPLBACKEND=Agg
export MPLCONFIGDIR=/scratch/jorlo/.cache/matplotlib
export JAX_COMPILATION_CACHE_DIR=/scratch/jorlo/.cache/jax
mkdir -p "$MPLCONFIGDIR" "$JAX_COMPILATION_CACHE_DIR"

cd /scratch/jorlo
CONFIG=/home/jorlo/dev/WITCH/configs/MOOJ1142_Joint/MOOJ1142_joint_needlet_rmap10_xmm_astrometry_sub_free_maps.yaml
[ -f "$CONFIG" ] || { echo "ERROR: $CONFIG missing, make it from the GPU fit's results first" >&2; exit 1; }

# --cpu-bind=none: binding ranks to cores deadlocks XLA's CPU runtime
echo "witcher start $(date)"
srun --cpu-bind=none witcher "$CONFIG" --cpu True
status=$?
echo "witcher end $(date), exit $status"

# Quick look at the joint maps; doesn't affect the job status
OUTDIR=$(grep -m1 -o "Outputs can be found in .*" "/scratch/jorlo/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.txt" | sed 's/Outputs can be found in //')
if [ $status -eq 0 ] && [ -d "$OUTDIR/needlet" ]; then
    mkdir -p "$OUTDIR/needlet/figures"
    python /home/jorlo/dev/WITCH/unit_tests/needlet/plot_joint_maps.py "$OUTDIR/needlet" --figdir "$OUTDIR/needlet/figures" \
        || echo "plot_joint_maps.py failed, rerun it by hand"
fi
exit $status
