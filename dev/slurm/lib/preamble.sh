#!/usr/bin/env bash
# House environment for biologicViewerSC development jobs on the Crick HPC.
# Adapted from the general-hpc-connection-skill (decusInLabore/claude-skill-modules).
# All values can be overridden from the environment (sbatch --export=ALL,VAR=...).
ml Singularity/3.6.4

# ---- PROJECT ---------------------------------------------------------------
MOD=${MOD:?set MOD to the biologicViewerSC checkout}
WORK=${WORK:-$MOD/../work}
IMG=${IMG:-/nemo/lab/rouhanif/home/users/boeings/singularity_images/r450.python310.ubuntu.22.04.V3.singularity.image/r450.python310.ubuntu.22.04.v3.sif}
RLIB_ROOT=${RLIB_ROOT:-/nemo/lab/rouhanif/home/users/boeings/R}
RLIB_DEV=${RLIB_DEV:-$WORK/rlib_dev}          # extra dev packages (SeuratData, shinytest2, ...)
SCRATCH=${SCRATCH:-/nemo/stp/babs/working/boeings/projects/reference_data}

# ---- R library: pin the platform subdirectory (gotcha 1 of the HPC skill) ----
export R_LIBS_USER="$RLIB_ROOT/library/"
export R_LIBS="$RLIB_DEV:$RLIB_ROOT/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu"
export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE
export R_PROFILE_USER=/dev/null                 # do not activate the repo's renv/.Rprofile

# ---- caches off the home directory -----------------------------------------
export SINGULARITY_CACHEDIR="$SCRATCH/.singularity_cache"
export APPTAINER_CACHEDIR="$SINGULARITY_CACHEDIR"
export TMPDIR="$WORK/tmp"
mkdir -p "$RLIB_DEV" "$TMPDIR" "$WORK/logs"

# ---- thread pinning ----------------------------------------------------------
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

# ---- container invocation: bind /nemo AND /camp, pin --pwd (gotcha 2) --------
SING="singularity exec --bind /nemo:/nemo --bind /camp:/camp --pwd $WORK $IMG"
export SING MOD WORK IMG RLIB_DEV
cd "$WORK"
