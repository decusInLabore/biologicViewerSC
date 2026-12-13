#!/usr/bin/env bash
#SBATCH --job-name=bvsc
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# Run one R script inside the project container.
#   sbatch --export=ALL,MOD=<checkout>,SCRIPT=<abs path to .R> [--output=...] dev/slurm/run_r.sh [script args]
set -euo pipefail
. "${MOD:?}/dev/slurm/lib/preamble.sh"
SCRIPT=${SCRIPT:?set SCRIPT to an absolute .R path}
echo "== $(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} script=$SCRIPT"
start=$SECONDS
/usr/bin/time -v $SING Rscript "$SCRIPT" "$@" 2> >(tee "$WORK/logs/time.${SLURM_JOB_ID:-x}.txt" >&2)
echo "== done in $(( SECONDS - start )) s"
