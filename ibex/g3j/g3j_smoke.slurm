#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --job-name=NPZD_FCT3_SMOKE
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --cpus-per-task=1
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --export=NONE
#SBATCH --output=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/logs/g3j_smoke_%j.out
# Smoke test of the FCT build with upwind bio predictor (g3j_smoke.py): NPZD 5 d, NPZD 2 d + 3 d restart; physics run A reused from G3 smoke 56838819.
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SLURM_EXPORT_ENV=ALL
export G3G_REUSE_A=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/smoke/56838819
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
ulimit -s unlimited
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
cd $W
/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python -B $W/g3j_smoke.py $W/smoke/$SLURM_JOB_ID
