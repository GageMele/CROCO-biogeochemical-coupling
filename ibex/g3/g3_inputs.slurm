#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --job-name=NPZD_INPUTS
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --export=NONE
#SBATCH --output=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/logs/g3_inputs_%j.out
# NPZD start and January 2023 boundary files (g3_inputs.py); reads the base chain, writes only WORK/D0_NPZD_R1/inputs.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
cd $W
/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python -B $W/g3_inputs.py $W/inputs/$SLURM_JOB_ID
