#!/bin/bash
# Submit the CRG cruise O2 / chlorophyll comparison (read-only; writes only g6/crg_bio/) as a small Slurm job.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd "$W"
[ -f g6_crg_bio.py ] || { echo "STOP: g6_crg_bio.py missing in $W"; exit 1; }
[ -f g4/months/2023-05/RUN_OK ] || { echo "STOP: G4 2023-05 has not passed"; exit 1; }
sha256sum g6_crg_bio.py
mkdir -p logs g6
cat > g6/g6_crg_bio.slurm <<EOS
#!/bin/bash
#SBATCH --job-name=NPZD_G6_CRG
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --export=NONE
#SBATCH --output=$W/logs/g6_crg_bio_%j.out
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=2 MPLBACKEND=Agg
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
cd $W
"$PY" -B g6_crg_bio.py
EOS
JOB=$(sbatch --parsable g6/g6_crg_bio.slurm)
echo "CRG bio comparison job $JOB submitted"
echo "When it has finished (about 5-15 min), run on Ibex:"
echo "  cd $W"
echo "  cat logs/g6_crg_bio_${JOB}.out"
echo "Then in PowerShell on your PC:"
echo "  scp meleg@ilogin.ibex.kaust.edu.sa:$W/g6/crg_bio/crg_bio.pdf \"\$env:USERPROFILE\\Downloads\\\""
echo G6_CRG_BIO_SUBMITTED
