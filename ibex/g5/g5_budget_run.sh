#!/bin/bash
# Submit the G5 budget analysis (read-only; writes only g5/budget/) as a small Slurm job, never on the login node.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd "$W"
for f in g5_budget.py g3_inputs.py; do
  [ -f "$f" ] || { echo "STOP: $f missing in $W"; exit 1; }
done
# All nine G5 runs must have passed (their report.json names the run folders read here).
for v in w5 w15 w30; do for m in 2023-01 2023-02 2023-03; do
  [ -f "g5/months/$v/$m/RUN_OK" ] || { echo "STOP: g5 $v $m has not passed"; exit 1; }
done; done
[ -f g4/months/2023-12/RUN_OK ] || { echo "STOP: G4 December has not passed"; exit 1; }
sha256sum g5_budget.py
mkdir -p logs
cat > g5_budget.slurm <<EOS
#!/bin/bash
#SBATCH --job-name=NPZD_G5_BUDGET
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --export=NONE
#SBATCH --output=$W/logs/g5_budget_%j.out
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=4
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
cd $W
"$PY" -B g5_budget.py
EOS
JOB=$(sbatch --parsable g5_budget.slurm)
echo "budget job $JOB submitted"
echo
echo "When it has finished (about 30-60 min), run on Ibex:"
echo "  cd $W"
echo "  cat logs/g5_budget_${JOB}.out"
echo G5_BUDGET_SUBMITTED
