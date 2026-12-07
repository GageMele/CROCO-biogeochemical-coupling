#!/bin/bash
# Submit the G4 plotting job (all months that have passed so far) and print the follow-up commands.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd "$W"
for f in g4_plots.py g4_chain.py g3_inputs.py; do
  [ -f "$f" ] || { echo "STOP: $f missing in $W"; exit 1; }
done
sha256sum g4_plots.py
"$PY" -c "import matplotlib, netCDF4; print('matplotlib', matplotlib.__version__)"
ls -d g4/months/*/RUN_OK | sed 's#g4/months/##; s#/RUN_OK##' | tr '\n' ' '; echo "<- months passed"
mkdir -p logs
cat > g4_plots.slurm <<EOF
#!/bin/bash
#SBATCH --job-name=NPZD_G4_PLOTS
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --export=NONE
#SBATCH --output=$W/logs/g4_plots_%j.out
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=4 MPLBACKEND=Agg
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
cd $W
"$PY" -B g4_plots.py
EOF
JOB=$(sbatch --parsable g4_plots.slurm)
echo "plots job $JOB submitted"
echo
echo "When it has finished (about 30-60 min), run on Ibex:"
echo "  cd $W"
echo "  tail -n 50 logs/g4_plots_${JOB}.out"
echo
echo "Then in PowerShell on your PC:"
echo "  scp meleg@ilogin.ibex.kaust.edu.sa:$W/g4/plots/g4_plots.pdf \"\$env:USERPROFILE\\Downloads\\\""
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$W/g4/plots \"\$env:USERPROFILE\\Downloads\\g4_plots\""
echo G4_PLOTS_SUBMITTED
