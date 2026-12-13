#!/bin/bash
# D0 NPZD round G6: submit everything (all through Slurm; the login node only writes job scripts and calls sbatch).
#   1. build array (task 1 = w15 for the spin-up, task 2 = w15sed for test A)
#   2. WOA23 deep-O2 start / boundary files for test B
#   3. tests A (sed) and B (woa), Jan-Mar 2023, 2 chains of 3 months
#   4. spin-up 2018-2022: Copernicus download, start file, 60 boundary files, 60 chained months
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd "$W"
for f in g6_build.slurm g6_woa_inputs.py g6_runs.py g6_spin.py g5_runs.py g4_chain.py g3_inputs.py; do
  [ -f "$f" ] || { echo "STOP: $f missing in $W"; exit 1; }
done
sha256sum g6_build.slurm g6_woa_inputs.py g6_runs.py g6_spin.py
mkdir -p logs g6
# G5 w15 must have passed all three months (both tests are compared with it)
for m in 2023-01 2023-02 2023-03; do
  [ -f "g5/months/w15/$m/RUN_OK" ] || { echo "STOP: G5 w15 $m has not passed"; exit 1; }
done

BUILD=$(sbatch --parsable g6_build.slurm)
echo "G6 build array $BUILD (task 1 w15, task 2 w15sed)"

cat > g6/g6_woa_inputs.slurm <<EOS
#!/bin/bash
#SBATCH --job-name=NPZD_G6_WOA
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --export=NONE
#SBATCH --output=$W/logs/g6_woa_inputs_%j.out
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=4
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
cd $W
"$PY" -B g6_woa_inputs.py
EOS
WOA=$(sbatch --parsable g6/g6_woa_inputs.slurm)
echo "WOA23 inputs job $WOA"

"$PY" -B g6_runs.py submit "$BUILD" "$WOA"
"$PY" -B g6_spin.py submit "$BUILD"
echo
echo "Check progress with:"
echo "  cd $W"
echo "  tail -n 25 logs/g6_build_${BUILD}_1.out logs/g6_build_${BUILD}_2.out"
echo "  tail -n 25 logs/g6_woa_inputs_${WOA}.out"
echo "  $PY -B g6_runs.py status"
echo "  $PY -B g6_spin.py status"
echo G6_GO_DONE
