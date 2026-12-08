#!/bin/bash
# D0 NPZD G5n: submit the job that writes the July 2024 D0 bio start and boundary files for the nested test.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
NB=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NB32_2023_R1/runs/2024-07
cd "$W"
for f in g5n_nest_inputs.py g3_inputs.py; do [ -f "$f" ] || { echo "STOP: $f missing in $W"; exit 1; }; done
sha256sum g5n_nest_inputs.py
echo "nest N8 D0 initial block:"; grep -A2 "^initial:" /ibex/project/c2383/CROCO_SETUP/WORK/ONLINE_NEST_R1/n8_nudge/cfg/nudge/croco.in || { echo "STOP: N8 croco.in not found"; exit 1; }
echo "nb32 July runs:"; ls -d $NB/*/ 2>/dev/null || { echo "STOP: no nb32 July run folder in $NB"; exit 1; }
for d in $NB/*/; do echo "  $d: $(grep -c 'MAIN: DONE' $d/croco.out 2>/dev/null || echo 0) MAIN: DONE"; \
  grep -A2 '^initial:' $d/croco.in | sed 's/^/    /'; done
mkdir -p logs
JOB=$(sbatch --parsable --account=pi-foxmd --partition=batch --job-name=NPZD_G5N_INPUTS --nodes=1 --ntasks=1 \
  --cpus-per-task=4 --mem=48G --time=03:00:00 --export=NONE --output=$W/logs/g5n_inputs_%j.out \
  --wrap="module purge; module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22; umask 007; cd $W; $PY -B g5n_nest_inputs.py")
echo "g5n inputs job $JOB submitted"
echo "When it has finished (about 15-40 min):"
echo "  cd $W"
echo "  tail -n 40 logs/g5n_inputs_${JOB}.out"
echo G5N_SUBMITTED
