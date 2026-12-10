#!/bin/bash
# D0 NPZD G5: rebuild the three sinking-test executables (fixed wDet check) and queue the 9 runs behind them.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd "$W"
sha256sum g5_build.slurm g5_runs.py
BJ=$(sbatch --parsable g5_build.slurm); BJ=${BJ%%;*}
echo "G5 build array $BJ"
"$PY" -B g5_runs.py submit "$BJ"
squeue --me | grep -E "NPZD|JOBID" || true
echo G5_REBUILD_DONE
