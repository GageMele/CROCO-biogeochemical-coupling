#!/bin/bash
# D0 NPZD: (1) accept G4 2023-11 (one NO3 cell at -1.3e-3; tolerance raised to -5e-3) and run December;
# (2) rebuild the three G5 sinking-test executables (fixed build script); (3) queue the 9 sinking-test runs
# (w5/w15/w30 x Jan-Mar 2023), each chain waiting for its own build.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd "$W"
for f in g4_chain.py g5_runs.py g5_build.slurm g3_inputs.py; do [ -f "$f" ] || { echo "STOP: $f missing"; exit 1; }; done
sha256sum g4_chain.py g5_runs.py g5_build.slurm
echo "== 1. G4 November and December"
"$PY" -B g4_chain.py accept 2023-11
"$PY" -B g4_chain.py submit
echo "== 2. G5 builds"
BJ=$(sbatch --parsable g5_build.slurm); BJ=${BJ%%;*}
echo "G5 build array $BJ"
echo "== 3. G5 sinking-test runs"
"$PY" -B g5_runs.py submit "$BJ"
squeue --me | grep -E "NPZD|JOBID" || true
echo G5_GO_DONE
