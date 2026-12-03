#!/bin/bash
# G3j: rebuild NPZD with upwind vertical flux for bio tracers in the predictor (plus guarded FCT), then the smoke test.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
cd $W
for f in g3j_build.slurm g3j_smoke.py g3j_smoke.slurm; do test -s $f || { echo "STOP: $f not uploaded"; exit 1; }; done
test -s smoke/56838819/report.json || { echo "STOP: G3 smoke report missing"; exit 1; }
sha256sum g3j_build.slurm g3j_smoke.py g3j_smoke.slurm
b=$(sbatch --parsable $W/g3j_build.slurm)
s=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$b $W/g3j_smoke.slurm)
echo "g3j_build_job=$b g3j_smoke_job=$s"
squeue -j $b,$s -o '%i %j %T %r'
