#!/bin/bash
# G3h: rebuild NPZD with the FCT limiter divisions guarded (no 0/0), then the smoke test (B, C, D; A reused).
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
cd $W
for f in g3h_build.slurm g3h_smoke.py g3h_smoke.slurm; do test -s $f || { echo "STOP: $f not uploaded"; exit 1; }; done
test -s smoke/56838819/report.json || { echo "STOP: G3 smoke report missing"; exit 1; }
sha256sum g3h_build.slurm g3h_smoke.py g3h_smoke.slurm
b=$(sbatch --parsable $W/g3h_build.slurm)
s=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$b $W/g3h_smoke.slurm)
echo "g3h_build_job=$b g3h_smoke_job=$s"
squeue -j $b,$s -o '%i %j %T %r'
