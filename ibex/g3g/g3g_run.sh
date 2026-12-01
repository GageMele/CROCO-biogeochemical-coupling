#!/bin/bash
# G3g: build NPZD with FCT vertical advection for bio tracers only, then the smoke test (runs B, C, D; A reused).
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
cd $W
for f in g3g_build.slurm g3g_smoke.py g3g_smoke.slurm; do test -s $f || { echo "STOP: $f not uploaded"; exit 1; }; done
test -s smoke/56838819/report.json || { echo "STOP: G3 smoke report missing"; exit 1; }
sha256sum g3g_build.slurm g3g_smoke.py g3g_smoke.slurm
b=$(sbatch --parsable $W/g3g_build.slurm)
s=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$b $W/g3g_smoke.slurm)
echo "g3g_build_job=$b g3g_smoke_job=$s"
squeue -j $b,$s -o '%i %j %T %r'
