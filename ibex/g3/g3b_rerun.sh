#!/bin/bash
# G3b: rerun the NPZD input step with the fixed g3_inputs.py, then the 5-day smoke test.
# The build from job 56774108 passed and is reused. Run from Ibex after uploading g3_inputs.py.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
cd $W
grep -q 'def same(a, b)' g3_inputs.py || { echo "STOP: g3_inputs.py is still the old version; upload the new one first"; exit 1; }
sha256sum g3_inputs.py g3_inputs.slurm g3_smoke.py g3_smoke.slurm
ls -d $W/../../BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/*/BUILD_OK
i=$(sbatch --parsable $W/g3_inputs.slurm)
s=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$i $W/g3_smoke.slurm)
echo "g3b_inputs_job=$i g3b_smoke_job=$s"
squeue -j $i,$s -o '%i %j %T %r'
