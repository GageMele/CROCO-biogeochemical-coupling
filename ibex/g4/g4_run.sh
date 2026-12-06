#!/bin/bash
# G4: one-year 2023 NPZD pilot. Submits the 12-month bio boundary array and the 12 chained month runs.
set -euo pipefail
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
PY=/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python
cd $W
test -s g4_chain.py || { echo "STOP: g4_chain.py not uploaded"; exit 1; }
test -s g3_inputs.py || { echo "STOP: g3_inputs.py missing from $W"; exit 1; }
sha256sum g4_chain.py
df -h /ibex/project/c2383 | tail -1
$PY -B g4_chain.py submit
squeue --me -n NPZD_G4_INPUTS,NPZD_G4_202301,NPZD_G4_202302 -o '%i %j %T %r'
