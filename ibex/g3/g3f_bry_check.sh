#!/bin/bash
# D0 NPZD round G3f: read-only. Did CROCO actually read the bio boundary data in smoke run B?
# 1) what CROCO printed about boundary / bio input; 2) bio values on the open-edge rows at day 5
# next to the boundary-file values for the same time and the start values.
#   bash g3f_bry_check.sh 56838819 2>&1 | tee $HOME/d0_npzd_g3f.txt
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
B=$W/smoke/${1:-56838819}/B_npzd_5d
echo "== 1. croco.out lines about boundary, bio input or problems"
grep -n -i -E 'bry|bio|no3|chla|phyto|o2|not found|unable|error|warn' $B/croco.out | grep -v -E '^\s*[0-9]+:\s*\*{6}' | head -60
echo "-- total lines in croco.out: $(wc -l < $B/croco.out)"
echo
echo "== 2. edge rows at the end of B vs boundary file and start"
/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python -B - "$B" "$W" <<'PYEOF'
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
B, W = Path(sys.argv[1]), Path(sys.argv[2])
sys.path.insert(0, str(W))
import g3_inputs as gi
bry = (B / 'CROCO_FILES/croco_bry.nc').resolve()
start = sorted(p for p in (W / 'inputs').glob('*/croco_rst_npzd_start_2023-01.nc') if (p.parent / 'INPUTS_OK').is_file())[-1]
print(f'boundary file used by B: {bry}')
with Dataset(gi.GRID) as g:
    h = np.asarray(g['h'][:], 'f8'); mask = np.asarray(g['mask_rho'][:]) > 0.5
with Dataset(B / 'croco_rst.nc') as d:
    tv = 'scrum_time' if 'scrum_time' in d.variables else 'time'
    t = np.asarray(d[tv][:], 'f8'); r = int(np.argmax(t)); tday = t[r] / 86400
    end = {n: np.ma.filled(np.ma.asarray(d[n][r]).astype('f8'), np.nan) for n in ('NO3', 'O2', 'temp')}
    zeta = np.ma.filled(np.ma.asarray(d['zeta'][r]).astype('f8'), 0)
with Dataset(start) as d:
    st = {n: np.ma.filled(np.ma.asarray(d[n][-1]).astype('f8'), np.nan) for n in ('NO3', 'O2', 'temp')}
with Dataset(bry) as d:
    names = sorted(v for v in d.variables if v.lower().startswith(('no3', 'o2', 'temp')) or v.endswith('_time'))
    print('boundary variables:', names)
    bt = np.asarray(d['no3_time'][:], 'f8')
    k = int(np.argmin(np.abs(bt - tday)))
    print(f'end of B at day {tday:.3f}; no3_time record {k} at {bt[k]:.3f}; o2_time units {d["o2_time"].units}')
    bv = {(n, s): np.asarray(d[f'{n if n != "temp" else "temp"}_{s}'][k], 'f8') for n in ('NO3', 'O2', 'temp') for s in ('south', 'north')}
M = h.shape[0]
zr = gi.z_rho(h, zeta)
q = min(10, M // 2 - 1)
for side, rows in (('south', [0, 1, 3, q]), ('north', [M - 1, M - 2, M - 4, M - 1 - q])):
    wet = mask[rows[0]] & (h[rows[0]] > 1000)
    print(f'\n-- {side} edge, wet points deeper than 1000 m ({int(wet.sum())}); mean by depth')
    print('  depth | ' + ' '.join(f'{n + ":" + lab:>10s}' for n in ('NO3', 'O2') for lab in ['bry'] + [f'r{x}' for x in rows] + ['start']))
    for zz in (25, 100, 200, 300, 500, 700, 1000):
        row = []
        for n in ('NO3', 'O2'):
            kk = np.abs(zr[:, rows[0]] + zz).argmin(axis=0)
            pick = lambda a: float(np.take_along_axis(a, kk[None], 0)[0][wet].mean())
            row.append(pick(bv[(n, side)]))
            for j in rows:
                kj = np.abs(zr[:, j] + zz).argmin(axis=0)
                row.append(float(np.take_along_axis(end[n][:, j], kj[None], 0)[0][wet].mean()))
            row.append(pick(st[n][:, rows[0]]))
        print(f'  {zz:5d} | ' + ' '.join(f'{x:10.3f}' for x in row))
PYEOF
echo
echo "G3F_BRY_CHECK_DONE"
