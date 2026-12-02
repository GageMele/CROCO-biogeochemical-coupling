#!/bin/bash
# D0 NPZD round G3h: read-only. Where do the NaNs in the FCT smoke test (56910362) come from?
# 1) the model's own energy lines from run B next to run A (physics only); 2) NaN counts per variable and record
# in run B's history, split into water and land points; 3) physics B - A at the first output records.
#   bash g3h_nan.sh 2>&1 | tee $HOME/d0_npzd_g3h.txt
W=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1
S=$W/smoke/${1:-56910362}
A=$W/smoke/56838819/A_phys_5d
B=$S/B_npzd_5d
echo "== 1. first energy lines (step, day, kinetic, potential, total, volume)"
echo "-- run A (physics, R4):"; grep -m 6 -E '^ *[0-9*]+ +8401\.[0-9]+ ' $A/croco.out
echo "-- run B (NPZD + FCT):"; grep -m 6 -E '^ *[0-9*]+ +8401\.[0-9]+ ' $B/croco.out
echo "-- run B lines with NaN: $(grep -c -i -w nan $B/croco.out) of $(wc -l < $B/croco.out)"
echo
/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/python -B - "$A" "$B" "$W" <<'PYEOF'
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
A, B, W = (Path(x) for x in sys.argv[1:4])
sys.path.insert(0, str(W))
import g3_inputs as gi
with Dataset(gi.GRID) as g:
    wet = np.asarray(g['mask_rho'][:]) > 0.5
PHYS = ['zeta', 'ubar', 'vbar', 'u', 'v', 'temp', 'salt']
BIO = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
with Dataset(B / 'croco_his.nc') as d:
    tv = 'scrum_time' if 'scrum_time' in d.variables else 'time'
    t = np.asarray(d[tv][:], 'f8') / 86400
    n = len(t)
    recs = sorted(set([0, 1, 2, 3, min(6, n - 1), min(24, n - 1), n - 1]))
    print(f'== 2. NaN or Inf points in run B history ({n} records); "water / land" (rho variables only split)')
    print('  rec     day ' + ' '.join(f'{v:>15s}' for v in PHYS + BIO))
    for r in recs:
        row = []
        for v in PHYS + BIO:
            if v not in d.variables:
                row.append('absent'); continue
            a = np.ma.filled(np.ma.asarray(d[v][r]).astype('f8'), 0.0)
            bad = ~np.isfinite(a)
            if a.shape[-2:] == wet.shape:
                m = wet if a.ndim == 2 else np.broadcast_to(wet, a.shape)
                row.append(f'{int((bad & m).sum())}/{int((bad & ~m).sum())}')
            else:
                row.append(f'{int(bad.sum())}')
        print(f'  {r:3d} {t[r]:9.4f} ' + ' '.join(f'{x:>15s}' for x in row))
    print('\n== 3. physics, run B minus run A, max |difference| over finite points (and non-finite count in B)')
    with Dataset(A / 'croco_his.nc') as da:
        ta = np.asarray(da[tv][:], 'f8') / 86400
        for r in recs[:5]:
            ra = int(np.argmin(np.abs(ta - t[r])))
            out = []
            for v in PHYS:
                a = np.ma.filled(np.ma.asarray(da[v][ra]).astype('f8'), np.nan)
                b = np.ma.filled(np.ma.asarray(d[v][r]).astype('f8'), np.nan)
                dif = np.abs(b - a)
                fin = np.isfinite(dif)
                out.append(f'{v} {np.max(dif[fin]) if fin.any() else float("nan"):.3g} ({int((~np.isfinite(b)).sum())})')
            print(f'  day {t[r]:.4f} (A day {ta[ra]:.4f}): ' + ', '.join(out))
    print('\n== 4. first NaN in run B by level and location, NO3 and temp, record 1')
    for v in ('NO3', 'temp'):
        a = np.ma.filled(np.ma.asarray(d[v][1]).astype('f8'), 0.0)
        bad = ~np.isfinite(a)
        if bad.any():
            k = np.where(bad.any(axis=(1, 2)))[0]
            jj, ii = np.where(bad.any(axis=0))
            print(f'  {v}: levels with NaN {k.min()}..{k.max()} ({len(k)} of {a.shape[0]}); columns {len(jj)}, '
                  f'of which water {int(wet[jj, ii].sum())}; j {jj.min()}..{jj.max()}, i {ii.min()}..{ii.max()}')
        else:
            print(f'  {v}: no NaN at record 1')
PYEOF
echo
echo "G3H_NAN_DONE"
