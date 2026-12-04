#!/usr/bin/env python3
"""D0 NPZD round G3k, smoke test of the FCT + upwind predictor + column positivity fix build (same runs as G3; run A reused).

G3h changes from G3g: the physics and bio checks also run when B finished but logged NaN, any non-finite value
counts as a difference, and any physics difference from run A is a failure reason.

With G3G_REUSE_A=<earlier smoke folder> the physics-only run A is not repeated: its restart and timing are
read from that folder (R4 and its inputs are unchanged, so A would be bit-identical).

  A  physics only, R4 executable,   2023-01-01 -> 01-06 (5 days)  from the base chain's end-of-2022 restart
  B  NPZD executable,               2023-01-01 -> 01-06 (5 days)  from the G3 NPZD start file
  C  NPZD,                          2023-01-01 -> 01-03 (2 days)  from the G3 NPZD start file
  D  NPZD,                          2023-01-03 -> 01-06 (3 days)  from C's restart
Same croco.in template, ERA5, tides and physics boundaries as the base chain (spinup_chain.py is imported, never
edited); B, C, D read the G3 boundary file with bio values. Reports:
  * completion of each run, seconds per model day, NPZD / physics cost ratio
  * D's final restart against B's (exact restart, physics and bio)
  * B's final physics against A's (biology should not change physics)
  * B's bio tracers at the end: min/mean/max, negative and non-finite counts, nitrogen inventory change
  * output file sizes
Writes report.json and prints G3_SMOKE=PASS or FAIL with reasons.

  python -B g3_smoke.py <run folder>      (inside a 96-rank job)
"""
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

BASE_HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1')
sys.path.insert(0, str(BASE_HOME))
import spinup_chain as sc  # noqa: E402

W = sc.WORK / 'D0_NPZD_R1'
BUILDS = sc.PROJECT / 'BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8'
MONTH = '2023-01'
T0 = datetime(2023, 1, 1)
BIO = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
PHYS = ['zeta', 'ubar', 'vbar', 'u', 'v', 'temp', 'salt']


def npzd_exe():
    builds = sorted(d for d in BUILDS.glob('*') if (d / 'BUILD_OK').is_file() and (d / 'croco').is_file())
    sc.require(len(builds) == 1, f'Expected one passed NPZD build in {BUILDS}, found {len(builds)}')
    exe = builds[0] / 'croco'
    sc.require(sc.sha(exe) == (builds[0] / 'BUILD_OK').read_text().split()[0], 'NPZD executable differs from BUILD_OK')
    return exe


def inputs_dir():
    dirs = sorted(d for d in (W / 'inputs').glob('*') if (d / 'INPUTS_OK').is_file())
    sc.require(len(dirs) >= 1, 'No finished G3 inputs')
    return dirs[-1]


def run_one(top, name, exe, start_day, days, initial, bry, p):
    run = top / name
    run.mkdir(parents=True)
    (run / 'CROCO_FILES').mkdir()
    (run / 'ERA5').mkdir()
    for f, path in zip(sc.FIELDS, p['era']):
        (run / 'ERA5' / f'{f}_{sc.key(MONTH)}.nc').symlink_to(path)
    (run / 'CROCO_FILES/croco_grd.nc').symlink_to(sc.GRID)
    (run / 'CROCO_FILES/croco_bry.nc').symlink_to(bry)
    (run / 'CROCO_FILES/croco_frc.nc').symlink_to(p['tide'])
    start = T0 + timedelta(days=start_day)
    end = start + timedelta(days=days)
    text = sc.TEMPLATE.read_text()
    for k, v in {'title': [f'D0 NPZD G3 smoke {name}'],
                 'time_stepping': [f'{days * 1440} {sc.DT} 30 60'],
                 'start_date': [start.strftime('%Y-%m-%d 00:00:00')],
                 'end_date': [end.strftime('%Y-%m-%d 00:00:00')],
                 'grid': ['CROCO_FILES/croco_grd.nc'],
                 'forcing': ['CROCO_FILES/croco_frc.nc'],
                 'boundary': ['CROCO_FILES/croco_bry.nc'],
                 'initial': initial,
                 'online': [f'{start.year} {start.month} 24 {start.year} {start.month}', f'{run}/ERA5/']}.items():
        text = sc.edit_block(text, k, v)
    (run / 'croco.in').write_text(text)
    shutil.copy2(exe, run / 'croco_model')
    (run / 'croco_model').chmod(0o555)
    cmd = ['srun', '--exact', '--mpi=pmi2', f'--ntasks={sc.RANKS}', f'--ntasks-per-node={sc.RANKS}',
           '--cpus-per-task=1', '--cpu-bind=cores', '--kill-on-bad-exit=1', './croco_model', 'croco.in']
    t = datetime.now()
    with (run / 'croco.out').open('w') as out, (run / 'croco.err').open('w') as err:
        status = subprocess.run(cmd, cwd=run, stdout=out, stderr=err).returncode
    sec = (datetime.now() - t).total_seconds()
    log = (run / 'croco.out').read_text(errors='replace') + (run / 'croco.err').read_text(errors='replace')
    fatal = re.findall(r'.*(?:blow[\s*_-]*up|segmentation fault|forrtl: severe|error termination|\bnan\b).*', log, re.I)
    missing = re.findall(r'.*(?:cannot find|not found|ERROR).*', log)
    ok = status == 0 and 'MAIN: DONE' in log and not fatal
    res = dict(run=str(run), exit=status, done='MAIN: DONE' in log, seconds=round(sec), sec_per_day=round(sec / days, 1),
               fatal=fatal[:5], messages=missing[:12], ok=ok,
               sizes_MB={f.name: round(f.stat().st_size / 2**20) for f in run.glob('croco_*.nc')})
    print(f'-- run {name}: exit {status}, MAIN: DONE {res["done"]}, {sec:.0f} s ({sec / days:.0f} s per model day)',
          flush=True)
    for m in res['messages']:
        print(f'   log: {m.strip()[:160]}')
    for m in res['fatal']:
        print(f'   FATAL: {m.strip()[:160]}')
    return res


def last(path, name, rec=-1):
    with Dataset(path) as d:
        return np.ma.filled(np.ma.asarray(d[name][rec]).astype('f8'), np.nan)


def compare(a, b, names):
    out = {}
    for n in names:
        try:
            dif = np.abs(last(a, n) - last(b, n))
            bad = int((~np.isfinite(last(b, n))).sum())
            out[n] = f'{bad} non-finite' if bad else float(np.nanmax(dif))
        except Exception as e:
            out[n] = f'ERR {e}'
    return out


def bio_stats(path, rec, mask, vol):
    s = {}
    with Dataset(path) as d:
        for n in BIO:
            a = np.ma.filled(np.ma.asarray(d[n][rec]).astype('f8'), np.nan)
            w = a[:, mask]
            s[n] = dict(min=float(np.nanmin(w)), mean=float(np.nansum(a * vol) / vol.sum()), max=float(np.nanmax(w)),
                        negative=int((w < 0).sum()), nonfinite=int((~np.isfinite(w)).sum()),
                        surface_mean=float(np.nanmean(a[-1][mask])))
    s['N_inventory_mmol'] = float(sum(np.nansum(
        np.ma.filled(np.ma.asarray(Dataset(path)[n][rec]).astype('f8'), 0) * vol) for n in ('NO3', 'PHYTO', 'ZOO', 'DET')))
    return s


def volumes(path, rec):
    sys.path.insert(0, str(W))
    import g3_inputs as gi
    with Dataset(sc.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
    zeta = last(path, 'zeta', rec)
    return mask, np.diff(gi.z_w(h, zeta), axis=0) * area[None] * mask[None]


def main():
    top = Path(sys.argv[1])
    top.mkdir(parents=True, exist_ok=False)
    sc.require(os.environ.get('SLURM_NTASKS') == str(sc.RANKS), f'Expected {sc.RANKS} MPI ranks')
    p = json.loads((sc.HOME / 'inputs.json').read_text())[MONTH]
    base_rst = Path(json.loads((sc.HOME / 'nodes/2022-12_qc/report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(base_rst, MONTH)
    ind = inputs_dir()
    rst_bio, bry_bio = ind / 'croco_rst_npzd_start_2023-01.nc', ind / 'croco_bry_npzd_Y2023M01.nc'
    r4, npzd = sc.R4_EXE, npzd_exe()
    sc.require(sc.sha(r4) == sc.R4_SHA, 'R4 executable changed')
    print(f'inputs {ind}\nR4 {r4}\nNPZD {npzd}\nbase restart {base_rst}', flush=True)

    res = {}
    reuse = os.environ.get('G3G_REUSE_A')
    if reuse:
        old = Path(reuse)
        res['A'] = json.loads((old / 'report.json').read_text())['A']
        sc.require(res['A']['ok'] and (old / 'A_phys_5d/croco_rst.nc').is_file(), f'no usable run A in {old}')
        (top / 'A_phys_5d').symlink_to(old / 'A_phys_5d')
        print(f"-- run A_phys_5d: reused from {old} ({res['A']['sec_per_day']} s per model day)", flush=True)
    else:
        res['A'] = run_one(top, 'A_phys_5d', r4, 0, 5, ['2', str(base_rst)], p['boundary'], p)
    res['B'] = run_one(top, 'B_npzd_5d', npzd, 0, 5, ['2', str(rst_bio)], bry_bio, p)
    res['C'] = run_one(top, 'C_npzd_2d', npzd, 0, 2, ['2', str(rst_bio)], bry_bio, p)
    if res['C']['ok']:
        res['D'] = run_one(top, 'D_npzd_3d', npzd, 2, 3, ['2', str(top / 'C_npzd_2d/croco_rst.nc')], bry_bio, p)

    reasons = [f'run {k} failed' for k, v in res.items() if not v['ok']]
    A, B = top / 'A_phys_5d/croco_rst.nc', top / 'B_npzd_5d/croco_rst.nc'
    if res['A']['ok'] and res['B']['done']:
        res['cost_ratio_B_over_A'] = round(res['B']['seconds'] / res['A']['seconds'], 2)
        res['physics_B_minus_A_maxabs'] = compare(A, B, PHYS)
        print(f"\nNPZD / physics cost: {res['cost_ratio_B_over_A']} "
              f"({res['B']['sec_per_day']} vs {res['A']['sec_per_day']} s per model day)")
        print('physics after 5 days, max |B - A|: ' +
              ', '.join(f'{k} {v:.3g}' if isinstance(v, float) else f'{k} {v}'
                        for k, v in res['physics_B_minus_A_maxabs'].items()))
        if not all(v == 0.0 for v in res['physics_B_minus_A_maxabs'].values()):
            reasons.append('physics differs from R4')
    if res.get('D', {}).get('done') and res['B']['done']:
        D = top / 'D_npzd_3d/croco_rst.nc'
        diff = compare(B, D, PHYS + BIO)
        res['restart_D_minus_B_maxabs'] = diff
        exact = all(isinstance(v, float) and v == 0.0 for v in diff.values())
        res['restart_exact'] = exact
        print('restart 2+3 days vs 5 days, max |D - B|: ' +
              ', '.join(f'{k} {v:.3g}' if isinstance(v, float) else f'{k} {v}' for k, v in diff.items()))
        print(f'restart exact: {exact}')
        if not exact:
            reasons.append('restart not exact')
    if res['B']['done']:
        mask, vol0 = volumes(top / 'B_npzd_5d/croco_rst.nc', -1)
        s0 = bio_stats(inputs_dir() / 'croco_rst_npzd_start_2023-01.nc', -1, mask, volumes(rst_bio, -1)[1])
        s1 = bio_stats(B, -1, mask, vol0)
        res['bio_start'], res['bio_end'] = s0, s1
        print('\nbio tracers, start -> end of B (volume mean; surface mean; min; negatives; non-finite)')
        for n in BIO:
            a, b = s0[n], s1[n]
            print(f'  {n:6s} mean {a["mean"]:9.4f} -> {b["mean"]:9.4f}  surface {a["surface_mean"]:9.4f} -> '
                  f'{b["surface_mean"]:9.4f}  min {b["min"]:9.4g}  neg {b["negative"]}  nonfinite {b["nonfinite"]}')
            if b['nonfinite']:
                reasons.append(f'{n} non-finite')
            if b['min'] < -1e-6:
                reasons.append(f'{n} negative (min {b["min"]:.3g}, {b["negative"]} points)')
        dn = (s1['N_inventory_mmol'] - s0['N_inventory_mmol']) / s0['N_inventory_mmol']
        res['N_inventory_change'] = dn
        print(f'  total nitrogen (NO3+PHYTO+ZOO+DET) change over 5 days: {100 * dn:+.3f} % (open boundaries)')
    print('\noutput sizes (MB): ' + '; '.join(f'{k}: {v["sizes_MB"]}' for k, v in res.items()
                                             if isinstance(v, dict) and 'sizes_MB' in v))
    res['reasons'] = reasons
    (top / 'report.json').write_text(json.dumps(res, indent=1, default=str) + '\n')
    print(f'\nG3_SMOKE={"PASS" if not reasons else "FAIL"} {"; ".join(reasons)}')


if __name__ == '__main__':
    main()
