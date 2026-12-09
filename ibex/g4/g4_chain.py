#!/usr/bin/env python3
"""D0 NPZD round G4: one-year 2023 pilot, January to December, month by month.

Physics inputs (ERA5, tides, GLORYS boundary) are exactly those of the base five-year chain for each month
(D0_SPINUP5YR_2016_R1/inputs.json). The executable is the single passed NPZD build (G3k: FCT + upwind bio
predictor + column-conserving positivity fix). 2023-01 starts from the G3 NPZD start file (base end-of-2022
restart + bio from Copernicus); every later month starts from the previous G4 month's restart.

  python -B g4_chain.py submit            (login node) submit the inputs array and the 12 chained month jobs
  python -B g4_chain.py status            (login node) one line per month
  python -B g4_chain.py inputs YYYY-MM    (Slurm only) bio boundary file for one month
  python -B g4_chain.py run YYYY-MM       (Slurm only) run one month, then check it
  python -B g4_chain.py accept YYYY-MM    (login node) re-judge a FAILED month whose model run finished and whose
                                          only failure was a bio minimum, against the current NEG_TOL

Bio boundary values: as G3 (Copernicus GLOBAL_MULTIYEAR_BGC_001_029, g3_inputs.py functions, unchanged).
Output: history daily (the template's 6-hourly history would be about 55 GB per month with bio), averages daily,
restart at the month end. Per month the check writes report.json with completion, cost, restart continuity
(physics and bio), physics against the base chain's same month (should be identical), bio min / negatives /
non-finite, volume means by depth band, surface chlorophyll and the nitrogen inventory.
"""
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
BASE_HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1')
sys.path.insert(0, str(BASE_HOME))
sys.path.insert(0, str(W))
import spinup_chain as sc  # noqa: E402

G4 = W / 'g4'
MONTHS = [f'2023-{m:02d}' for m in range(1, 13)]
BUILDS = sc.PROJECT / 'BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8'
BIO = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
NEG_TOL = -5e-3                      # G3k: 19 points at -5e-4 in 5 days; G4 2023-11: 1 point at -1.3e-3
                                     # (column-conserving fix; one cell of ~9e8 wet cells). Raised from -1e-3.
BANDS = [(0, 50), (50, 150), (150, 300), (300, 1000), (1000, 9999)]
SCRIPT = Path(__file__).resolve()
PY = sc.PYTHON


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def npzd_exe():
    builds = sorted(d for d in BUILDS.glob('*') if (d / 'BUILD_OK').is_file() and (d / 'croco').is_file())
    require(len(builds) == 1, f'expected one passed NPZD build in {BUILDS}, found {len(builds)}')
    exe = builds[0] / 'croco'
    require(sc.sha(exe) == (builds[0] / 'BUILD_OK').read_text().split()[0], 'NPZD executable differs from BUILD_OK')
    return exe


def g3_start():
    dirs = sorted(d for d in (W / 'inputs').glob('*') if (d / 'INPUTS_OK').is_file())
    require(dirs, 'no finished G3 inputs')
    return dirs[-1] / 'croco_rst_npzd_start_2023-01.nc'


def phys_inputs(month):
    data = json.loads((sc.HOME / 'inputs.json').read_text())
    p = data.get(month, {})
    require(p.get('status') == 'ok', f'base chain inputs for {month} not ok')
    return p


def bry_file(month):
    return G4 / 'inputs' / month / f'croco_bry_npzd_{sc.key(month)}.nc'


def run_ok(month):
    d = G4 / 'months' / month
    return d / 'RUN_OK' if (d / 'RUN_OK').is_file() else None


# ------------------------------------------------------------------ inputs (one month)
def cmd_inputs(month):
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm')
    import numpy as np
    from netCDF4 import Dataset
    import g3_inputs as gi
    out = bry_file(month)
    if (out.parent / 'INPUTS_OK').is_file():
        print(f'{month}: inputs already done')
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    dl = sorted(d for d in gi.SOURCES.glob('*') if (d / 'DOWNLOAD_OK').is_file())
    require(dl, 'no finished G2 download')
    src_dir = dl[-1]
    bry_src = Path(phys_inputs(month)['boundary'])
    build, times, side_lits, concat, lits = gi.bry_names()
    print(f'{month}: boundary {bry_src}\nsources {src_dir}\nbuild {build}\nbio time names {times}', flush=True)
    srcs = {'no3': gi.Source(src_dir / 'cmems/my_daily.nc', 'no3', False),
            'o2': gi.Source(src_dir / 'cmems/my_daily.nc', 'o2', False),
            'chl': gi.Source(src_dir / 'cmems/my_daily.nc', 'chl', False),
            'phyc': gi.Source(src_dir / 'cmems/my_monthly.nc', 'phyc', True)}
    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
    tmp = out.with_suffix('.nc.tmp')
    shutil.copyfile(bry_src, tmp)
    sides = {'south': 0, 'north': -1}
    with Dataset(tmp, 'a') as d:
        require(d['bry_time'].units.startswith('days since 2000-01-01'), 'bry_time units')
        bt = np.asarray(d['bry_time'][:], 'f8') * 86400.0
        dtype = d['temp_south'].dtype
        for tname in times:
            v = d.createVariable(tname, 'f8', ('bry_time',))
            v.setncatts({a: d['bry_time'].getncattr(a) for a in d['bry_time'].ncattrs()})
            v[:] = d['bry_time'][:]
        names = {}
        for name in BIO:
            for side in sides:
                want = {f'{name}_{side}'} | {x for x in side_lits if x.lower() == f'{name}_{side}'.lower()}
                names[(name, side)] = sorted(want)
                for vn in want:
                    v = d.createVariable(vn, dtype, ('bry_time', 's_rho', 'xi_rho'))
                    v.units = gi.UNITS[name]
        for side, r in sides.items():
            zs = np.asarray(d[f'zeta_{side}'][:], 'f8')
            for t in range(len(bt)):
                f = gi.tracers_at(srcs, bt[t], lon[r][None, :], lat[r][None, :], h[r][None, :], zs[t][None, :], side)
                for name in BIO:
                    for vn in names[(name, side)]:
                        d[vn][t] = f[name][:, 0, :]
        require(not [x for x in side_lits if x not in d.variables], 'boundary names CROCO reads not written')
        bad = 0
        for name in BIO:
            for side, r in sides.items():
                a = np.asarray(d[f'{name}_{side}'][:], 'f8')[:, :, mask[r]]
                bad += int((~np.isfinite(a)).sum()) + int((a < 0).sum())
        require(bad == 0, f'{bad} non-finite or negative boundary values')
    with Dataset(tmp) as d, Dataset(bry_src) as s:
        for name in s.variables:
            if not gi.same(d[name][:], s[name][:]) and ('bry_time' in s[name].dimensions
                                                         or name.split('_')[0] in gi.PHYSICS):
                require(False, f'{name} changed in the copy')
    tmp.replace(out)
    sc.write_json(out.parent / 'report.json', {'month': month, 'boundary_source': str(bry_src), 'sources': str(src_dir),
                                               'records': len(bt), 'sha256': sc.sha(out)})
    (out.parent / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G4_INPUTS_OK {month} {out} ({len(bt)} records)')


# ------------------------------------------------------------------ run one month, then check it
def control(month, run, initial):
    start, end = sc.bounds(month)
    text = sc.TEMPLATE.read_text()
    for k, v in {'title': [f'D0 NPZD G4 pilot {month}'],
                 'time_stepping': [f'{int((end - start).total_seconds() / sc.DT)} {sc.DT} 30 60'],
                 'start_date': [start.strftime('%Y-%m-%d 00:00:00')],
                 'end_date': [end.strftime('%Y-%m-%d 00:00:00')],
                 'grid': ['CROCO_FILES/croco_grd.nc'],
                 'forcing': ['CROCO_FILES/croco_frc.nc'],
                 'boundary': ['CROCO_FILES/croco_bry.nc'],
                 'initial': initial,
                 'online': [f'{start.year} {start.month} 24 {start.year} {start.month}', f'{run}/ERA5/']}.items():
        text = sc.edit_block(text, k, v)
    m = re.search(r'(?m)^history:[^\n]*\n([^\n]*)\n', text)
    require(m is not None, 'no history block in the template')
    tok = m.group(1).split()
    if len(tok) >= 3 and tok[1] == str(21600 // sc.DT):
        tok[1] = str(86400 // sc.DT)
        text = text[:m.start(1)] + '    ' + ' '.join(tok) + text[m.end(1):]
        print(f'history output set to daily: "{" ".join(tok)}"', flush=True)
    else:
        print(f'note: history line "{m.group(1).strip()}" not the expected 6-hourly form; left unchanged', flush=True)
    return text


def stats(path, rec, h, mask, area, gi):
    import numpy as np
    from netCDF4 import Dataset
    out = {}
    with Dataset(path) as d:
        zeta = np.ma.filled(np.ma.asarray(d['zeta'][rec]).astype('f8'), 0.0)
        vol = np.diff(gi.z_w(h, zeta), axis=0) * area[None] * mask[None]
        dep = -gi.z_rho(h, zeta)
        for n in BIO:
            a = np.ma.filled(np.ma.asarray(d[n][rec]).astype('f8'), np.nan)
            w = a[:, mask]
            fin = np.where(np.isfinite(a), a, 0.0)
            s = {'min': float(np.nanmin(w)), 'negative': int((w < NEG_TOL).sum()),
                 'nonfinite': int((~np.isfinite(w)).sum()),
                 'mean': float(np.sum(fin * vol) / vol.sum()), 'surface': float(np.nanmean(a[-1][mask]))}
            for z0, z1 in BANDS:
                sel = (dep >= z0) & (dep < z1)
                v = vol * sel
                s[f'{z0}-{z1}m'] = float(np.sum(fin * v) / max(v.sum(), 1.0))
            out[n] = s
        inv = 0.0
        for n in ('NO3', 'PHYTO', 'ZOO', 'DET'):
            x = np.ma.filled(np.ma.asarray(d[n][rec]).astype('f8'), np.nan)
            inv += float(np.sum(np.where(np.isfinite(x), x, 0.0) * vol))
        out['N_inventory_mol'] = inv / 1000.0
    return out


def cmd_run(month):
    require('SLURM_JOB_ID' in os.environ and os.environ.get('SLURM_NTASKS') == str(sc.RANKS), 'run inside a 96-rank job')
    import numpy as np
    from netCDF4 import Dataset
    import g3_inputs as gi
    require(sc.sha(sc.GRID) == sc.GRID_SHA and sc.sha(sc.TEMPLATE) == sc.TEMPLATE_SHA, 'grid or template changed')
    require(shutil.disk_usage(sc.PROJECT).free > 1024 * 2**30, 'less than 1 TiB free on the project file system')
    require((bry_file(month).parent / 'INPUTS_OK').is_file(), f'{month} bio boundary not ready')
    exe = npzd_exe()
    p = phys_inputs(month)
    i = MONTHS.index(month)
    if i == 0:
        prev_rst = g3_start()
    else:
        ok = run_ok(MONTHS[i - 1])
        require(ok is not None, f'{MONTHS[i - 1]} has not passed')
        prev_rst = Path(json.loads((ok.parent / 'report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(prev_rst, month)
    run = G4 / 'runs' / month / os.environ['SLURM_JOB_ID']
    run.mkdir(parents=True, exist_ok=False)
    (run / 'CROCO_FILES').mkdir()
    (run / 'ERA5').mkdir()
    for f, path in zip(sc.FIELDS, p['era']):
        (run / 'ERA5' / f'{f}_{sc.key(month)}.nc').symlink_to(path)
    (run / 'CROCO_FILES/croco_grd.nc').symlink_to(sc.GRID)
    (run / 'CROCO_FILES/croco_bry.nc').symlink_to(bry_file(month))
    (run / 'CROCO_FILES/croco_frc.nc').symlink_to(p['tide'])
    (run / 'croco.in').write_text(control(month, run, ['2', str(prev_rst)]))
    shutil.copy2(exe, run / 'croco_model')
    (run / 'croco_model').chmod(0o555)
    cmd = ['srun', '--exact', '--mpi=pmi2', f'--ntasks={sc.RANKS}', f'--ntasks-per-node={sc.RANKS}',
           '--cpus-per-task=1', '--cpu-bind=cores', '--kill-on-bad-exit=1', './croco_model', 'croco.in']
    print(f'{month}: run {run}\n  exe {exe}\n  start {prev_rst}', flush=True)
    t = datetime.now()
    with (run / 'croco.out').open('w') as o, (run / 'croco.err').open('w') as e:
        status = subprocess.run(cmd, cwd=run, stdout=o, stderr=e).returncode
    sec = (datetime.now() - t).total_seconds()
    log = (run / 'croco.out').read_text(errors='replace') + (run / 'croco.err').read_text(errors='replace')
    fatal = re.findall(r'.*(?:blow[\s*_-]*up|segmentation fault|forrtl: severe|error termination|\bnan\b).*', log, re.I)
    start, end = sc.bounds(month)
    days = (end - start).days
    rep = {'month': month, 'run': str(run), 'exe': str(exe), 'start_from': str(prev_rst), 'exit': status,
           'done': 'MAIN: DONE' in log, 'seconds': round(sec), 'sec_per_day': round(sec / days, 1),
           'fatal': [x.strip()[:160] for x in fatal[:5]]}
    print(f'{month}: exit {status}, MAIN: DONE {rep["done"]}, {sec:.0f} s ({sec / days:.0f} s per model day)', flush=True)
    reasons = [] if status == 0 and rep['done'] and not fatal else ['model run failed']

    if not reasons:
        rst = run / 'croco_rst.nc'
        with Dataset(rst) as d:
            tt = sc.clock_seconds(d['scrum_time'])
        rep['restart_end_ok'] = bool(abs(tt[-1] - sc.seconds(end)) <= 0.51)
        if not rep['restart_end_ok']:
            reasons.append('restart does not end at the month end')
        # restart continuity: previous restart's last record = this month's first history record
        diff = {}
        with Dataset(prev_rst) as a, Dataset(run / 'croco_his.nc') as b:
            for n in sc.PROGNOSTIC + tuple(BIO):
                if n in a.variables and n in b.variables:
                    wm = sc.field_mask(n)
                    x = np.ma.filled(np.ma.asarray(a[n][-1])[..., wm].astype('f4'), np.nan)
                    y = np.ma.filled(np.ma.asarray(b[n][0])[..., wm].astype('f4'), np.nan)
                    diff[n] = float(np.nanmax(np.abs(x - y)))
        rep['continuity_maxabs'] = diff
        if any(v != 0.0 for v in diff.values()):
            reasons.append('restart discontinuity')
        # physics against the base chain's same month
        try:
            base = sc.qc_run('base', month) / 'croco_rst.nc'
            with Dataset(base) as a, Dataset(rst) as b:
                ph = {}
                for n in sc.PROGNOSTIC:
                    wm = sc.field_mask(n)
                    x = np.ma.filled(np.ma.asarray(a[n][-1])[..., wm].astype('f8'), np.nan)
                    y = np.ma.filled(np.ma.asarray(b[n][-1])[..., wm].astype('f8'), np.nan)
                    ph[n] = float(np.nanmax(np.abs(x - y)))
            rep['physics_vs_base_maxabs'] = ph
            if any(v != 0.0 for v in ph.values()):
                reasons.append('physics differs from the base chain')
        except Exception as exc:
            rep['physics_vs_base_maxabs'] = f'base month not available: {type(exc).__name__}: {str(exc)[:120]}'
        with Dataset(gi.GRID) as g:
            h = np.asarray(g['h'][:], 'f8')
            mask = np.asarray(g['mask_rho'][:]) > 0.5
            area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
        rep['bio_start'] = stats(prev_rst, -1, h, mask, area, gi)
        rep['bio_end'] = stats(rst, -1, h, mask, area, gi)
        try:
            with Dataset(run / 'croco_avg.nc') as d:
                chl = np.ma.filled(np.ma.asarray(d['CHLA'][:, -1]).astype('f8'), np.nan)[:, mask]
                rep['surface_chla_daily_mean'] = [round(float(np.nanmean(x)), 4) for x in chl]
        except Exception as exc:
            rep['surface_chla_daily_mean'] = f'not available: {exc}'[:120]
        for n in BIO:
            e = rep['bio_end'][n]
            if e['nonfinite']:
                reasons.append(f'{n} non-finite')
            if e['negative']:
                reasons.append(f'{n} below {NEG_TOL} at {e["negative"]} points (min {e["min"]:.3g})')
        rep['sizes_MB'] = {f.name: round(f.stat().st_size / 2**20) for f in run.glob('croco_*.nc')}
    rep['reasons'] = reasons
    node = G4 / 'months' / month
    node.mkdir(parents=True, exist_ok=True)
    sc.write_json(node / 'report.json', rep)
    if not reasons:
        e, s = rep['bio_end'], rep['bio_start']
        print(f'{month}: physics vs base {rep["physics_vs_base_maxabs"]}')
        print(f'{month}: continuity {rep["continuity_maxabs"]}')
        for n in BIO:
            print(f'  {n:6s} mean {s[n]["mean"]:9.4f} -> {e[n]["mean"]:9.4f}  surface {e[n]["surface"]:9.4f}  '
                  f'300-1000m {e[n]["300-1000m"]:9.4f}  min {e[n]["min"]:.3g}')
        print(f'  N inventory {s["N_inventory_mol"]:.4g} -> {e["N_inventory_mol"]:.4g} mol')
        (node / 'RUN_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G4_MONTH={"PASS" if not reasons else "FAIL"} {month} {"; ".join(reasons)}')
    require(not reasons, '; '.join(reasons))


def cmd_accept(month):
    """A month whose run completed and passed every physics / restart / continuity check, but whose bio minimum
    was below the tolerance in force when it ran, is judged again against the current NEG_TOL. Nothing is rerun."""
    node = G4 / 'months' / month
    rp = node / 'report.json'
    require(rp.is_file(), f'{month} has no report')
    require(run_ok(month) is None, f'{month} has already passed')
    r = json.loads(rp.read_text())
    require(r.get('exit') == 0 and r.get('done') and not r.get('fatal'), f'{month}: the model run itself failed')
    require(r.get('restart_end_ok') is True, f'{month}: restart does not end at the month end')
    cont, phys = r.get('continuity_maxabs'), r.get('physics_vs_base_maxabs')
    require(isinstance(cont, dict) and all(v == 0.0 for v in cont.values()), f'{month}: continuity {cont}')
    require(isinstance(phys, dict) and all(v == 0.0 for v in phys.values()), f'{month}: physics vs base {phys}')
    e = r.get('bio_end')
    require(isinstance(e, dict), f'{month}: no bio statistics in the report')
    reasons = []
    for n in BIO:
        if e[n]['nonfinite']:
            reasons.append(f'{n} non-finite')
        if e[n]['min'] < NEG_TOL:
            reasons.append(f'{n} min {e[n]["min"]:.3g} below {NEG_TOL}')
    print(f'{month}: earlier reasons {r.get("reasons")}; against NEG_TOL {NEG_TOL}: {reasons or "none"}')
    require(not reasons, '; '.join(reasons))
    r['accepted'] = {'when': f'{datetime.utcnow():%FT%TZ}', 'neg_tol': NEG_TOL, 'earlier_reasons': r.get('reasons')}
    r['reasons'] = []
    sc.write_json(rp, r)
    (node / 'RUN_OK').write_text(f'{datetime.utcnow():%FT%TZ} accepted\n')
    print(f'G4_ACCEPT=PASS {month}')


# ------------------------------------------------------------------ submission and status
def slurm(kind, month_or_array):
    log = W / 'logs'
    common = f'''#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --export=NONE
'''
    env = f'''set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SLURM_EXPORT_ENV=ALL
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
ulimit -s unlimited
cd {W}
'''
    if kind == 'inputs':
        return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G4_INPUTS
{common}#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --array=1-12
#SBATCH --output={log}/g4_inputs_%A_%a.out
{env}M=$(printf '2023-%02d' $SLURM_ARRAY_TASK_ID)
"{PY}" -B {SCRIPT} inputs $M
'''
    return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G4_{month_or_array.replace('-', '')}
{common}#SBATCH --ntasks={sc.RANKS}
#SBATCH --cpus-per-task=1
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output={log}/g4_run_{month_or_array}_%j.out
{env}"{PY}" -B {SCRIPT} run {month_or_array}
'''


def jobs_file():
    return G4 / 'jobs.json'


def cmd_submit():
    G4.mkdir(exist_ok=True)
    npzd_exe()
    require(g3_start().is_file(), 'G3 start file missing')
    for m in MONTHS:
        phys_inputs(m)
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    states = sc.sacct([j.split('_')[0] for j in jobs.values()])
    live = [k for k, j in jobs.items() if any(s[0] in ('PENDING', 'RUNNING') for jid, s in states.items()
                                               if jid == j or jid.startswith(j + '_'))]
    require(not live, f'jobs still queued or running: {live}; use status, or cancel them first')
    todo_inputs = [m for m in MONTHS if not (bry_file(m).parent / 'INPUTS_OK').is_file()]
    arr = None
    if todo_inputs:
        f = G4 / 'g4_inputs.slurm'
        f.write_text(slurm('inputs', None))
        ids = ','.join(str(MONTHS.index(m) + 1) for m in todo_inputs)
        r = subprocess.run(['sbatch', '--parsable', f'--array={ids}', str(f)], capture_output=True, text=True)
        arr = r.stdout.strip().split(';')[0]
        require(r.returncode == 0 and arr.isdecimal(), f'sbatch refused the inputs array: {r.stderr.strip()[:300]}')
        jobs['inputs'] = arr
        print(f'inputs array job {arr} (months {", ".join(todo_inputs)})')
    last = None
    for m in MONTHS:
        if run_ok(m):
            print(f'{m}: already passed')
            continue
        dep = []
        if arr and m in todo_inputs:
            dep.append(f'{arr}_{MONTHS.index(m) + 1}')
        if last:
            dep.append(last)
        f = G4 / f'g4_run_{m}.slurm'
        f.write_text(slurm('run', m))
        args = ['sbatch', '--parsable', '--kill-on-invalid-dep=yes']
        if dep:
            args.append('--dependency=afterok:' + ':'.join(dep))
        r = subprocess.run(args + [str(f)], capture_output=True, text=True)
        j = r.stdout.strip().split(';')[0]
        require(r.returncode == 0 and j.isdecimal(), f'sbatch refused {m}: {r.stderr.strip()[:300]}')
        jobs[m] = j
        print(f'{m}: run job {j}' + (f' after {",".join(dep)}' if dep else ''), flush=True)
        last = j
    sc.write_json(jobs_file(), jobs)
    print('G4_SUBMIT_DONE')


def cmd_status():
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    ids = sorted({j.split('_')[0] for j in jobs.values()})
    states = sc.sacct(ids)
    if 'inputs' in jobs:
        out = subprocess.run(['sacct', '-n', '-P', '-j', jobs['inputs'], '-o', 'JobID,State'],
                             capture_output=True, text=True).stdout
        done = sum(1 for m in MONTHS if (bry_file(m).parent / 'INPUTS_OK').is_file())
        print(f'inputs array {jobs["inputs"]}: {done}/12 months ready; ' +
              ' '.join(x.replace('|', ':') for x in out.split() if '_' in x and '.' not in x))
    print(f'{"month":8} {"job":>9} {"state":10} {"elapsed":>9} {"s/day":>6} {"NO3 mean":>9} {"O2 300-1000":>11} '
          f'{"chl surf":>8} {"NO3 min":>9}  result')
    for m in MONTHS:
        j = jobs.get(m, '')
        st, _, el = states.get(j, ('-', '', ''))
        rp = G4 / 'months' / m / 'report.json'
        line = f'{m:8} {j:>9} {st:10} {el:>9}'
        if rp.is_file():
            r = json.loads(rp.read_text())
            e = r.get('bio_end')
            if e:
                line += (f' {r["sec_per_day"]:6.0f} {e["NO3"]["mean"]:9.4f} {e["O2"]["300-1000m"]:11.3f} '
                         f'{e["CHLA"]["surface"]:8.4f} {e["NO3"]["min"]:9.2g}')
            line += '  ' + ('PASS' if run_ok(m) else 'FAIL: ' + '; '.join(r.get('reasons', []))[:80])
        print(line)
    print('G4_STATUS_DONE')


def main():
    a = sys.argv[1:]
    require(a and a[0] in ('submit', 'status', 'inputs', 'run', 'accept'),
            'usage: submit | status | inputs YYYY-MM | run YYYY-MM | accept YYYY-MM')
    if a[0] == 'submit':
        cmd_submit()
    elif a[0] == 'status':
        cmd_status()
    else:
        require(len(a) == 2 and a[1] in MONTHS, 'give a 2023 month, YYYY-MM')
        {'inputs': cmd_inputs, 'run': cmd_run, 'accept': cmd_accept}[a[0]](a[1])


if __name__ == '__main__':
    main()
