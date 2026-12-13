#!/usr/bin/env python3
"""D0 NPZD round G6, test C: five-year D0 bio spin-up, 2018-01 to 2022-12, along the base physics chain.

Physics inputs (ERA5, tides, GLORYS boundary) are exactly the base five-year chain's for each month
(D0_SPINUP5YR_2016_R1/inputs.json), and the base chain's end-of-2017 restart is the physical start, so the
physics must stay identical to the base chain month by month (checked). Biology: G6 build "w15" (wDet 15 m/d,
G3k positivity fixes, no diagnostics), cold-started on 2018-01-01 from Copernicus (as G3 did for 2023).
Bio boundary values every month: Copernicus GLOBAL_MULTIYEAR_BGC_001_029 (g3_inputs.py functions, unchanged).

Output is reduced against G4 (G4's daily history + averages would be about 28 GB a month, 1.7 TB for five
years): per month ONE monthly-mean average record, the history file's first and last record, and the restart,
about 3.5 GB a month. Every month's report.json keeps the depth-band means of all six tracers, so the drift of
every band over the five years can be followed with `status` and plotted later.

  python -B g6_spin.py submit [BUILDJOB]   (login node) submit what is not done yet: the Copernicus download,
                                           the start file, the 60 boundary files (array) and the 60 chained
                                           months. With the G6 build array job id, the first month waits for it.
                                           Safe to rerun: months that passed are skipped.
  python -B g6_spin.py status              (login node) one line per month
  python -B g6_spin.py accept YYYY-MM      (login node) as G4: re-judge a month that failed only on a bio minimum
  python -B g6_spin.py download | start | inputs YYYY-MM | run YYYY-MM     (Slurm only)
"""
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timedelta
from pathlib import Path

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
BASE_HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1')
sys.path.insert(0, str(BASE_HOME))
sys.path.insert(0, str(W))
import spinup_chain as sc  # noqa: E402
import g4_chain as g4  # noqa: E402
import g6_runs as g6r  # noqa: E402

ROOT = Path('/ibex/project/c2383/CROCO_SETUP')
SPIN = W / 'g6' / 'spin'
YEARS = list(range(2018, 2023))
MONTHS = [f'{y}-{m:02d}' for y in YEARS for m in range(1, 13)]
START_MONTH = MONTHS[0]
PREV_BASE = '2017-12'                    # the base chain month whose restart starts the spin-up
SOURCES = ROOT / 'DATA/CROCO_PARENT_D0_FORCING/BGC_SOURCES_SPIN2018_R1'
CM = ROOT / 'ENVS/croco_pyenv/bin/copernicusmarine'
BIO = g4.BIO
NEG_TOL = g4.NEG_TOL
SCRIPT = Path(__file__).resolve()
PY = sc.PYTHON


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def spin_exe():
    return g6r.g6_exe('w15')


def start_file():
    return SPIN / 'inputs' / 'start' / f'croco_rst_npzd_start_{START_MONTH}.nc'


def bry_file(month):
    return SPIN / 'inputs' / month / f'croco_bry_npzd_{sc.key(month)}.nc'


def node(month):
    return SPIN / 'months' / month


def run_ok(month):
    return (node(month) / 'RUN_OK').is_file()


def source_dir():
    dl = sorted(d for d in SOURCES.glob('*') if (d / 'DOWNLOAD_OK').is_file())
    require(dl, f'no finished spin-up download in {SOURCES}')
    return dl[-1]


# ------------------------------------------------------------------ Copernicus, one file pair per year
def cmd_download():
    """Daily chl/no3/o2 and monthly chl/no3/o2/phyc, one pair of files per year, each overlapping its neighbours
    by about a month, so that every model time lies strictly inside at least one file (g3_inputs.Source needs
    records on both sides of a time)."""
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm')
    import hashlib
    from netCDF4 import Dataset
    import g3_inputs as gi
    out = SOURCES / os.environ['SLURM_JOB_ID'] / 'cmems'
    out.mkdir(parents=True)
    with Dataset(gi.GRID) as g:
        lon, lat = g['lon_rho'][:], g['lat_rho'][:]
    box = (float(lon.min()) - 0.4, float(lon.max()) + 0.4, float(lat.min()) - 0.4, float(lat.max()) + 0.4)
    for y in YEARS:
        jobs = [(f'my_daily_{y}', 'cmems_mod_glo_bgc_my_0.25deg_P1D-m', ['chl', 'no3', 'o2'],
                 f'{y - 1}-12-15', f'{y + 1}-01-15'),
                (f'my_monthly_{y}', 'cmems_mod_glo_bgc_my_0.25deg_P1M-m', ['chl', 'no3', 'o2', 'phyc'],
                 f'{y - 1}-11-01', f'{y + 1}-02-01')]
        for tag, ds, vs, t0, t1 in jobs:
            f = out / f'{tag}.nc'
            cmd = [str(CM), 'subset', '--dataset-id', ds]
            for v in vs:
                cmd += ['--variable', v]
            cmd += ['--start-datetime', f'{t0}T00:00:00', '--end-datetime', f'{t1}T00:00:00',
                    '--minimum-longitude', f'{box[0]:.2f}', '--maximum-longitude', f'{box[1]:.2f}',
                    '--minimum-latitude', f'{box[2]:.2f}', '--maximum-latitude', f'{box[3]:.2f}',
                    '--minimum-depth', '0', '--maximum-depth', '3000',
                    '--output-directory', str(out), '--output-filename', f.name, '--disable-progress-bar']
            print(' '.join(cmd), flush=True)
            r = subprocess.run(cmd, capture_output=True, text=True)
            print(r.stdout[-600:], r.stderr[-1200:], flush=True)
            require(r.returncode == 0 and f.is_file(), f'CMEMS subset failed for {tag}')
            with Dataset(f) as d:
                n = len(d['time'])
                print(f'{tag}: {n} records, {f.stat().st_size / 2**20:.0f} MB', flush=True)
    sums = []
    for f in sorted(out.glob('*.nc')):
        h = hashlib.sha256(f.read_bytes()).hexdigest()
        sums.append(f'{h}  {f.name}')
    (out.parent / 'SHA256SUMS').write_text('\n'.join(sums) + '\n')
    (out.parent / 'DOWNLOAD_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G6_SPIN_DOWNLOAD_OK {out.parent}')


class MultiSource:
    """g3_inputs.Source over several overlapping yearly files: each time is taken from a file whose records
    bracket it (the first such file), so results are those of a single continuous file."""

    def __init__(self, files, var, monthly):
        import g3_inputs as gi
        self.parts = [gi.Source(f, var, monthly) for f in files]
        self.depth = self.parts[0].depth
        self.units = self.parts[0].units
        for p in self.parts:
            require(len(p.depth) == len(self.depth) and (abs(p.depth - self.depth) < 1e-3).all(),
                    f'{var}: depth levels differ between the yearly files')

    def at_time(self, tsec, lon, lat, tag):
        for p in self.parts:
            if p.t[0] < tsec < p.t[-1] or tsec in p.t:
                return p.at_time(tsec, lon, lat, tag)
        require(False, f'model time {tsec} not inside any source file')


def sources():
    d = source_dir() / 'cmems'
    daily = sorted(d.glob('my_daily_*.nc'))
    monthly = sorted(d.glob('my_monthly_*.nc'))
    require(len(daily) == len(YEARS) and len(monthly) == len(YEARS), f'expected {len(YEARS)} yearly files in {d}')
    return {'no3': MultiSource(daily, 'no3', False), 'o2': MultiSource(daily, 'o2', False),
            'chl': MultiSource(daily, 'chl', False), 'phyc': MultiSource(monthly, 'phyc', True)}


# ------------------------------------------------------------------ start file (base end-of-2017 restart + bio)
def cmd_start():
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm')
    import numpy as np
    from netCDF4 import Dataset
    import g3_inputs as gi
    out = start_file()
    if (out.parent / 'INPUTS_OK').is_file():
        print(f'start file already done: {out}')
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    rst_src = Path(json.loads((BASE_HOME / f'nodes/{PREV_BASE}_qc/report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(rst_src, START_MONTH)
    srcs = sources()
    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
    tmp = out.with_suffix('.nc.tmp')
    shutil.copyfile(rst_src, tmp)
    with Dataset(tmp, 'a') as d:
        tt = np.asarray(d['scrum_time'][:], 'f8')
        zeta = np.asarray(d['zeta'][:], 'f8')
        fields = [gi.tracers_at(srcs, tt[r], lon, lat, h, zeta[r], 'grid') for r in range(len(tt))]
        for name in BIO:
            v = d.createVariable(name, d['temp'].dtype, d['temp'].dimensions)
            v.long_name = f'{name} (NPZD start, G6 spin-up)'
            v.units = gi.UNITS[name]
            for r in range(len(tt)):
                v[r] = fields[r][name]
        d.npzd_start = 'G6 spin-up: bio tracers appended by g6_spin.py start; physics unchanged'
    with Dataset(tmp) as d, Dataset(rst_src) as s:
        for name in gi.PHYSICS:
            require(gi.same(d[name][:], s[name][:]), f'{name} changed')
        bad = 0
        for name in BIO:
            a = np.asarray(d[name][-1], 'f8')[:, mask]
            bad += int((~np.isfinite(a)).sum()) + int((a < 0).sum())
            print(f'  {name:6s} min {np.nanmin(a):9.4f} mean {np.nanmean(a):9.4f} max {np.nanmax(a):9.4f}')
        require(bad == 0, f'{bad} non-finite or negative start values')
    tmp.replace(out)
    sc.write_json(out.parent / 'report.json', {'restart_source': str(rst_src), 'sources': str(source_dir()),
                                               'sha256': sc.sha(out)})
    (out.parent / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G6_SPIN_START_OK {out}')


# ------------------------------------------------------------------ boundary file (one month)
def cmd_inputs(month):
    """As g4_chain.py inputs, with the spin-up's yearly Copernicus files."""
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm')
    import numpy as np
    from netCDF4 import Dataset
    import g3_inputs as gi
    out = bry_file(month)
    if (out.parent / 'INPUTS_OK').is_file():
        print(f'{month}: inputs already done')
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    bry_src = Path(g4.phys_inputs(month)['boundary'])
    build, times, side_lits, concat, lits = gi.bry_names()
    srcs = sources()
    print(f'{month}: boundary {bry_src}\nsources {source_dir()}\nbio time names {times}', flush=True)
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
    sc.write_json(out.parent / 'report.json', {'month': month, 'boundary_source': str(bry_src),
                                               'sources': str(source_dir()), 'records': len(bt),
                                               'sha256': sc.sha(out)})
    (out.parent / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G6_SPIN_INPUTS_OK {month} {out} ({len(bt)} records)')


# ------------------------------------------------------------------ run one month
def first_line(text, key):
    m = re.search(rf'(?m)^{key}:[^\n]*\n([^\n]*)\n', text)
    require(m is not None, f'no "{key}:" block in the template')
    return m


def control(month, run, initial):
    """G4's croco.in (daily history), then history every month (first and last record only) and one
    monthly-mean average record."""
    text = g4.control(month, run, initial).replace('D0 NPZD G4 pilot', 'D0 NPZD G6 spin-up')
    start, end = sc.bounds(month)
    steps = int((end - start).total_seconds() / sc.DT)
    m = first_line(text, 'history')
    tok = m.group(1).split()
    require(len(tok) >= 3 and tok[1] == str(86400 // sc.DT), f'history line not daily after G4 edit: {tok}')
    tok[1] = str(steps)
    text = text[:m.start(1)] + '    ' + ' '.join(tok) + text[m.end(1):]
    m = first_line(text, 'averages')
    tok = m.group(1).split()
    # CROCO 2.x: "averages: ntsavg, navg, nrpfavg" (3 numbers; the template has "0 1440 0"); older versions put
    # ldefavg (T/F) first. navg is the number before the last either way.
    require(len(tok) in (3, 4) and tok[-2] in (str(86400 // sc.DT), str(21600 // sc.DT)),
            f'averages line not the expected daily / 6-hourly form: {tok}')
    tok[-2] = str(steps)
    text = text[:m.start(1)] + '    ' + ' '.join(tok) + text[m.end(1):]
    print(f'history every {steps} steps (start and end records), averages over {steps} steps (one monthly mean)')
    return text


def cmd_run(month):
    require('SLURM_JOB_ID' in os.environ and os.environ.get('SLURM_NTASKS') == str(sc.RANKS), 'run inside a 96-rank job')
    import numpy as np
    from netCDF4 import Dataset
    import g3_inputs as gi
    require(sc.sha(sc.GRID) == sc.GRID_SHA and sc.sha(sc.TEMPLATE) == sc.TEMPLATE_SHA, 'grid or template changed')
    require(shutil.disk_usage(sc.PROJECT).free > 1024 * 2**30, 'less than 1 TiB free on the project file system')
    require((bry_file(month).parent / 'INPUTS_OK').is_file(), f'{month} bio boundary not ready')
    exe = spin_exe()
    p = g4.phys_inputs(month)
    i = MONTHS.index(month)
    if i == 0:
        require((start_file().parent / 'INPUTS_OK').is_file(), 'start file not ready')
        prev_rst = start_file()
    else:
        require(run_ok(MONTHS[i - 1]), f'{MONTHS[i - 1]} has not passed')
        prev_rst = Path(json.loads((node(MONTHS[i - 1]) / 'report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(prev_rst, month)
    run = SPIN / 'runs' / month / os.environ['SLURM_JOB_ID']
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
        try:
            with Dataset(sc.qc_run('base', month) / 'croco_rst.nc') as a, Dataset(rst) as b:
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
        rep['bio_start'] = g4.stats(prev_rst, -1, h, mask, area, gi)
        rep['bio_end'] = g4.stats(rst, -1, h, mask, area, gi)
        try:
            with Dataset(run / 'croco_avg.nc') as d:
                chl = np.ma.filled(np.ma.asarray(d['CHLA'][:, -1]).astype('f8'), np.nan)[:, mask]
                rep['surface_chla_monthly_mean'] = round(float(np.nanmean(chl)), 4)
        except Exception as exc:
            rep['surface_chla_monthly_mean'] = f'not available: {exc}'[:120]
        for n in BIO:
            e = rep['bio_end'][n]
            if e['nonfinite']:
                reasons.append(f'{n} non-finite')
            if e['negative']:
                reasons.append(f'{n} below {NEG_TOL} at {e["negative"]} points (min {e["min"]:.3g})')
        rep['sizes_MB'] = {f.name: round(f.stat().st_size / 2**20) for f in run.glob('croco_*.nc')}
    rep['reasons'] = reasons
    nd = node(month)
    nd.mkdir(parents=True, exist_ok=True)
    sc.write_json(nd / 'report.json', rep)
    if not reasons:
        e, s = rep['bio_end'], rep['bio_start']
        print(f'{month}: physics vs base {rep["physics_vs_base_maxabs"]}')
        for n in BIO:
            print(f'  {n:6s} mean {s[n]["mean"]:9.4f} -> {e[n]["mean"]:9.4f}  surface {e[n]["surface"]:9.4f}  '
                  f'300-1000m {e[n]["300-1000m"]:9.4f}  min {e[n]["min"]:.3g}')
        print(f'  N inventory {s["N_inventory_mol"]:.4g} -> {e["N_inventory_mol"]:.4g} mol; output MB {rep["sizes_MB"]}')
        (nd / 'RUN_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G6_SPIN_MONTH={"PASS" if not reasons else "FAIL"} {month} {"; ".join(reasons)}')
    require(not reasons, '; '.join(reasons))


def cmd_accept(month):
    """As g4_chain.py accept: a month that completed and passed every physics / restart / continuity check but
    failed only on a bio minimum is judged again against NEG_TOL (min below NEG_TOL still fails). Nothing reruns."""
    nd = node(month)
    rp = nd / 'report.json'
    require(rp.is_file(), f'{month} has no report')
    require(not run_ok(month), f'{month} has already passed')
    r = json.loads(rp.read_text())
    require(r.get('exit') == 0 and r.get('done') and not r.get('fatal'), f'{month}: the model run itself failed')
    require(r.get('restart_end_ok') is True, f'{month}: restart does not end at the month end')
    cont, phys = r.get('continuity_maxabs'), r.get('physics_vs_base_maxabs')
    require(isinstance(cont, dict) and all(v == 0.0 for v in cont.values()), f'{month}: continuity {cont}')
    require(isinstance(phys, dict) and all(v == 0.0 for v in phys.values()), f'{month}: physics vs base {phys}')
    e = r['bio_end']
    reasons = [f'{n} non-finite' for n in BIO if e[n]['nonfinite']]
    reasons += [f'{n} min {e[n]["min"]:.3g} below {NEG_TOL}' for n in BIO if e[n]['min'] < NEG_TOL]
    print(f'{month}: earlier reasons {r.get("reasons")}; against NEG_TOL {NEG_TOL}: {reasons or "none"}')
    require(not reasons, '; '.join(reasons))
    r['accepted'] = {'when': f'{datetime.utcnow():%FT%TZ}', 'neg_tol': NEG_TOL, 'earlier_reasons': r.get('reasons')}
    r['reasons'] = []
    sc.write_json(rp, r)
    (nd / 'RUN_OK').write_text(f'{datetime.utcnow():%FT%TZ} accepted\n')
    print(f'G6_SPIN_ACCEPT=PASS {month}')


# ------------------------------------------------------------------ submission and status
ENV = f'''set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SLURM_EXPORT_ENV=ALL
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
ulimit -s unlimited
cd {W}
'''
HEAD = '''#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --export=NONE
'''


def slurm(kind, month=None):
    log = W / 'logs'
    if kind in ('download', 'start'):
        return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G6S_{kind.upper()}
{HEAD}#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output={log}/g6_spin_{kind}_%j.out
{ENV}"{PY}" -B {SCRIPT} {kind}
'''
    if kind == 'inputs':
        return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G6S_INPUTS
{HEAD}#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output={log}/g6_spin_inputs_%A_%a.out
{ENV}MONTHS=({' '.join(MONTHS)})
M=${{MONTHS[$((SLURM_ARRAY_TASK_ID - 1))]}}
"{PY}" -B {SCRIPT} inputs $M
'''
    return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G6S_{month.replace('-', '')}
{HEAD}#SBATCH --ntasks={sc.RANKS}
#SBATCH --cpus-per-task=1
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output={log}/g6_spin_run_{month}_%j.out
{ENV}"{PY}" -B {SCRIPT} run {month}
'''


def jobs_file():
    return SPIN / 'jobs.json'


def sbatch(script, dep=(), array=None):
    args = ['sbatch', '--parsable', '--kill-on-invalid-dep=yes']
    if array:
        args.append(f'--array={array}')
    dep = [d for d in dep if d]
    if dep:
        args.append('--dependency=afterok:' + ':'.join(dep))
    r = subprocess.run(args + [str(script)], capture_output=True, text=True)
    j = r.stdout.strip().split(';')[0]
    require(r.returncode == 0 and j.isdecimal(), f'sbatch refused {script.name}: {r.stderr.strip()[:300]}')
    return j


def cmd_submit(build=None):
    SPIN.mkdir(parents=True, exist_ok=True)
    (W / 'logs').mkdir(exist_ok=True)
    for m in MONTHS:
        g4.phys_inputs(m)
    rst_src = Path(json.loads((BASE_HOME / f'nodes/{PREV_BASE}_qc/report.json').read_text())['run']) / 'croco_rst.nc'
    require(rst_src.is_file(), f'base restart {rst_src} missing')
    print(f'base start restart {rst_src}')
    print(f'exe: {spin_exe() if not build else f"G6 build array {build}, task 1 (checked when each month starts)"}')
    control(MONTHS[0], SPIN / 'dry_run_check', ['2', str(start_file())])   # template edits work (text only)
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    ids = sorted({j.split('_')[0] for j in jobs.values()})
    states = sc.sacct(ids)
    live = [k for k, j in jobs.items() if any(s[0] in ('PENDING', 'RUNNING') for jid, s in states.items()
                                               if jid == j or jid.startswith(j + '_'))]
    require(not live, f'jobs still queued or running: {live}; use status, or cancel them first')
    dl = None
    if not any((d / 'DOWNLOAD_OK').is_file() for d in SOURCES.glob('*')):
        f = SPIN / 'g6_spin_download.slurm'
        f.write_text(slurm('download'))
        dl = jobs['download'] = sbatch(f)
        print(f'download job {dl}')
    st = None
    if not (start_file().parent / 'INPUTS_OK').is_file():
        f = SPIN / 'g6_spin_start.slurm'
        f.write_text(slurm('start'))
        st = jobs['start'] = sbatch(f, [dl])
        print(f'start-file job {st}' + (f' after {dl}' if dl else ''))
    todo = [m for m in MONTHS if not (bry_file(m).parent / 'INPUTS_OK').is_file()]
    arr = None
    if todo:
        f = SPIN / 'g6_spin_inputs.slurm'
        f.write_text(slurm('inputs'))
        arr = jobs['inputs'] = sbatch(f, [dl], array=','.join(str(MONTHS.index(m) + 1) for m in todo) + '%12')
        print(f'boundary inputs array job {arr} ({len(todo)} months, at most 12 at a time)')
    last = None
    for m in MONTHS:
        if run_ok(m):
            print(f'{m}: already passed')
            continue
        dep = [last]
        if last is None:
            dep += [st, f'{build}_1' if build else None]
        if arr and m in todo:
            dep.append(f'{arr}_{MONTHS.index(m) + 1}')
        f = SPIN / f'g6_spin_run_{m}.slurm'
        f.write_text(slurm('run', m))
        last = jobs[m] = sbatch(f, dep)
        print(f'{m}: run job {last}' + (f' after {",".join(d for d in dep if d)}' if any(dep) else ''), flush=True)
    sc.write_json(jobs_file(), jobs)
    print('G6_SPIN_SUBMIT_DONE')


def cmd_status():
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    ids = sorted({j.split('_')[0] for j in jobs.values()})
    states = sc.sacct(ids)
    for k in ('download', 'start'):
        if k in jobs:
            print(f'{k} job {jobs[k]}: {states.get(jobs[k], ("-",))[0]}')
    if 'inputs' in jobs:
        done = sum(1 for m in MONTHS if (bry_file(m).parent / 'INPUTS_OK').is_file())
        print(f'boundary inputs array {jobs["inputs"]}: {done}/{len(MONTHS)} months ready')
    print(f'{"month":8} {"job":>9} {"state":10} {"elapsed":>9} {"s/day":>6} {"O2 300-1000":>11} {"O2 >1000":>9} '
          f'{"O2 150-300":>10} {"NO3 300-1000":>12} {"DET 50-150":>10} {"chl surf":>8} {"N inv (mol)":>12} '
          f'{"min":>9}  result')
    for m in MONTHS:
        j = jobs.get(m, '')
        st, _, el = states.get(j, ('-', '', ''))
        line = f'{m:8} {j:>9} {st:10} {el:>9}'
        rp = node(m) / 'report.json'
        if rp.is_file():
            r = json.loads(rp.read_text())
            e = r.get('bio_end')
            if e:
                mins = min(e[n]['min'] for n in BIO)
                chl = r.get('surface_chla_monthly_mean')
                line += (f' {r["sec_per_day"]:6.0f} {e["O2"]["300-1000m"]:11.3f} {e["O2"]["1000-9999m"]:9.3f} '
                         f'{e["O2"]["150-300m"]:10.3f} {e["NO3"]["300-1000m"]:12.3f} {e["DET"]["50-150m"]:10.4f} '
                         f'{chl if isinstance(chl, float) else float("nan"):8.4f} {e["N_inventory_mol"]:12.5g} '
                         f'{mins:9.2g}')
            line += '  ' + ('PASS' if run_ok(m) else 'FAIL: ' + '; '.join(r.get('reasons', []))[:70])
        print(line)
    print('G6_SPIN_STATUS_DONE')


def main():
    a = sys.argv[1:]
    cmds = ('submit', 'status', 'accept', 'download', 'start', 'inputs', 'run')
    require(a and a[0] in cmds, 'usage: ' + ' | '.join(cmds))
    if a[0] == 'submit':
        require(len(a) == 1 or (len(a) == 2 and a[1].isdecimal()), 'submit [G6_BUILD_ARRAY_JOB]')
        cmd_submit(a[1] if len(a) == 2 else None)
    elif a[0] == 'status':
        cmd_status()
    elif a[0] in ('download', 'start'):
        {'download': cmd_download, 'start': cmd_start}[a[0]]()
    else:
        require(len(a) == 2 and a[1] in MONTHS, 'give a month 2018-01 .. 2022-12')
        {'inputs': cmd_inputs, 'run': cmd_run, 'accept': cmd_accept}[a[0]](a[1])


if __name__ == '__main__':
    main()
