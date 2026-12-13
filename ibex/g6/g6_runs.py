#!/usr/bin/env python3
"""D0 NPZD round G6, tests A and B: January-March 2023, compared with G5 w15 (wDet 15 m/d, same months).

  sed   test A: seabed remineralisation. G6 build w15sed (wDet 15 + seabed remineralisation + diagnostics),
        G3 start file, G4 boundary files. Differs from G5 w15 ONLY by the seabed block.
  woa   test B: deep O2 from WOA23. G5 build wdet15 (the very executable of G5 w15), start and boundary
        files from g6_woa_inputs.py (O2 below 200-300 m from WOA23). Differs from G5 w15 ONLY in O2 inputs.

Each month writes daily history / averages as G5, plus the monthly-mean budget files croco_dia_avg.nc and
croco_diabio_avg.nc (both executables have the diagnostics), so g5_budget-style analysis works on them too.

  python -B g6_runs.py submit [BUILDJOB] [WOAJOB]   (login node) submit the 6 runs (2 chains of 3 months); with
                                                    the G6 build array job id and the WOA inputs job id, the
                                                    first months wait for them
  python -B g6_runs.py status                       (login node) one line per chain and month, with the
                                                    difference to G5 w15 at the same month end
  python -B g6_runs.py run VARIANT YYYY-MM          (Slurm only)

Checks per month (as G5): run completed, restart at the month end, restart continuity (physics + bio), bio
finite and not below NEG_TOL. Physics against the base chain is reported (must be 0: biology does not feed back).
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
import g4_chain as g4  # noqa: E402
import g5_runs as g5  # noqa: E402

G6 = W / 'g6'
MONTHS = ['2023-01', '2023-02', '2023-03']
VARIANTS = ['sed', 'woa']
G6_BUILDS = sc.PROJECT / 'BUILDS/CROCO_PARENT_D0/D0_NPZD_G6_MPI96_12X8'
WOA_IN = G6 / 'inputs_woa'
BIO = g4.BIO
NEG_TOL = g4.NEG_TOL
SCRIPT = Path(__file__).resolve()
PY = sc.PYTHON


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def g6_exe(variant_tag):
    """Newest passed G6 build of variant w15 or w15sed (checked against its G6_BUILD_OK)."""
    ok = sorted(d for d in G6_BUILDS.glob(f'*_{variant_tag}') if (d / 'G6_BUILD_OK').is_file())
    require(ok, f'no passed G6 build "{variant_tag}" in {G6_BUILDS}')
    b = ok[-1]
    tag = dict(x.split('=') for x in (b / 'G6_BUILD_OK').read_text().split())
    require(tag['variant'] == variant_tag and sc.sha(b / 'croco') == tag['sha256'], f'{b}: build marker does not match')
    return b / 'croco'


def exe(variant):
    return g6_exe('w15sed') if variant == 'sed' else g5.exe('w15')


def first_start(variant):
    if variant == 'sed':
        return g4.g3_start()
    require((WOA_IN / 'INPUTS_OK').is_file(), f'{WOA_IN} not finished')
    return WOA_IN / 'croco_rst_npzd_start_2023-01_woa.nc'


def bry(variant, month):
    if variant == 'sed':
        f = g4.bry_file(month)
        require((f.parent / 'INPUTS_OK').is_file(), f'G4 boundary {month} not ready')
        return f
    require((WOA_IN / 'INPUTS_OK').is_file(), f'{WOA_IN} not finished')
    return WOA_IN / f'croco_bry_npzd_{sc.key(month)}_woa.nc'


def node(variant, month):
    return G6 / 'months' / variant / month


def run_ok(variant, month):
    return (node(variant, month) / 'RUN_OK').is_file()


def control(month, run, initial):
    return g5.control(month, run, initial).replace('D0 NPZD G5 sinking test', 'D0 NPZD G6 test')


def g5w15_rst(month):
    rp = g5.node('w15', month) / 'report.json'
    require(rp.is_file() and g5.run_ok('w15', month), f'G5 w15 {month} has not passed')
    return Path(json.loads(rp.read_text())['run']) / 'croco_rst.nc'


# ------------------------------------------------------------------ run one month, then check it
def cmd_run(variant, month):
    require('SLURM_JOB_ID' in os.environ and os.environ.get('SLURM_NTASKS') == str(sc.RANKS), 'run inside a 96-rank job')
    import numpy as np
    from netCDF4 import Dataset
    import g3_inputs as gi
    require(sc.sha(sc.GRID) == sc.GRID_SHA and sc.sha(sc.TEMPLATE) == sc.TEMPLATE_SHA, 'grid or template changed')
    require(shutil.disk_usage(sc.PROJECT).free > 1024 * 2**30, 'less than 1 TiB free on the project file system')
    x = exe(variant)
    p = g4.phys_inputs(month)
    b = bry(variant, month)
    i = MONTHS.index(month)
    if i == 0:
        prev_rst = first_start(variant)
    else:
        require(run_ok(variant, MONTHS[i - 1]), f'{variant} {MONTHS[i - 1]} has not passed')
        prev_rst = Path(json.loads((node(variant, MONTHS[i - 1]) / 'report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(prev_rst, month)
    run = G6 / 'runs' / variant / month / os.environ['SLURM_JOB_ID']
    run.mkdir(parents=True, exist_ok=False)
    (run / 'CROCO_FILES').mkdir()
    (run / 'ERA5').mkdir()
    for f, path in zip(sc.FIELDS, p['era']):
        (run / 'ERA5' / f'{f}_{sc.key(month)}.nc').symlink_to(path)
    (run / 'CROCO_FILES/croco_grd.nc').symlink_to(sc.GRID)
    (run / 'CROCO_FILES/croco_bry.nc').symlink_to(b)
    (run / 'CROCO_FILES/croco_frc.nc').symlink_to(p['tide'])
    (run / 'croco.in').write_text(control(month, run, ['2', str(prev_rst)]))
    shutil.copy2(x, run / 'croco_model')
    (run / 'croco_model').chmod(0o555)
    cmd = ['srun', '--exact', '--mpi=pmi2', f'--ntasks={sc.RANKS}', f'--ntasks-per-node={sc.RANKS}',
           '--cpus-per-task=1', '--cpu-bind=cores', '--kill-on-bad-exit=1', './croco_model', 'croco.in']
    print(f'{variant} {month}: run {run}\n  exe {x}\n  start {prev_rst}\n  boundary {b}', flush=True)
    t = datetime.now()
    with (run / 'croco.out').open('w') as o, (run / 'croco.err').open('w') as e:
        status = subprocess.run(cmd, cwd=run, stdout=o, stderr=e).returncode
    sec = (datetime.now() - t).total_seconds()
    log = (run / 'croco.out').read_text(errors='replace') + (run / 'croco.err').read_text(errors='replace')
    fatal = re.findall(r'.*(?:blow[\s*_-]*up|segmentation fault|forrtl: severe|error termination|\bnan\b).*', log, re.I)
    start, end = sc.bounds(month)
    days = (end - start).days
    rep = {'variant': variant, 'month': month, 'run': str(run), 'exe': str(x), 'boundary': str(b),
           'start_from': str(prev_rst), 'exit': status, 'done': 'MAIN: DONE' in log, 'seconds': round(sec),
           'sec_per_day': round(sec / days, 1), 'fatal': [y.strip()[:160] for y in fatal[:5]]}
    print(f'{variant} {month}: exit {status}, MAIN: DONE {rep["done"]}, {sec / days:.0f} s per model day', flush=True)
    reasons = [] if status == 0 and rep['done'] and not fatal else ['model run failed']
    if not reasons:
        rst = run / 'croco_rst.nc'
        with Dataset(rst) as d:
            tt = sc.clock_seconds(d['scrum_time'])
        if abs(tt[-1] - sc.seconds(end)) > 0.51:
            reasons.append('restart does not end at the month end')
        diff = {}
        with Dataset(prev_rst) as a, Dataset(run / 'croco_his.nc') as bb:
            for n in sc.PROGNOSTIC + tuple(BIO):
                if n in a.variables and n in bb.variables:
                    wm = sc.field_mask(n)
                    u = np.ma.filled(np.ma.asarray(a[n][-1])[..., wm].astype('f4'), np.nan)
                    v = np.ma.filled(np.ma.asarray(bb[n][0])[..., wm].astype('f4'), np.nan)
                    diff[n] = float(np.nanmax(np.abs(u - v)))
        rep['continuity_maxabs'] = diff
        if any(v != 0.0 for v in diff.values()):
            reasons.append('restart discontinuity')
        try:
            with Dataset(sc.qc_run('base', month) / 'croco_rst.nc') as a, Dataset(rst) as bb:
                rep['physics_vs_base_maxabs'] = {n: float(np.nanmax(np.abs(
                    np.ma.filled(np.ma.asarray(a[n][-1])[..., sc.field_mask(n)].astype('f8'), np.nan)
                    - np.ma.filled(np.ma.asarray(bb[n][-1])[..., sc.field_mask(n)].astype('f8'), np.nan))))
                    for n in sc.PROGNOSTIC}
        except Exception as exc:
            rep['physics_vs_base_maxabs'] = f'not available: {type(exc).__name__}: {str(exc)[:120]}'
        with Dataset(gi.GRID) as g:
            h = np.asarray(g['h'][:], 'f8')
            mask = np.asarray(g['mask_rho'][:]) > 0.5
            area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
        rep['bio_start'] = g4.stats(prev_rst, -1, h, mask, area, gi)
        rep['bio_end'] = g4.stats(rst, -1, h, mask, area, gi)
        try:
            rep['g5w15_end'] = g4.stats(g5w15_rst(month), -1, h, mask, area, gi)
        except SystemExit as exc:
            rep['g5w15_end'] = f'not available: {exc}'
        for n in BIO:
            e = rep['bio_end'][n]
            if e['nonfinite']:
                reasons.append(f'{n} non-finite')
            if e['min'] < NEG_TOL:
                reasons.append(f'{n} min {e["min"]:.3g} below {NEG_TOL}')
        for f in ('croco_dia_avg.nc', 'croco_diabio_avg.nc'):
            if not (run / f).is_file():
                reasons.append(f'{f} not written')
        rep['sizes_MB'] = {f.name: round(f.stat().st_size / 2**20) for f in run.glob('croco_*.nc')}
    rep['reasons'] = reasons
    nd = node(variant, month)
    nd.mkdir(parents=True, exist_ok=True)
    sc.write_json(nd / 'report.json', rep)
    if not reasons:
        e, s = rep['bio_end'], rep['bio_start']
        print(f'{variant} {month}: physics vs base {rep["physics_vs_base_maxabs"]}')
        for n in BIO:
            line = (f'  {n:6s} mean {s[n]["mean"]:9.4f} -> {e[n]["mean"]:9.4f}  surface {e[n]["surface"]:9.4f}  '
                    f'300-1000m {e[n]["300-1000m"]:9.4f}  1000-9999m {e[n]["1000-9999m"]:9.4f}  min {e[n]["min"]:.3g}')
            if isinstance(rep['g5w15_end'], dict):
                r = rep['g5w15_end'][n]
                line += f'   | G5 w15: 300-1000m {r["300-1000m"]:9.4f}  1000-9999m {r["1000-9999m"]:9.4f}'
            print(line)
        print(f'  N inventory {s["N_inventory_mol"]:.4g} -> {e["N_inventory_mol"]:.4g} mol' +
              (f'   | G5 w15 {rep["g5w15_end"]["N_inventory_mol"]:.4g}' if isinstance(rep['g5w15_end'], dict) else ''))
        print(f'  output MB {rep["sizes_MB"]}')
        (nd / 'RUN_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G6_MONTH={"PASS" if not reasons else "FAIL"} {variant} {month} {"; ".join(reasons)}')
    require(not reasons, '; '.join(reasons))


# ------------------------------------------------------------------ submission and status
def slurm(variant, month):
    return g5.slurm(variant, month).replace('NPZD_G5_', 'NPZD_G6_').replace(
        '/g5_run_', '/g6_run_').replace(str(g5.SCRIPT), str(SCRIPT))


def jobs_file():
    return G6 / 'runs_jobs.json'


def cmd_submit(build=None, woa=None):
    G6.mkdir(exist_ok=True)
    require(g4.g3_start().is_file(), 'G3 start file missing')
    for m in MONTHS:
        g4.phys_inputs(m)
        g5w15_rst(m)
    print(f'woa: exe {g5.exe("w15")}')
    print(f'sed: exe {g6_exe("w15sed") if not build else f"G6 build array {build}, task 2 (checked when the run starts)"}')
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    states = sc.sacct(sorted(set(jobs.values())))
    live = [k for k, j in jobs.items() if states.get(j, ('',))[0] in ('PENDING', 'RUNNING')]
    require(not live, f'jobs still queued or running: {live}')
    first = {'sed': f'{build}_2' if build else None, 'woa': woa}
    for v in VARIANTS:
        last = first[v]
        for m in MONTHS:
            if run_ok(v, m):
                print(f'{v} {m}: already passed')
                continue
            f = G6 / f'g6_run_{v}_{m}.slurm'
            f.write_text(slurm(v, m))
            args = ['sbatch', '--parsable', '--kill-on-invalid-dep=yes']
            if last:
                args.append(f'--dependency=afterok:{last}')
            r = subprocess.run(args + [str(f)], capture_output=True, text=True)
            j = r.stdout.strip().split(';')[0]
            require(r.returncode == 0 and j.isdecimal(), f'sbatch refused {v} {m}: {r.stderr.strip()[:300]}')
            jobs[f'{v} {m}'] = j
            print(f'{v} {m}: run job {j}' + (f' after {last}' if last else ''), flush=True)
            last = j
    sc.write_json(jobs_file(), jobs)
    print('G6_RUNS_SUBMIT_DONE')


def cmd_status():
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    states = sc.sacct(sorted(set(jobs.values())))
    print(f'{"test":4} {"month":8} {"job":>9} {"state":10} {"elapsed":>9} {"s/day":>6} {"O2 300-1000":>11} '
          f'{"(G5 w15)":>9} {"O2 >1000":>9} {"(G5 w15)":>9} {"NO3 >1000":>9} {"(G5 w15)":>9} {"N inv":>10} '
          f'{"(G5 w15)":>10}  result')
    for v in VARIANTS:
        for m in MONTHS:
            j = jobs.get(f'{v} {m}', '')
            st, _, el = states.get(j, ('-', '', ''))
            line = f'{v:4} {m:8} {j:>9} {st:10} {el:>9}'
            rp = node(v, m) / 'report.json'
            if rp.is_file():
                r = json.loads(rp.read_text())
                e, g = r.get('bio_end'), r.get('g5w15_end')
                if e:
                    gg = g if isinstance(g, dict) else None

                    def ref(n, k):
                        return f'{gg[n][k]:9.3f}' if gg else f'{"-":>9}'
                    inv = f'{gg["N_inventory_mol"]:10.4g}' if gg else f'{"-":>10}'
                    line += (f' {r["sec_per_day"]:6.0f} {e["O2"]["300-1000m"]:11.3f} {ref("O2", "300-1000m")} '
                             f'{e["O2"]["1000-9999m"]:9.3f} {ref("O2", "1000-9999m")} '
                             f'{e["NO3"]["1000-9999m"]:9.3f} {ref("NO3", "1000-9999m")} '
                             f'{e["N_inventory_mol"]:10.4g} {inv}')
                line += '  ' + ('PASS' if run_ok(v, m) else 'FAIL: ' + '; '.join(r.get('reasons', []))[:70])
            print(line)
    print('G6_RUNS_STATUS_DONE')


def main():
    a = sys.argv[1:]
    require(a and a[0] in ('submit', 'status', 'run'), 'usage: submit [BUILD WOA] | status | run VARIANT YYYY-MM')
    if a[0] == 'submit':
        require(len(a) in (1, 3) and all(x.isdecimal() for x in a[1:]), 'submit [G6_BUILD_ARRAY_JOB WOA_INPUTS_JOB]')
        cmd_submit(*(a[1:] if len(a) == 3 else (None, None)))
    elif a[0] == 'status':
        cmd_status()
    else:
        require(len(a) == 3 and a[1] in VARIANTS and a[2] in MONTHS, 'give a test (sed woa) and a month')
        cmd_run(a[1], a[2])


if __name__ == '__main__':
    main()
