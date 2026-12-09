#!/usr/bin/env python3
"""D0 NPZD round G5: detritus sinking test, January-March 2023, three sinking speeds, with budget diagnostics.

Three chains of three months each, all from the G3 start file (as G4 January), on the G5 builds:
  w5    wDet  5 m/d  (G4's value; its bio must match G4 exactly, which shows the diagnostics change nothing)
  w15   wDet 15 m/d
  w30   wDet 30 m/d
Physics inputs and bio boundary files are G4's (g4/inputs/<month>/). Output per run: daily history and averages
as G4, plus ONE monthly-mean record of the tracer budget terms (DIAGNOSTICS_TS: croco_dia_avg.nc, advection,
mixing, forcing and rate of every tracer) and of the NPZD flux terms (DIAGNOSTICS_BIO: croco_diabio_avg.nc,
uptake, grazing, mortality, remineralisation, O2 production / consumption, sinking, air-sea O2 flux).

  python -B g5_runs.py submit [BUILDJOB]     (login node) submit the 9 runs (3 chains of 3 months); with the
                                             G5 build array job id, the first months wait for that build
  python -B g5_runs.py status                (login node) one line per chain and month
  python -B g5_runs.py run VARIANT YYYY-MM   (Slurm only)

Checks per month: run completed, restart at the month end, restart continuity (physics + bio), bio finite and
not below NEG_TOL. Physics against the base chain and (w5 only) bio against G4 are reported, not judged here.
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

G5 = W / 'g5'
MONTHS = ['2023-01', '2023-02', '2023-03']
VARIANTS = {'w5': 5, 'w15': 15, 'w30': 30}
BUILDS = sc.PROJECT / 'BUILDS/CROCO_PARENT_D0/D0_NPZD_G5_MPI96_12X8'
BIO = g4.BIO
NEG_TOL = g4.NEG_TOL
SCRIPT = Path(__file__).resolve()
PY = sc.PYTHON


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def exe(variant):
    w = VARIANTS[variant]
    ok = sorted(d for d in BUILDS.glob(f'*_wdet{w}') if (d / 'G5_BUILD_OK').is_file())
    require(ok, f'no passed G5 build for wDet {w} in {BUILDS}')
    b = ok[-1]
    tag = dict(x.split('=') for x in (b / 'G5_BUILD_OK').read_text().split())
    require(tag['wdet'] == str(w) and sc.sha(b / 'croco') == tag['sha256'], f'{b}: build marker does not match')
    return b / 'croco'


def node(variant, month):
    return G5 / 'months' / variant / month


def run_ok(variant, month):
    return (node(variant, month) / 'RUN_OK').is_file()


# ------------------------------------------------------------------ croco.in
def set_block(text, name, values, header):
    """Replace the value lines of block `name` (as many lines as `values`); add the block if the template has none."""
    pat = r'(?m)^(' + re.escape(name) + r':[^\n]*\n)' + r'[^\n]*\n' * len(values)
    out, n = re.subn(pat, lambda m: m.group(1) + ''.join('    ' + v + '\n' for v in values), text)
    require(n <= 1, f'{n} "{name}:" blocks in the template')
    if n == 0:
        out = text.rstrip('\n') + f'\n\n{name}: {header}\n' + ''.join('    ' + v + '\n' for v in values)
        print(f'croco.in: added block "{name}"')
    return out


def control(month, run, initial):
    text = g4.control(month, run, initial).replace('D0 NPZD G4 pilot', 'D0 NPZD G5 sinking test')
    start, end = sc.bounds(month)
    steps = int((end - start).total_seconds() / sc.DT)
    blocks = [
        ('diagnostics', ['F 1440 0', 'croco_dia.nc'], 'ldefdia nwrtdia nrpfdia /filename'),
        ('diag_avg', [f'T 1 {steps} 0', 'croco_dia_avg.nc'], 'ldefdia_avg ntsdia_avg nwrtdia_avg nprfdia_avg /filename'),
        ('diag3D_history_fields', ['50*F'], 'diag_tracers3D(1:NT)'),
        ('diag2D_history_fields', ['50*F'], 'diag_tracers2D(1:NT)'),
        ('diag3D_average_fields', ['50*T'], 'diag_tracers3D_avg(1:NT)'),
        ('diag2D_average_fields', ['50*T'], 'diag_tracers2D_avg(1:NT)'),
        ('diagnostics_bio', ['F 1440 0', 'croco_diabio.nc'], 'ldefdiabio nwrtdiabio nrpfdiabio /filename'),
        ('diagbio_avg', [f'T 1 {steps} 0', 'croco_diabio_avg.nc'],
         'ldefdiabio_avg ntsdiabio_avg nwrtdiabio_avg nprfdiabio_avg /filename'),
        ('diagbioFlux_history_fields', ['100*F'], 'wrtdiabioFlux'),
        ('diagbioVSink_history_fields', ['100*F'], 'wrtdiabioVSink'),
        ('diagbioGasExc_history_fields', ['100*F'], 'wrtdiabioGasExc'),
        ('diagbioFlux_average_fields', ['100*T'], 'wrtdiabioFlux_avg'),
        ('diagbioVSink_average_fields', ['100*T'], 'wrtdiabioVSink_avg'),
        ('diagbioGasExc_average_fields', ['100*T'], 'wrtdiabioGasExc_avg')]
    for name, values, header in blocks:
        text = set_block(text, name, values, header)
    return text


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
    bry = g4.bry_file(month)
    require((bry.parent / 'INPUTS_OK').is_file(), f'G4 boundary for {month} not ready')
    i = MONTHS.index(month)
    if i == 0:
        prev_rst = g4.g3_start()
    else:
        require(run_ok(variant, MONTHS[i - 1]), f'{variant} {MONTHS[i - 1]} has not passed')
        prev_rst = Path(json.loads((node(variant, MONTHS[i - 1]) / 'report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(prev_rst, month)
    run = G5 / 'runs' / variant / month / os.environ['SLURM_JOB_ID']
    run.mkdir(parents=True, exist_ok=False)
    (run / 'CROCO_FILES').mkdir()
    (run / 'ERA5').mkdir()
    for f, path in zip(sc.FIELDS, p['era']):
        (run / 'ERA5' / f'{f}_{sc.key(month)}.nc').symlink_to(path)
    (run / 'CROCO_FILES/croco_grd.nc').symlink_to(sc.GRID)
    (run / 'CROCO_FILES/croco_bry.nc').symlink_to(bry)
    (run / 'CROCO_FILES/croco_frc.nc').symlink_to(p['tide'])
    (run / 'croco.in').write_text(control(month, run, ['2', str(prev_rst)]))
    shutil.copy2(x, run / 'croco_model')
    (run / 'croco_model').chmod(0o555)
    cmd = ['srun', '--exact', '--mpi=pmi2', f'--ntasks={sc.RANKS}', f'--ntasks-per-node={sc.RANKS}',
           '--cpus-per-task=1', '--cpu-bind=cores', '--kill-on-bad-exit=1', './croco_model', 'croco.in']
    print(f'{variant} {month}: run {run}\n  exe {x}\n  start {prev_rst}', flush=True)
    t = datetime.now()
    with (run / 'croco.out').open('w') as o, (run / 'croco.err').open('w') as e:
        status = subprocess.run(cmd, cwd=run, stdout=o, stderr=e).returncode
    sec = (datetime.now() - t).total_seconds()
    log = (run / 'croco.out').read_text(errors='replace') + (run / 'croco.err').read_text(errors='replace')
    fatal = re.findall(r'.*(?:blow[\s*_-]*up|segmentation fault|forrtl: severe|error termination|\bnan\b).*', log, re.I)
    start, end = sc.bounds(month)
    days = (end - start).days
    rep = {'variant': variant, 'wdet': VARIANTS[variant], 'month': month, 'run': str(run), 'exe': str(x),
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
        with Dataset(prev_rst) as a, Dataset(run / 'croco_his.nc') as b:
            for n in sc.PROGNOSTIC + tuple(BIO):
                if n in a.variables and n in b.variables:
                    wm = sc.field_mask(n)
                    u = np.ma.filled(np.ma.asarray(a[n][-1])[..., wm].astype('f4'), np.nan)
                    v = np.ma.filled(np.ma.asarray(b[n][0])[..., wm].astype('f4'), np.nan)
                    diff[n] = float(np.nanmax(np.abs(u - v)))
        rep['continuity_maxabs'] = diff
        if any(v != 0.0 for v in diff.values()):
            reasons.append('restart discontinuity')
        others = {'physics_vs_base_maxabs': (sc.qc_run('base', month) / 'croco_rst.nc', sc.PROGNOSTIC)}
        if variant == 'w5' and g4.run_ok(month):
            g4run = Path(json.loads((g4.G4 / 'months' / month / 'report.json').read_text())['run'])
            others['bio_vs_g4_maxabs'] = (g4run / 'croco_rst.nc', tuple(BIO))
        for key, (ref, names) in others.items():
            try:
                with Dataset(ref) as a, Dataset(rst) as b:
                    rep[key] = {n: float(np.nanmax(np.abs(
                        np.ma.filled(np.ma.asarray(a[n][-1])[..., sc.field_mask(n)].astype('f8'), np.nan)
                        - np.ma.filled(np.ma.asarray(b[n][-1])[..., sc.field_mask(n)].astype('f8'), np.nan))))
                        for n in names}
            except Exception as exc:
                rep[key] = f'not available: {type(exc).__name__}: {str(exc)[:120]}'
        with Dataset(gi.GRID) as g:
            h = np.asarray(g['h'][:], 'f8')
            mask = np.asarray(g['mask_rho'][:]) > 0.5
            area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
        rep['bio_start'] = g4.stats(prev_rst, -1, h, mask, area, gi)
        rep['bio_end'] = g4.stats(rst, -1, h, mask, area, gi)
        for n in BIO:
            e = rep['bio_end'][n]
            if e['nonfinite']:
                reasons.append(f'{n} non-finite')
            if e['min'] < NEG_TOL:
                reasons.append(f'{n} min {e["min"]:.3g} below {NEG_TOL}')
        for f in ('croco_dia_avg.nc', 'croco_diabio_avg.nc'):
            if not (run / f).is_file():
                reasons.append(f'{f} not written')
            else:
                with Dataset(run / f) as d:
                    rep[f'{f}_variables'] = sorted(d.variables)[:200]
        rep['sizes_MB'] = {f.name: round(f.stat().st_size / 2**20) for f in run.glob('croco_*.nc')}
    rep['reasons'] = reasons
    nd = node(variant, month)
    nd.mkdir(parents=True, exist_ok=True)
    sc.write_json(nd / 'report.json', rep)
    if not reasons:
        e, s = rep['bio_end'], rep['bio_start']
        print(f'{variant} {month}: physics vs base {rep["physics_vs_base_maxabs"]}')
        if 'bio_vs_g4_maxabs' in rep:
            print(f'{variant} {month}: bio vs G4 (must be 0) {rep["bio_vs_g4_maxabs"]}')
        for n in BIO:
            print(f'  {n:6s} mean {s[n]["mean"]:9.4f} -> {e[n]["mean"]:9.4f}  surface {e[n]["surface"]:9.4f}  '
                  f'300-1000m {e[n]["300-1000m"]:9.4f}  min {e[n]["min"]:.3g}')
        print(f'  N inventory {s["N_inventory_mol"]:.4g} -> {e["N_inventory_mol"]:.4g} mol')
        print(f'  output MB {rep["sizes_MB"]}')
        (nd / 'RUN_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G5_MONTH={"PASS" if not reasons else "FAIL"} {variant} {month} {"; ".join(reasons)}')
    require(not reasons, '; '.join(reasons))


# ------------------------------------------------------------------ submission and status
def slurm(variant, month):
    log = W / 'logs'
    return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G5_{variant}_{month.replace('-', '')}
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks={sc.RANKS}
#SBATCH --cpus-per-task=1
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --mem=160G
#SBATCH --time=07:00:00
#SBATCH --export=NONE
#SBATCH --output={log}/g5_run_{variant}_{month}_%j.out
set -euo pipefail
umask 007
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export SLURM_EXPORT_ENV=ALL
module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
ulimit -s unlimited
cd {W}
"{PY}" -B {SCRIPT} run {variant} {month}
'''


def jobs_file():
    return G5 / 'jobs.json'


def cmd_submit(after=None):
    G5.mkdir(exist_ok=True)
    require(g4.g3_start().is_file(), 'G3 start file missing')
    for m in MONTHS:
        require((g4.bry_file(m).parent / 'INPUTS_OK').is_file(), f'G4 boundary {m} missing')
        g4.phys_inputs(m)
    for v in VARIANTS:
        print(f'{v}: {exe(v) if not after else f"build array {after} (checked when each run starts)"}')
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    states = sc.sacct(sorted(set(jobs.values())))
    live = [k for k, j in jobs.items() if states.get(j, ('',))[0] in ('PENDING', 'RUNNING')]
    require(not live, f'jobs still queued or running: {live}')
    for v in VARIANTS:
        last = f'{after}_{list(VARIANTS).index(v) + 1}' if after else None
        for m in MONTHS:
            if run_ok(v, m):
                print(f'{v} {m}: already passed')
                continue
            f = G5 / f'g5_run_{v}_{m}.slurm'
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
    print('G5_SUBMIT_DONE')


def cmd_status():
    jobs = json.loads(jobs_file().read_text()) if jobs_file().is_file() else {}
    states = sc.sacct(sorted(set(jobs.values())))
    print(f'{"chain":5} {"month":8} {"job":>9} {"state":10} {"elapsed":>9} {"s/day":>6} {"NO3 mean":>9} '
          f'{"O2 300-1000":>11} {"DET 50-150":>10} {"N inv (mol)":>12} {"NO3 min":>9}  result')
    for v in VARIANTS:
        for m in MONTHS:
            j = jobs.get(f'{v} {m}', '')
            st, _, el = states.get(j, ('-', '', ''))
            line = f'{v:5} {m:8} {j:>9} {st:10} {el:>9}'
            rp = node(v, m) / 'report.json'
            if rp.is_file():
                r = json.loads(rp.read_text())
                e = r.get('bio_end')
                if e:
                    line += (f' {r["sec_per_day"]:6.0f} {e["NO3"]["mean"]:9.4f} {e["O2"]["300-1000m"]:11.3f} '
                             f'{e["DET"].get("50-150m", float("nan")):10.4f} {e["N_inventory_mol"]:12.5g} '
                             f'{e["NO3"]["min"]:9.2g}')
                line += '  ' + ('PASS' if run_ok(v, m) else 'FAIL: ' + '; '.join(r.get('reasons', []))[:70])
            print(line)
    print('G5_STATUS_DONE')


def main():
    a = sys.argv[1:]
    require(a and a[0] in ('submit', 'status', 'run'), 'usage: submit | status | run VARIANT YYYY-MM')
    if a[0] == 'submit':
        require(len(a) == 1 or a[1].isdecimal(), 'submit [BUILD_ARRAY_JOB_ID]')
        cmd_submit(a[1] if len(a) > 1 else None)
    elif a[0] == 'status':
        cmd_status()
    else:
        require(len(a) == 3 and a[1] in VARIANTS and a[2] in MONTHS, 'give a variant (w5 w15 w30) and a month')
        cmd_run(a[1], a[2])


if __name__ == '__main__':
    main()
