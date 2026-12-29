#!/usr/bin/env python3
"""D0 NPZD round G7: 2023-01 to 2024-12, restarted from the end of the G6 bio spin-up (2018-2022).

Why this run exists
-------------------
G4 ran 2023 from a Copernicus cold start, so its deep O2 was still adjusting. The G6 spin-up has now
settled (300-1000 m O2 flat at ~44 umol/kg since 2019, >1000 m flat at ~40 since mid-2021), so G7 continues
that spun-up state through both CRG cruise years (CRG2023: 19-27 May 2023; CRG2024: 28 Apr - 3 May 2024).
G7 is then compared again with the CRG CTD oxygen and fluorescence on the cruise days.

What is reused and what is new
------------------------------
Everything that worked in G6 is reused unchanged by importing g6_spin.py and pointing its module-level
paths at a new G7 folder (g6/../g7): the same executable (G6 build "w15": wDet 15 m/d, G3k positivity
fixes, no diagnostics), the same physics inputs (base five-year chain, D0_SPINUP5YR_2016_R1/inputs.json),
the same bio boundary method (Copernicus GLOBAL_MULTIYEAR_BGC_001_029 via g3_inputs.py), the same month
run, checks and report (physics must stay bit-identical to the base chain, restart continuity exact,
bio minimum >= NEG_TOL), and the same `status` / `accept` commands.

New in G7:
  * start = a copy of the spin-up's 2022-12 restart, made by a Slurm job that only runs if the spin-up's
    last month job succeeds (sbatch --dependency=afterok:<job> --kill-on-invalid-dep=yes). If 2022-12
    fails, the start job and every G7 month are cancelled by Slurm, and nothing runs from a bad state.
  * output: one monthly-mean average record per month (as G6), EXCEPT the three cruise months
    (2023-05, 2024-04, 2024-05), which keep DAILY averages, because the CRG comparison needs the model on
    the cast days. History keeps only its first and last record. Expected size: ~3.5 GB for an ordinary
    month, ~15 GB for a cruise month, ~120 GB in total.
  * Copernicus download for 2023-2024. If the multi-year ("my") product does not yet reach mid-January
    2025 (needed so that every December 2024 model time has source records on both sides), the download
    adds a short tail from the interim ("myint") product of the same Copernicus product, which has the
    same depth levels; the yearly files are used first and the tail only for times they do not cover.

Commands
--------
  python -B g7_run.py submit SPIN_LAST_JOB   (login node) submit what is not done yet. SPIN_LAST_JOB is the
                                             G6 spin-up 2022-12 job (57819136); the G7 start waits for it.
                                             Safe to rerun: finished inputs and months are skipped.
  python -B g7_run.py status                 (login node) one line per month, as g6_spin.py status
  python -B g7_run.py accept YYYY-MM         (login node) as G6: re-judge a month that failed only on a bio min
  python -B g7_run.py download | start | inputs YYYY-MM | run YYYY-MM      (Slurm only)
"""
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
sys.path.insert(0, str(W))
import g6_spin as gs  # noqa: E402  (also imports spinup_chain as gs.sc and g4_chain as gs.g4)

sc = gs.sc
g4 = gs.g4
require = gs.require

# ------------------------------------------------------------------ G7 configuration
SPIN_G6 = gs.SPIN                                   # g6/spin: where the spin-up months live (read only)
SPIN_LAST = '2022-12'                               # spin-up month whose restart starts G7
G7 = W / 'g7'
YEARS = [2023, 2024]
MONTHS = [f'{y}-{m:02d}' for y in YEARS for m in range(1, 13)]
DAILY_AVG = {'2023-05', '2024-04', '2024-05'}       # CRG cruise months: keep daily averages
SOURCES = gs.ROOT / 'DATA/CROCO_PARENT_D0_FORCING/BGC_SOURCES_G7_2023_2024_R1'
SCRIPT = Path(__file__).resolve()

# Point g6_spin's module globals at G7. Its functions look these names up at call time, so cmd_inputs,
# cmd_run, cmd_accept, cmd_status, node(), bry_file(), run_ok() and jobs_file() all work on G7 folders.
gs.SPIN = G7
gs.YEARS = YEARS
gs.MONTHS = MONTHS
gs.START_MONTH = MONTHS[0]
gs.SOURCES = SOURCES
gs.SCRIPT = SCRIPT


def start_file():
    return G7 / 'inputs' / 'start' / f'croco_rst_npzd_start_{MONTHS[0]}.nc'


gs.start_file = start_file      # cmd_run uses this for the first month


# ------------------------------------------------------------------ output control
def control(month, run, initial):
    """G4's croco.in (ERA5, tides, boundary, daily history and daily averages), then:
    history -> one interval per month (records at the month start and end only);
    averages -> one monthly mean, except the cruise months, which keep the daily averages."""
    text = g4.control(month, run, initial).replace('D0 NPZD G4 pilot', 'D0 NPZD G7 2023-2024')
    start, end = sc.bounds(month)
    steps = int((end - start).total_seconds() / sc.DT)
    m = gs.first_line(text, 'history')
    tok = m.group(1).split()
    require(len(tok) >= 3 and tok[1] == str(86400 // sc.DT), f'history line not daily after G4 edit: {tok}')
    tok[1] = str(steps)
    text = text[:m.start(1)] + '    ' + ' '.join(tok) + text[m.end(1):]
    m = gs.first_line(text, 'averages')
    tok = m.group(1).split()
    # CROCO 2.x averages line "ntsavg navg nrpfavg" (template "0 1440 0"); navg is the number before last.
    require(len(tok) in (3, 4) and tok[-2] == str(86400 // sc.DT), f'averages line not daily: {tok}')
    if month in DAILY_AVG:
        print(f'{month}: cruise month, daily averages kept ("{" ".join(tok)}")')
    else:
        tok[-2] = str(steps)
        text = text[:m.start(1)] + '    ' + ' '.join(tok) + text[m.end(1):]
        print(f'{month}: averages over {steps} steps (one monthly mean)')
    return text


gs.control = control            # cmd_run calls control() by name


# ------------------------------------------------------------------ Copernicus 2023-2024 (+ interim tail)
def _subset(out, tag, ds, vs, t0, t1, box):
    """One copernicusmarine subset call; returns the output file or None if the request was refused."""
    f = out / f'{tag}.nc'
    cmd = [str(gs.CM), 'subset', '--dataset-id', ds]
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
    return f if (r.returncode == 0 and f.is_file()) else None


def _last_time(f):
    """Last record time of a downloaded file, as a datetime (CF units read by netCDF4.num2date)."""
    from netCDF4 import Dataset, num2date
    with Dataset(f) as d:
        t = d['time']
        last = num2date(t[-1], t.units, getattr(t, 'calendar', 'standard'))
        first = num2date(t[0], t.units, getattr(t, 'calendar', 'standard'))
        print(f'{f.name}: {len(t)} records, {first} .. {last}, {f.stat().st_size / 2**20:.0f} MB', flush=True)
        return datetime(last.year, last.month, last.day, last.hour)


def cmd_download():
    """Daily chl/no3/o2 and monthly chl/no3/o2/phyc per year, overlapping neighbours by about a month (as
    G6). For 2024 the 'my' request runs to mid-January 2025; if Copernicus refuses that (product end), it
    is retried ending 31 Dec 2024 and an interim ('myint') tail is added so December 2024 is still covered."""
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm')
    import hashlib
    from netCDF4 import Dataset
    import g3_inputs as gi
    out = SOURCES / os.environ['SLURM_JOB_ID'] / 'cmems'
    out.mkdir(parents=True)
    with Dataset(gi.GRID) as g:
        lon, lat = g['lon_rho'][:], g['lat_rho'][:]
    box = (float(lon.min()) - 0.4, float(lon.max()) + 0.4, float(lat.min()) - 0.4, float(lat.max()) + 0.4)
    need_tail = False
    for y in YEARS:
        for kind, ds, vs, t0, t1, t1_short, need in (
                ('daily', 'cmems_mod_glo_bgc_my_0.25deg_P1D-m', ['chl', 'no3', 'o2'],
                 f'{y - 1}-12-15', f'{y + 1}-01-15', f'{y}-12-31', datetime(y + 1, 1, 2)),
                ('monthly', 'cmems_mod_glo_bgc_my_0.25deg_P1M-m', ['chl', 'no3', 'o2', 'phyc'],
                 f'{y - 1}-11-01', f'{y + 1}-02-01', f'{y}-12-01', datetime(y + 1, 1, 1))):
            tag = f'my_{kind}_{y}'
            f = _subset(out, tag, ds, vs, t0, t1, box)
            if f is None and y == YEARS[-1]:
                print(f'{tag}: request to {t1} refused; retrying to {t1_short}', flush=True)
                f = _subset(out, tag, ds, vs, t0, t1_short, box)
            require(f is not None, f'CMEMS subset failed for {tag}')
            if _last_time(f) < need:
                require(y == YEARS[-1], f'{tag} ends before {need:%F}; only the last year may need a tail')
                need_tail = True
    if need_tail:
        print('the multi-year product ends before mid-January 2025: adding the interim (myint) tail', flush=True)
        for kind, ds, vs, t0, t1 in (
                ('daily', 'cmems_mod_glo_bgc_myint_0.25deg_P1D-m', ['chl', 'no3', 'o2'], '2024-11-15', '2025-01-15'),
                ('monthly', 'cmems_mod_glo_bgc_myint_0.25deg_P1M-m', ['chl', 'no3', 'o2', 'phyc'],
                 '2024-10-01', '2025-02-01')):
            f = _subset(out, f'tail_{kind}', ds, vs, t0, t1, box)
            require(f is not None, f'interim tail download failed ({ds})')
            _last_time(f)
    sums = [f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}' for f in sorted(out.glob('*.nc'))]
    (out.parent / 'SHA256SUMS').write_text('\n'.join(sums) + '\n')
    (out.parent / 'DOWNLOAD_OK').write_text(f'{datetime.utcnow():%FT%TZ} tail={need_tail}\n')
    print(f'G7_DOWNLOAD_OK {out.parent}')


def sources():
    """As g6_spin.sources, plus the optional interim tail. Files are sorted so the yearly 'my' files come
    first; MultiSource takes each time from the first file whose records bracket it."""
    d = gs.source_dir() / 'cmems'
    daily = sorted(d.glob('my_daily_*.nc')) + sorted(d.glob('tail_daily.nc'))
    monthly = sorted(d.glob('my_monthly_*.nc')) + sorted(d.glob('tail_monthly.nc'))
    require(len(sorted(d.glob('my_daily_*.nc'))) == len(YEARS), f'expected {len(YEARS)} yearly files in {d}')
    return {'no3': gs.MultiSource(daily, 'no3', False), 'o2': gs.MultiSource(daily, 'o2', False),
            'chl': gs.MultiSource(daily, 'chl', False), 'phyc': gs.MultiSource(monthly, 'phyc', True)}


gs.sources = sources            # cmd_inputs calls sources() by name


# ------------------------------------------------------------------ start: copy of the spin-up's last restart
def cmd_start():
    """Copy the restart of spin-up month 2022-12 (after it has passed) as G7's start file. A copy, not a
    link, so that G7 does not depend on the spin-up run folder staying in place."""
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm')
    out = start_file()
    if (out.parent / 'INPUTS_OK').is_file():
        print(f'start file already done: {out}')
        return
    nd = SPIN_G6 / 'months' / SPIN_LAST
    require((nd / 'RUN_OK').is_file(), f'spin-up {SPIN_LAST} has not passed ({nd})')
    src = Path(json.loads((nd / 'report.json').read_text())['run']) / 'croco_rst.nc'
    sc.restart_check(src, MONTHS[0])            # last record must be 2023-01-01 00:00
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix('.nc.tmp')
    shutil.copyfile(src, tmp)
    require(sc.sha(tmp) == sc.sha(src), 'copy differs from the source restart')
    tmp.replace(out)
    sc.write_json(out.parent / 'report.json', {'restart_source': str(src), 'sha256': sc.sha(out)})
    (out.parent / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G7_START_OK {out} (from {src})')


# ------------------------------------------------------------------ Slurm scripts and submission
def slurm(kind, month=None):
    """Same resources as G6; job names NPZD_G7_*."""
    log = W / 'logs'
    if kind in ('download', 'start'):
        return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G7_{kind.upper()}
{gs.HEAD}#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output={log}/g7_{kind}_%j.out
{gs.ENV}"{gs.PY}" -B {SCRIPT} {kind}
'''
    if kind == 'inputs':
        return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G7_INPUTS
{gs.HEAD}#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output={log}/g7_inputs_%A_%a.out
{gs.ENV}MONTHS=({' '.join(MONTHS)})
M=${{MONTHS[$((SLURM_ARRAY_TASK_ID - 1))]}}
"{gs.PY}" -B {SCRIPT} inputs $M
'''
    return f'''#!/bin/bash
#SBATCH --job-name=NPZD_G7_{month.replace('-', '')}
{gs.HEAD}#SBATCH --ntasks={sc.RANKS}
#SBATCH --cpus-per-task=1
#SBATCH --constraint=cpu_amd_epyc_9655
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output={log}/g7_run_{month}_%j.out
{gs.ENV}"{gs.PY}" -B {SCRIPT} run {month}
'''


def cmd_submit(spin_job):
    """Order: download (now) -> boundary array (after download); start (after the spin-up's last month
    succeeds) -> 2023-01 (after start and its boundary file) -> ... -> 2024-12, each after the previous."""
    G7.mkdir(parents=True, exist_ok=True)
    (W / 'logs').mkdir(exist_ok=True)
    for m in MONTHS:
        g4.phys_inputs(m)                       # base chain physics inputs exist for every G7 month
    print(f'exe: {gs.spin_exe()}')
    for m in (MONTHS[0], '2023-05'):            # template edits work (text only, nothing written)
        control(m, G7 / 'dry_run_check', ['2', str(start_file())])
    jobs = json.loads(gs.jobs_file().read_text()) if gs.jobs_file().is_file() else {}
    states = sc.sacct(sorted({j.split('_')[0] for j in jobs.values()}))
    live = [k for k, j in jobs.items() if any(s[0] in ('PENDING', 'RUNNING') for jid, s in states.items()
                                               if jid == j or jid.startswith(j + '_'))]
    require(not live, f'G7 jobs still queued or running: {live}; use status, or cancel them first')
    spin_done = (SPIN_G6 / 'months' / SPIN_LAST / 'RUN_OK').is_file()
    if not spin_done:
        # sbatch itself refuses an unknown or already-failed dependency, so this is only information.
        st = sc.sacct([spin_job]).get(spin_job, ('-',))[0]
        require(st not in ('FAILED', 'CANCELLED', 'TIMEOUT', 'OUT_OF_MEMORY', 'NODE_FAIL'),
                f'spin-up job {spin_job} is {st}; {SPIN_LAST} has not passed')
        print(f'spin-up {SPIN_LAST} job {spin_job}: {st}; the G7 start waits for it to succeed')
    dl = None
    if not any((d / 'DOWNLOAD_OK').is_file() for d in SOURCES.glob('*')):
        f = G7 / 'g7_download.slurm'
        f.write_text(slurm('download'))
        dl = jobs['download'] = gs.sbatch(f)
        print(f'download job {dl}')
    st = None
    if not (start_file().parent / 'INPUTS_OK').is_file():
        f = G7 / 'g7_start.slurm'
        f.write_text(slurm('start'))
        st = jobs['start'] = gs.sbatch(f, [None if spin_done else spin_job])
        print(f'start-file job {st}' + ('' if spin_done else f' after {spin_job} succeeds'))
    todo = [m for m in MONTHS if not (gs.bry_file(m).parent / 'INPUTS_OK').is_file()]
    arr = None
    if todo:
        f = G7 / 'g7_inputs.slurm'
        f.write_text(slurm('inputs'))
        arr = jobs['inputs'] = gs.sbatch(f, [dl], array=','.join(str(MONTHS.index(m) + 1) for m in todo) + '%12')
        print(f'boundary inputs array job {arr} ({len(todo)} months, at most 12 at a time)')
    last = None
    for m in MONTHS:
        if gs.run_ok(m):
            print(f'{m}: already passed')
            continue
        dep = [last] + ([st] if last is None else [])
        if arr and m in todo:
            dep.append(f'{arr}_{MONTHS.index(m) + 1}')
        f = G7 / f'g7_run_{m}.slurm'
        f.write_text(slurm('run', m))
        last = jobs[m] = gs.sbatch(f, dep)
        print(f'{m}: run job {last}' + (f' after {",".join(d for d in dep if d)}' if any(dep) else ''), flush=True)
    sc.write_json(gs.jobs_file(), jobs)
    print('G7_SUBMIT_DONE')


def main():
    a = sys.argv[1:]
    cmds = ('submit', 'status', 'accept', 'download', 'start', 'inputs', 'run')
    require(a and a[0] in cmds, 'usage: ' + ' | '.join(cmds))
    if a[0] == 'submit':
        require(len(a) == 2 and a[1].isdecimal(), 'submit SPIN_LAST_JOB (the G6 spin-up 2022-12 job id)')
        cmd_submit(a[1])
    elif a[0] == 'status':
        gs.cmd_status()
    elif a[0] == 'download':
        cmd_download()
    elif a[0] == 'start':
        cmd_start()
    else:
        require(len(a) == 2 and a[1] in MONTHS, f'give a month {MONTHS[0]} .. {MONTHS[-1]}')
        {'inputs': gs.cmd_inputs, 'run': gs.cmd_run, 'accept': gs.cmd_accept}[a[0]](a[1])


if __name__ == '__main__':
    main()
