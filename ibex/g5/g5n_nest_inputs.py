#!/usr/bin/env python3
"""D0 NPZD round G5n: D0 bio start and boundary files for the 3-day online-nested NPZD test (July 2024).

The online nest (WORK/ONLINE_NEST_R1) starts on 2024-07-01 00:00 from the restart that the finished nb32 D0 run
WORK/D0_NB32_2023_R1/runs/2024-07/<run>/ reads. This writes, in WORK/D0_NPZD_R1/inputs_nest_2024-07/:

  croco_rst_npzd_start_2024-07.nc   ONE record: the nb32 initial record, physics copied bit for bit (same
                                    variables, dtypes, attributes), plus NO3 CHLA PHYTO ZOO DET O2 on the
                                    temp dimensions. Read it with initial record 1.
  croco_bry_npzd_Y2024M07.nc        the nb32 run's July boundary file, unchanged, plus the bio boundary
                                    variables and bio time names that CROCO's get_bry_bio.F reads (as G4).

Bio values: as G3/G4 (g3_inputs.py, unchanged): Copernicus GLOBAL_MULTIYEAR_BGC_001_029 daily chl/no3/o2 and
monthly phyc, nearest-wet fill, bilinear, linear in z. The 2023 download does not cover July 2024, so this job
downloads the July 2024 window first, into its own folder (DATA/.../BGC_SOURCES_NEST2024_R1/<job>), so that
the 2023 source folder G4 uses is not touched.

The two files are written under temporary names and renamed only after every check passes, so a script that
waits for them by name never sees a partial file. INPUTS_OK and report.json are written last.

  python -B g5n_nest_inputs.py        (inside Slurm; g5n_run.sh submits it)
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
import numpy as np  # noqa: E402
from netCDF4 import Dataset  # noqa: E402
import spinup_chain as sc  # noqa: E402
import g3_inputs as gi  # noqa: E402

ROOT = Path('/ibex/project/c2383/CROCO_SETUP')
NB32 = ROOT / 'WORK/D0_NB32_2023_R1/runs/2024-07'
NEST_CROCO_IN = ROOT / 'WORK/ONLINE_NEST_R1/n8_nudge/cfg/nudge/croco.in'   # the D0 croco.in of nest run N8
OUT = W / 'inputs_nest_2024-07'
DL = ROOT / 'DATA/CROCO_PARENT_D0_FORCING/BGC_SOURCES_NEST2024_R1' / os.environ.get('SLURM_JOB_ID', 'manual')
CM = ROOT / 'ENVS/croco_pyenv/bin/copernicusmarine'
START = datetime(2024, 7, 1)
RST_NAME = 'croco_rst_npzd_start_2024-07.nc'
BRY_NAME = 'croco_bry_npzd_Y2024M07.nc'
BIO = gi.TRACERS


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


# ------------------------------------------------------------------ the nb32 run and what it reads
def croco_in_entry(text, key):
    """First line after a 'key:' header line in croco.in, split into tokens."""
    m = re.search(rf'(?m)^{key}:[^\n]*\n\s*([^\n]+)\n(\s*([^\n]+)\n)?', text)
    require(m is not None, f'no "{key}:" block in the nb32 croco.in')
    return m.group(1).split(), (m.group(3) or '').split()


def initial_of(croco_in):
    """(record, resolved restart path) of the initial: block of a croco.in."""
    text = croco_in.read_text()
    first, second = croco_in_entry(text, 'initial')
    require(first and first[0].lstrip('-').isdigit(), f'{croco_in}: initial block not understood: {first}')
    rec = int(first[0])
    rst = Path(first[1] if len(first) > 1 else second[0])
    return rec, (croco_in.parent / rst if not rst.is_absolute() else rst).resolve()


def nb32_run():
    """The nb32 July run whose initial record and file are the ones the nested run N8 starts D0 from."""
    require(NEST_CROCO_IN.is_file(), f'{NEST_CROCO_IN} missing: cannot tell which D0 restart the nest uses')
    want = initial_of(NEST_CROCO_IN)
    print(f'nest N8 D0 initial: record {want[0]} of {want[1]}')
    runs = sorted(d for d in NB32.glob('*') if (d / 'croco.in').is_file())
    match = []
    for d in runs:
        got = initial_of(d / 'croco.in')
        done = 'MAIN: DONE' in (d / 'croco.out').read_text(errors='replace') if (d / 'croco.out').is_file() else False
        print(f'  nb32 run {d.name}: record {got[0]} of {got[1]}{" (done)" if done else ""}')
        if done and got == want:
            match.append(d)
    require(len(match) == 1, f'{len(match)} finished nb32 July runs start from the nest D0 initial record')
    run = match[0]
    rec, rst = want
    require(rec >= 1, f'initial record {rec}: expected a restart record (>= 1)')
    b1, b2 = croco_in_entry((run / 'croco.in').read_text(), 'boundary')
    bry = Path(b1[-1] if b1 and not b1[0].isdigit() else b2[0])
    bry = (run / bry if not bry.is_absolute() else bry).resolve()
    require(rst.is_file() and bry.is_file(), f'nb32 inputs missing: {rst} {bry}')
    return run, rec, rst, bry


# ------------------------------------------------------------------ Copernicus download for the July 2024 window
def download(t0, t1, box):
    d = DL / 'cmems'
    d.mkdir(parents=True, exist_ok=True)
    m0 = datetime(t0.year, t0.month, 1) - timedelta(days=1)
    m0 = datetime(m0.year, m0.month, 1)
    m1 = datetime(t1.year + (t1.month == 12), t1.month % 12 + 1, 1)
    jobs = [('my_daily', 'cmems_mod_glo_bgc_my_0.25deg_P1D-m', ['chl', 'no3', 'o2'], t0, t1),
            ('my_monthly', 'cmems_mod_glo_bgc_my_0.25deg_P1M-m', ['chl', 'no3', 'o2', 'phyc'], m0, m1)]
    for tag, ds, vs, a, b in jobs:
        f = d / f'{tag}.nc'
        if f.exists():
            continue
        cmd = [str(CM), 'subset', '--dataset-id', ds]
        for v in vs:
            cmd += ['--variable', v]
        cmd += ['--start-datetime', f'{a:%Y-%m-%d}T00:00:00', '--end-datetime', f'{b:%Y-%m-%d}T00:00:00',
                '--minimum-longitude', f'{box[0]:.2f}', '--maximum-longitude', f'{box[1]:.2f}',
                '--minimum-latitude', f'{box[2]:.2f}', '--maximum-latitude', f'{box[3]:.2f}',
                '--minimum-depth', '0', '--maximum-depth', '3000',
                '--output-directory', str(d), '--output-filename', f.name, '--disable-progress-bar']
        print(' '.join(cmd), flush=True)
        r = subprocess.run(cmd, capture_output=True, text=True)
        print(r.stdout[-600:], r.stderr[-1200:], flush=True)
        require(r.returncode == 0 and f.exists(), f'CMEMS subset failed for {tag}')
    with open(DL / 'SHA256SUMS', 'w') as f:
        for p in sorted(DL.rglob('*.nc')):
            f.write(f'{gi.sha(p)}  {p.relative_to(DL)}\n')
    (DL / 'DOWNLOAD_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    return {'no3': gi.Source(d / 'my_daily.nc', 'no3', False), 'o2': gi.Source(d / 'my_daily.nc', 'o2', False),
            'chl': gi.Source(d / 'my_daily.nc', 'chl', False), 'phyc': gi.Source(d / 'my_monthly.nc', 'phyc', True)}


# ------------------------------------------------------------------ one-record copy, bit for bit
def copy_record(src, dst, rec):
    """Copy every variable of src into dst; variables on the unlimited (time) dimension keep only record rec
    (1-based). Same names, dtypes, fill values and attributes, so the physics bytes are unchanged."""
    with Dataset(src) as s, Dataset(dst, 'w', format=s.data_model) as d:
        d.setncatts({a: s.getncattr(a) for a in s.ncattrs()})
        tdim = [n for n, x in s.dimensions.items() if x.isunlimited()]
        require(len(tdim) == 1, f'restart has {len(tdim)} unlimited dimensions')
        tdim = tdim[0]
        nrec = len(s.dimensions[tdim])
        require(1 <= rec <= nrec, f'record {rec} not in the restart ({nrec} records)')
        for n, x in s.dimensions.items():
            d.createDimension(n, None if x.isunlimited() else len(x))
        for n, v in s.variables.items():
            fill = v.getncattr('_FillValue') if '_FillValue' in v.ncattrs() else None
            o = d.createVariable(n, v.datatype, v.dimensions, fill_value=fill)
            o.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != '_FillValue'})
            v.set_auto_maskandscale(False)
            o.set_auto_maskandscale(False)
            if v.dimensions and v.dimensions[0] == tdim:
                o[0:1] = v[rec - 1:rec]
            else:
                o[:] = v[:]
        return tdim, nrec


def main():
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm (g5n_run.sh submits it)')
    run, rec, rst_src, bry_src = nb32_run()
    if OUT.exists():
        rp = OUT / 'report.json'
        old = json.loads(rp.read_text()) if rp.is_file() else {}
        if (OUT / 'INPUTS_OK').is_file() and old.get('restart_source') == str(rst_src) \
                and old.get('restart_record') == rec:
            print(f'{OUT} already holds record {rec} of {rst_src}: nothing to do\nG5N_INPUTS_OK')
            return
        aside = OUT.with_name(f'{OUT.name}.superseded_{os.environ["SLURM_JOB_ID"]}')
        OUT.rename(aside)
        print(f'moved the earlier {OUT.name} (from {old.get("restart_source", "an unfinished job")}) to {aside.name}')
    OUT.mkdir(parents=True)
    build, times, side_lits, concat, lits = gi.bry_names()
    print(f'nb32 run {run}\n  initial record {rec} of {rst_src}\n  boundary {bry_src}\nNPZD build {build}', flush=True)

    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
    with Dataset(rst_src) as s:
        require(s['temp'].shape[-3:] == (gi.N,) + h.shape, f'restart temp {s["temp"].shape} vs grid {h.shape}')
        if 'Cs_rho' in s.ncattrs():
            require(np.allclose(np.asarray(s.getncattr('Cs_rho')), gi.CS_RHO, atol=2e-6), 'restart Cs_rho differs')
        tvar = 'scrum_time' if 'scrum_time' in s.variables else 'time'
        t_start = float(sc.clock_seconds(s[tvar])[rec - 1])
    when = gi.EPOCH + timedelta(seconds=t_start)
    print(f'start record time {when:%F %T}', flush=True)
    require(abs((when - START).total_seconds()) <= 1, f'initial record is at {when}, not {START}')
    with Dataset(bry_src) as d:
        require(d['bry_time'].units.startswith('days since 2000-01-01'), 'bry_time units')
        bt = np.asarray(d['bry_time'][:], 'f8') * 86400.0
    b0, b1 = gi.EPOCH + timedelta(seconds=bt[0]), gi.EPOCH + timedelta(seconds=bt[-1])
    print(f'boundary {len(bt)} records {b0:%F %H:%M} .. {b1:%F %H:%M}', flush=True)

    box = (float(lon.min()) - 0.4, float(lon.max()) + 0.4, float(lat.min()) - 0.4, float(lat.max()) + 0.4)
    srcs = download(min(b0, when) - timedelta(days=2), max(b1, when) + timedelta(days=2), box)

    # ---- start file: one record, physics bit for bit, bio appended
    rst_tmp = OUT / (RST_NAME + '.tmp')
    tdim, nrec = copy_record(rst_src, rst_tmp, rec)
    with Dataset(rst_tmp, 'a') as d:
        zeta = np.asarray(d['zeta'][0], 'f8')
        f = gi.tracers_at(srcs, t_start, lon, lat, h, zeta, 'grid')
        for name in BIO:
            v = d.createVariable(name, d['temp'].dtype, d['temp'].dimensions)
            v.long_name = f'{name} (NPZD start for the nested test, G5n)'
            v.units = gi.UNITS[name]
            v[0] = f[name]
        d.npzd_start = (f'G5n: record {rec} of {rst_src} (physics bit for bit) + bio from Copernicus '
                        f'GLOBAL_MULTIYEAR_BGC_001_029 via g3_inputs.py')
    with Dataset(rst_tmp) as d, Dataset(rst_src) as s:
        d.set_auto_maskandscale(False)
        s.set_auto_maskandscale(False)
        for n, v in s.variables.items():
            a = v[rec - 1] if v.dimensions and v.dimensions[0] == tdim else v[:]
            b = d[n][0] if v.dimensions and v.dimensions[0] == tdim else d[n][:]
            require(np.asarray(a).tobytes() == np.asarray(b).tobytes() and d[n].dtype == v.dtype,
                    f'{n} differs from record {rec} of the nb32 restart')
        nvar = len(s.variables)
    print(f'start file: all {nvar} restart variables identical to record {rec}', flush=True)

    # ---- boundary file: nb32 boundary + bio
    bry_tmp = OUT / (BRY_NAME + '.tmp')
    shutil.copyfile(bry_src, bry_tmp)
    sides = {'south': 0, 'north': -1}
    with Dataset(bry_tmp, 'a') as d:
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
    with Dataset(bry_tmp) as d, Dataset(bry_src) as s:
        for n in s.variables:
            require(gi.same(d[n][:], s[n][:]), f'{n} changed in the boundary copy')

    # ---- bio checks and summary
    bad = 0
    print('\nstart file, wet points:  tracer  min  mean  max  bad')
    with Dataset(rst_tmp) as d:
        for name in BIO:
            w = np.asarray(d[name][0], 'f8')[:, mask]
            nb = int((~np.isfinite(w)).sum()) + int((w < 0).sum())
            bad += nb
            print(f'  {name:6s} {np.nanmin(w):9.4f} {np.nanmean(w):9.4f} {np.nanmax(w):9.4f} {nb}')
    with Dataset(bry_tmp) as d:
        for name in BIO:
            for side, r in sides.items():
                a = np.asarray(d[f'{name}_{side}'][:], 'f8')[:, :, mask[r]]
                bad += int((~np.isfinite(a)).sum()) + int((a < 0).sum())
    require(bad == 0, f'{bad} non-finite or negative bio values')
    rst, bry = OUT / RST_NAME, OUT / BRY_NAME
    rst_tmp.replace(rst)
    bry_tmp.replace(bry)
    report = {'nb32_run': str(run), 'restart_source': str(rst_src), 'restart_record': rec,
              'restart_source_records': nrec, 'start_time': f'{when:%FT%T}', 'boundary_source': str(bry_src),
              'boundary_records': len(bt), 'sources': str(DL), 'build_for_bry_names': str(build),
              'bry_time_names': times, 'read_with_initial_record': 1,
              'sha256': {rst.name: gi.sha(rst), bry.name: gi.sha(bry)}}
    (OUT / 'report.json').write_text(json.dumps(report, indent=1) + '\n')
    (OUT / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'\n{rst}\n{bry}\nG5N_INPUTS_OK (read the start file with initial record 1)')


if __name__ == '__main__':
    main()
