#!/usr/bin/env python3
"""D0 NPZD round G2, part 2: download the biogeochemical source data for 2023 and summarise it.

Downloads into  $ROOT/DATA/CROCO_PARENT_D0_FORCING/BGC_SOURCES_R1/<job>/
  cmems/my_daily.nc     Copernicus GLOBAL_MULTIYEAR_BGC_001_029 daily  chl no3 o2      2022-12-15..2024-01-05
  cmems/my_monthly.nc   same product, monthly                          chl no3 o2 phyc po4  2022-11..2024-01
  woa23/woa23_{n,o,p}MM.nc  WOA23 1-degree nitrate, oxygen, phosphate climatology (00 = annual, 01-12 monthly)
over the D0 box plus 0.4 degrees, all depths to 3000 m. Then prints depth profiles (interior, south edge,
north edge) for January 2023 next to WOA23, so the values can be checked before any model file is written.
Nothing is written outside the job folder. Tens to a few hundred MB.

  python -B g2_download.py
"""
import hashlib
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from netCDF4 import Dataset, num2date

ROOT = Path('/ibex/project/c2383/CROCO_SETUP')
CM = ROOT / 'ENVS/croco_pyenv/bin/copernicusmarine'
GRID = ROOT / 'DATA/CROCO_PARENT_D0_GRIDS/ACCEPTED/GATE1/50401774/croco_grd.nc'
OUT = ROOT / 'DATA/CROCO_PARENT_D0_FORCING/BGC_SOURCES_R1' / os.environ.get('SLURM_JOB_ID', 'manual')
CMEMS = [('my_daily', 'cmems_mod_glo_bgc_my_0.25deg_P1D-m', ['chl', 'no3', 'o2'], '2022-12-15', '2024-01-05'),
         ('my_monthly', 'cmems_mod_glo_bgc_my_0.25deg_P1M-m', ['chl', 'no3', 'o2', 'phyc', 'po4'],
          '2022-11-01', '2024-01-01')]
WOA = 'https://www.ncei.noaa.gov/thredds-ocean/dodsC/woa23/DATA/{var}/netcdf/all/1.00/woa23_all_{c}{p:02d}_01.nc'
WOAVARS = [('nitrate', 'n'), ('oxygen', 'o'), ('phosphate', 'p')]
ZS = [0, 10, 25, 50, 75, 100, 125, 150, 200, 300, 400, 500, 700, 1000, 1500, 2000]
REGIONS = {'interior 37.5-39.5E 21-23N': (37.5, 39.5, 21.0, 23.0),
           'south edge 19.8-20.3N': (35.0, 41.0, 19.8, 20.3),
           'north edge 23.7-24.2N': (35.0, 41.0, 23.7, 24.2)}


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 23), b''):
            h.update(b)
    return h.hexdigest()


def box():
    with Dataset(GRID) as g:
        lon, lat = g['lon_rho'][:], g['lat_rho'][:]
    return float(lon.min()) - 0.4, float(lon.max()) + 0.4, float(lat.min()) - 0.4, float(lat.max()) + 0.4


def get_cmems(b):
    d = OUT / 'cmems'
    d.mkdir(parents=True, exist_ok=True)
    for tag, ds, vs, t0, t1 in CMEMS:
        f = d / f'{tag}.nc'
        if f.exists():
            continue
        cmd = [str(CM), 'subset', '--dataset-id', ds]
        for v in vs:
            cmd += ['--variable', v]
        cmd += ['--start-datetime', f'{t0}T00:00:00', '--end-datetime', f'{t1}T00:00:00',
                '--minimum-longitude', f'{b[0]:.2f}', '--maximum-longitude', f'{b[1]:.2f}',
                '--minimum-latitude', f'{b[2]:.2f}', '--maximum-latitude', f'{b[3]:.2f}',
                '--minimum-depth', '0', '--maximum-depth', '3000',
                '--output-directory', str(d), '--output-filename', f.name, '--disable-progress-bar']
        print(' '.join(cmd), flush=True)
        r = subprocess.run(cmd, capture_output=True, text=True)
        print(r.stdout[-800:], r.stderr[-1500:], flush=True)
        if r.returncode or not f.exists():
            sys.exit(f'STOP: CMEMS subset failed for {tag}')


def get_woa(b):
    d = OUT / 'woa23'
    d.mkdir(parents=True, exist_ok=True)
    bad = []
    for var, c in WOAVARS:
        for p in range(13):
            f = d / f'woa23_{c}{p:02d}.nc'
            if f.exists():
                continue
            url = WOA.format(var=var, c=c, p=p)
            try:
                with Dataset(url) as s:
                    lat, lon = s['lat'][:], s['lon'][:]
                    iy = np.where((lat >= b[2] - 1) & (lat <= b[3] + 1))[0]
                    ix = np.where((lon >= b[0] - 1) & (lon <= b[1] + 1))[0]
                    a = s[f'{c}_an'][0, :, iy[0]:iy[-1] + 1, ix[0]:ix[-1] + 1]
                    dep = s['depth'][:]
                    units = getattr(s[f'{c}_an'], 'units', '')
                with Dataset(f, 'w') as o:
                    o.createDimension('depth', len(dep)); o.createDimension('lat', a.shape[1])
                    o.createDimension('lon', a.shape[2])
                    o.createVariable('depth', 'f4', ('depth',))[:] = dep
                    o.createVariable('lat', 'f4', ('lat',))[:] = lat[iy[0]:iy[-1] + 1]
                    o.createVariable('lon', 'f4', ('lon',))[:] = lon[ix[0]:ix[-1] + 1]
                    v = o.createVariable(f'{c}_an', 'f4', ('depth', 'lat', 'lon'), fill_value=np.float32(1e20))
                    v[:] = a; v.units = units
                    o.source = url
            except Exception as e:
                bad.append(f'{var} {p:02d}: {e}')
    print(f'WOA23 files: {len(list(d.glob("*.nc")))} of 39; failures: {bad[:5]}', flush=True)


def region_profile(lon, lat, depth, a, reg):
    """Horizontal mean over a region of a (depth, lat, lon) masked array, then at the ZS depths."""
    x0, x1, y0, y1 = reg
    iy = (lat >= y0) & (lat <= y1); ix = (lon >= x0) & (lon <= x1)
    if not iy.any() or not ix.any():          # a 1-degree product can miss a thin strip: widen by half a cell
        iy = (lat >= y0 - .5) & (lat <= y1 + .5); ix = (lon >= x0 - .5) & (lon <= x1 + .5)
    sub = np.ma.masked_invalid(np.ma.filled(a[:, iy][:, :, ix].astype(float), np.nan))
    prof = sub.reshape(len(depth), -1).mean(axis=1)
    out = []
    for z in ZS:
        k = int(np.argmin(np.abs(np.asarray(depth) - z)))
        out.append(np.nan if (np.ma.is_masked(prof[k]) or abs(depth[k] - z) > max(15, .12 * z)) else float(prof[k]))
    return out


def cmems_month_mean(f, var, year, month):
    with Dataset(f) as d:
        t = num2date(d['time'][:], d['time'].units, only_use_cftime_datetimes=False)
        sel = [i for i, x in enumerate(t) if x.year == year and x.month == month]
        a = np.ma.masked_invalid(d[var][sel]).mean(axis=0)
        return d['longitude'][:], d['latitude'][:], d['depth'][:], a, getattr(d[var], 'units', '')


def summary():
    print('\n===== Source summary, January 2023 =====')
    daily, monthly = OUT / 'cmems/my_daily.nc', OUT / 'cmems/my_monthly.nc'
    with Dataset(daily) as d:
        t = num2date(d['time'][:], d['time'].units, only_use_cftime_datetimes=False)
        print(f'daily: {len(t)} records {t[0]} .. {t[-1]}; depth levels {len(d["depth"])}, '
              f'max {float(d["depth"][-1]):.0f} m; grid {len(d["longitude"])} x {len(d["latitude"])}')
        no3 = np.ma.masked_invalid(d['no3'][0])
        deep = [float(d['depth'][k]) for k in range(len(d['depth'])) if no3[k].count() > 0]
        print(f'deepest level with any wet no3 point in the box: {max(deep):.0f} m')
    cols = {}
    for var in ('no3', 'o2', 'chl'):
        cols[f'{var} d'] = cmems_month_mean(daily, var, 2023, 1)
    for var in ('phyc', 'po4'):
        cols[f'{var} m'] = cmems_month_mean(monthly, var, 2023, 1)
    for c in ('n', 'o', 'p'):
        for p in (1, 0):
            f = OUT / f'woa23/woa23_{c}{p:02d}.nc'
            if f.exists():
                with Dataset(f) as d:
                    cols[f'WOA {c}{p:02d}'] = (d['lon'][:], d['lat'][:], d['depth'][:],
                                                np.ma.masked_greater(d[f'{c}_an'][:], 1e19), d[f'{c}_an'].units)
    print('units: ' + '; '.join(f'{k} [{v[4]}]' for k, v in cols.items()))
    for name, reg in REGIONS.items():
        print(f'\n-- {name}: mean profiles (CMEMS Jan 2023 daily/monthly; WOA23 Jan=01, annual=00)')
        print('depth ' + ' '.join(f'{k:>9}' for k in cols))
        prof = {k: region_profile(v[0], v[1], v[2], v[3], reg) for k, v in cols.items()}
        for i, z in enumerate(ZS):
            print(f'{z:5d} ' + ' '.join(f'{prof[k][i]:9.3f}' for k in cols))
    lon, lat, dep, chl, _ = cols['chl d']
    s = chl[0]
    print(f'\nsurface chl Jan 2023 over the box: min {float(s.min()):.3f} mean {float(s.mean()):.3f} '
          f'max {float(s.max()):.3f}')
    lon, lat, dep, no3, _ = cols['no3 d']
    print(f'no3 Jan 2023 min over all levels and points: {float(no3.min()):.4f} (negative values must be clipped)')


def main():
    OUT.mkdir(parents=True, exist_ok=False if OUT.name != 'manual' else True)
    print(f'output {OUT}  start {datetime.utcnow():%FT%TZ}', flush=True)
    b = box()
    print('box lon %.2f..%.2f lat %.2f..%.2f' % b, flush=True)
    get_cmems(b)
    get_woa(b)
    with open(OUT / 'SHA256SUMS', 'w') as f:
        for p in sorted(OUT.rglob('*.nc')):
            f.write(f'{sha(p)}  {p.relative_to(OUT)}\n')
    summary()
    (OUT / 'DOWNLOAD_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'\nG2_DOWNLOAD_OK {OUT}')


if __name__ == '__main__':
    main()
