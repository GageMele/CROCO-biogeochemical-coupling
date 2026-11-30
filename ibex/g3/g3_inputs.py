#!/usr/bin/env python3
"""D0 NPZD round G3, inputs: the NPZD start file and the January 2023 boundary file.

Start     a copy of the base five-year chain's checked end-of-2022 restart (two records) with six tracers appended:
          NO3, CHLA, PHYTO, ZOO, DET, O2 on (time, s_rho, eta_rho, xi_rho), both records equal.
Boundary  a copy of the base chain's 2023-01 GLORYS boundary file with <TRACER>_south / _north appended on
          (bry_time, s_rho, xi_rho), and every bio time variable name that CROCO's preprocessed get_bry_bio.F asks
          for (for example no3_time), each a copy of bry_time.
Physics variables are not touched (checked after writing).

Values (Copernicus GLOBAL_MULTIYEAR_BGC_001_029, downloaded in G2):
  NO3   = no3 (daily)                              mmol N m-3, clipped at 0
  O2    = o2 (daily)                               mmol O2 m-3
  CHLA  = chl (daily)                              mg Chl m-3, floor 0.01
  PHYTO = phyc (monthly) x 16/106                  mmol N m-3, floor 0.01
  ZOO   = 0.3 x PHYTO, DET = 0.2 x PHYTO           mmol N m-3, floor 0.01 (no zooplankton product before Nov 2023)
Horizontal: each source level is filled from its nearest wet source cell, then bilinear to D0 rho points. Vertical:
linear in z to the CROCO NEW_S_COORD depths of each column (theta_s 7, theta_b 2, hc 200, 32 levels, record zeta);
constant above the top and below the deepest source level. Time: linear between daily means (centred at 12:00) and
monthly means (centred mid-month).

  python -B g3_inputs.py <output folder>
"""
import calendar
import hashlib
import json
import re
import shutil
import subprocess
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from netCDF4 import Dataset, num2date
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import distance_transform_edt

ROOT = Path('/ibex/project/c2383/CROCO_SETUP')
BASE = ROOT / 'WORK/D0_SPINUP5YR_2016_R1'
GRID = ROOT / 'DATA/CROCO_PARENT_D0_GRIDS/ACCEPTED/GATE1/50401774/croco_grd.nc'
SOURCES = ROOT / 'DATA/CROCO_PARENT_D0_FORCING/BGC_SOURCES_R1'
BUILDS = ROOT / 'BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8'
EPOCH = datetime(2000, 1, 1)
THS, THB, HC, N = 7.0, 2.0, 200.0, 32
TRACERS = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
UNITS = {'NO3': 'mmol N m-3', 'CHLA': 'mg Chl m-3', 'PHYTO': 'mmol N m-3', 'ZOO': 'mmol N m-3',
         'DET': 'mmol N m-3', 'O2': 'mmol O2 m-3'}
PHYSICS = ('zeta', 'ubar', 'vbar', 'u', 'v', 'temp', 'salt')
ZS = [0, 25, 50, 75, 100, 150, 200, 300, 500, 1000, 1500]


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def same(a, b):
    """True if two variables hold the same values; masked or NaN entries count as equal to each other."""
    a, b = np.ma.asarray(a), np.ma.asarray(b)
    if a.shape != b.shape:
        return False
    if a.dtype.kind in 'biuf' and b.dtype.kind in 'biuf':
        return np.array_equal(np.ma.filled(a.astype('f8'), np.nan), np.ma.filled(b.astype('f8'), np.nan), equal_nan=True)
    return np.array_equal(np.ma.filled(a), np.ma.filled(b))


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 23), b''):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------ vertical grid (as n50_remap.py)
def cs(sig):
    c = (1 - np.cosh(THS * sig)) / (np.cosh(THS) - 1)
    return (np.exp(THB * c) - 1) / (1 - np.exp(-THB))


S_RHO = (np.arange(1, N + 1) - N - 0.5) / N
S_W = (np.arange(0, N + 1) - N) / N
CS_RHO, CS_W = cs(S_RHO), cs(S_W)


def z_rho(h, zeta):
    sh = (-1,) + (1,) * np.ndim(h)
    z0 = (HC * S_RHO.reshape(sh) + CS_RHO.reshape(sh) * h) / (HC + h)
    return zeta + (zeta + h) * z0


def z_w(h, zeta):
    sh = (-1,) + (1,) * np.ndim(h)
    z0 = (HC * S_W.reshape(sh) + CS_W.reshape(sh) * h) / (HC + h)
    return zeta + (zeta + h) * z0


def vinterp(v_src, z_src, z_new):
    """v_src (Ks, ...) on z_src (Ks,) increasing; z_new (K, ...). Linear, constant beyond the ends."""
    ks = len(z_src)
    j = np.clip(np.searchsorted(z_src, z_new), 1, ks - 1)
    lo, hi = z_src[j - 1], z_src[j]
    w = np.clip((z_new - lo) / (hi - lo), 0.0, 1.0)
    a = np.take_along_axis(v_src, j - 1, 0)
    b = np.take_along_axis(v_src, j, 0)
    return a + w * (b - a)


# ------------------------------------------------------------------ source fields
class Source:
    """One Copernicus file: per record, fill each level horizontally, interpolate to target points."""

    def __init__(self, path, var, monthly):
        self.ds = Dataset(path)
        self.var = var
        self.lon = np.asarray(self.ds['longitude'][:], 'f8')
        self.lat = np.asarray(self.ds['latitude'][:], 'f8')
        self.depth = np.asarray(self.ds['depth'][:], 'f8')
        self.units = getattr(self.ds[var], 'units', '')
        t = num2date(self.ds['time'][:], self.ds['time'].units, only_use_cftime_datetimes=False)
        centre = []
        for x in t:
            x = datetime(x.year, x.month, x.day, x.hour, x.minute)
            if monthly:
                centre.append(x + timedelta(days=calendar.monthrange(x.year, x.month)[1] / 2) if x.day == 1 else x)
            else:
                centre.append(x + timedelta(hours=12) if x.hour == 0 else x)
        self.t = np.array([(c - EPOCH).total_seconds() for c in centre])
        self.cache = {}

    def filled(self, i):
        a = np.ma.masked_invalid(np.ma.asarray(self.ds[self.var][i]).astype('f8'))
        out = np.empty(a.shape)
        last = None
        for k in range(a.shape[0]):
            m = np.ma.getmaskarray(a[k])
            if m.all():
                require(last is not None, f'{self.var}: surface level is all land')
                out[k] = out[k - 1]                      # below the deepest source level: repeat it
                continue
            idx = distance_transform_edt(m, return_distances=False, return_indices=True)
            out[k] = np.ma.filled(a[k], np.nan)[idx[0], idx[1]]
            last = k
        return out

    def at(self, i, lon, lat, tag):
        key = (i, tag)
        if key not in self.cache:
            f = self.filled(i)
            pts = np.stack([lat.ravel(), lon.ravel()], axis=-1)
            vals = np.empty((f.shape[0], lon.size))
            for k in range(f.shape[0]):
                vals[k] = RegularGridInterpolator((self.lat, self.lon), f[k], bounds_error=False,
                                                  fill_value=None)(pts)
            self.cache[key] = vals.reshape((f.shape[0],) + lon.shape)
        return self.cache[key]

    def at_time(self, tsec, lon, lat, tag):
        require(self.t[0] <= tsec <= self.t[-1], f'{self.var}: model time {tsec} outside the source records')
        j = int(np.clip(np.searchsorted(self.t, tsec), 1, len(self.t) - 1))
        w = (tsec - self.t[j - 1]) / (self.t[j] - self.t[j - 1])
        return (1 - w) * self.at(j - 1, lon, lat, tag) + w * self.at(j, lon, lat, tag)


def tracers_at(srcs, tsec, lon, lat, h, zeta, tag):
    """All six tracers at model time tsec on (N,) + lon.shape."""
    z = z_rho(h, zeta)
    zsrc = -srcs['no3'].depth[::-1]
    out = {}
    for name, key in (('NO3', 'no3'), ('O2', 'o2'), ('CHLA', 'chl'), ('PHYC', 'phyc')):
        v = srcs[key].at_time(tsec, lon, lat, tag)[::-1]
        out[name] = vinterp(v, zsrc, z)
    out['NO3'] = np.maximum(out['NO3'], 0.0)
    out['CHLA'] = np.maximum(out['CHLA'], 0.01)
    out['PHYTO'] = np.maximum(out.pop('PHYC') * 16.0 / 106.0, 0.01)
    out['ZOO'] = np.maximum(0.3 * out['PHYTO'], 0.01)
    out['DET'] = np.maximum(0.2 * out['PHYTO'], 0.01)
    out['O2'] = np.maximum(out['O2'], 0.0)
    return out


# ------------------------------------------------------------------ CROCO's bio boundary names
def bry_names():
    builds = sorted(d for d in BUILDS.glob('*') if (d / 'BUILD_OK').is_file())
    require(len(builds) == 1, f'expected one passed NPZD build in {BUILDS}, found {len(builds)}')
    pp = builds[0] / 'EVIDENCE/get_bry_bio_pp.f'
    require(pp.is_file() and pp.stat().st_size > 0, f'{pp} missing (G3 build saves it)')
    text = pp.read_text(errors='replace')
    lits = re.findall(r"nf_inq_varid\s*\(\s*bry_id\s*,\s*'([^']+)'", text, re.I)
    times = sorted({x for x in lits if x.lower().endswith('_time') and x.lower() != 'bry_time'})
    side_lits = sorted({x for x in lits if re.search(r'_(south|north)$', x, re.I)
                        and x.split('_')[0].lower() not in PHYSICS})
    concat = bool(re.search(r"//\s*'_(south|north|west|east)'", text, re.I))
    return builds[0], times, side_lits, concat, lits


# ------------------------------------------------------------------ main
def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=False)
    dl = sorted(d for d in SOURCES.glob('*') if (d / 'DOWNLOAD_OK').is_file())
    require(len(dl) >= 1, f'no finished G2 download in {SOURCES}')
    src_dir = dl[-1]
    require(subprocess.run(['sha256sum', '-c', '--quiet', 'SHA256SUMS'], cwd=src_dir).returncode == 0,
            'G2 download checksums differ')
    rst_src = Path(json.loads((BASE / 'nodes/2022-12_qc/report.json').read_text())['run']) / 'croco_rst.nc'
    bry_src = Path(json.loads((BASE / 'inputs.json').read_text())['2023-01']['boundary'])
    build, times, side_lits, concat, lits = bry_names()
    print(f'sources {src_dir}\nrestart {rst_src}\nboundary {bry_src}\nbuild {build}')
    print(f'get_bry_bio asks for: {lits}')
    print(f'bio time names {times}; literal side names {side_lits}; name built from vname: {concat}')

    srcs = {'no3': Source(src_dir / 'cmems/my_daily.nc', 'no3', False),
            'o2': Source(src_dir / 'cmems/my_daily.nc', 'o2', False),
            'chl': Source(src_dir / 'cmems/my_daily.nc', 'chl', False),
            'phyc': Source(src_dir / 'cmems/my_monthly.nc', 'phyc', True)}
    print('source units: ' + ', '.join(f'{k} [{s.units}]' for k, s in srcs.items()))

    with Dataset(GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
    report = {'sources': str(src_dir), 'restart_source': str(rst_src), 'boundary_source': str(bry_src),
              'build': str(build), 'bry_time_names': times, 'bry_side_literals': side_lits}

    # ---- start file
    rst = out / 'croco_rst_npzd_start_2023-01.nc'
    shutil.copyfile(rst_src, rst)
    with Dataset(rst, 'a') as d:
        if 'Cs_rho' in d.ncattrs():
            require(np.allclose(np.asarray(d.getncattr('Cs_rho')), CS_RHO, atol=2e-6), 'restart Cs_rho differs')
        tvar = 'scrum_time' if 'scrum_time' in d.variables else 'time'
        tt = np.asarray(d[tvar][:], 'f8')
        dtype = d['temp'].dtype
        zeta = np.asarray(d['zeta'][:], 'f8')
        fields = [tracers_at(srcs, tt[r], lon, lat, h, zeta[r], 'grid') for r in range(len(tt))]
        for name in TRACERS:
            v = d.createVariable(name, dtype, d['temp'].dimensions)
            v.long_name = f'{name} (NPZD start, G3)'
            v.units = UNITS[name]
            for r in range(len(tt)):
                v[r] = fields[r][name]
        d.npzd_start = 'G3: bio tracers appended by g3_inputs.py; physics unchanged'
    for s in srcs.values():
        s.cache = {k: v for k, v in s.cache.items() if k[1] != 'grid'}    # free the full-grid fields
    with Dataset(rst) as d, Dataset(rst_src) as s:
        for name in PHYSICS:
            require(same(d[name][:], s[name][:]), f'{name} changed')
    print(f'start file {rst}  (records at {[ (EPOCH + timedelta(seconds=float(x))).isoformat() for x in tt]})')

    # ---- boundary file
    bry = out / 'croco_bry_npzd_Y2023M01.nc'
    shutil.copyfile(bry_src, bry)
    sides = {'south': 0, 'north': -1}
    with Dataset(bry, 'a') as d:
        bt = np.asarray(d['bry_time'][:], 'f8') * 86400.0
        require(d['bry_time'].units.startswith('days since 2000-01-01'), 'bry_time units')
        dtype = d['temp_south'].dtype
        for tname in times:
            v = d.createVariable(tname, 'f8', ('bry_time',))
            v.setncatts({a: d['bry_time'].getncattr(a) for a in d['bry_time'].ncattrs()})
            v[:] = d['bry_time'][:]
        names = {}
        for name in TRACERS:
            for side in sides:
                want = {f'{name}_{side}'} | {x for x in side_lits
                                              if x.lower() == f'{name}_{side}'.lower() and x != f'{name}_{side}'}
                names[(name, side)] = sorted(want)
                for vn in want:
                    v = d.createVariable(vn, dtype, ('bry_time', 's_rho', 'xi_rho'))
                    v.units = UNITS[name]
        for side, r in sides.items():
            zs = np.asarray(d[f'zeta_{side}'][:], 'f8')
            for t in range(len(bt)):
                f = tracers_at(srcs, bt[t], lon[r][None, :], lat[r][None, :], h[r][None, :], zs[t][None, :], side)
                for name in TRACERS:
                    for vn in names[(name, side)]:
                        d[vn][t] = f[name][:, 0, :]
        missing = [x for x in side_lits if x not in d.variables]
        require(not missing, f'boundary names CROCO reads but not written: {missing}')
    with Dataset(bry) as d, Dataset(bry_src) as s:
        for name in s.variables:
            if same(d[name][:], s[name][:]):
                continue
            data = 'bry_time' in s[name].dimensions or name.split('_')[0] in PHYSICS
            print(f'{"STOP" if data else "note"}: {name} {s[name].dimensions} reads differently after the copy: '
                  f'source {np.ma.asarray(s[name][:]).ravel()[:4]} copy {np.ma.asarray(d[name][:]).ravel()[:4]}')
            require(not data, f'{name} changed')
    print(f'boundary file {bry}  ({len(bt)} records)')

    # ---- checks and summary
    ok = True
    with Dataset(rst) as d:
        zeta = np.asarray(d['zeta'][-1], 'f8')
        zw = z_w(h, zeta)
        vol = np.diff(zw, axis=0) * mask[None]
        print('\nstart (record 2), wet points:  tracer  min  mean  max  NaN')
        for name in TRACERS:
            a = np.asarray(d[name][-1], 'f8')
            w = a[:, mask]
            bad = int((~np.isfinite(w)).sum()) + int((w < 0).sum())
            ok &= bad == 0
            print(f'  {name:6s} {np.nanmin(w):9.4f} {np.nansum(a * vol) / vol.sum():9.4f} {np.nanmax(w):9.4f} {bad}')
            report[f'start_{name}'] = [float(np.nanmin(w)), float(np.nanmax(w)), bad]
        zr = z_rho(h, zeta)
        inner = mask & (lon > 37.5) & (lon < 39.5) & (lat > 21) & (lat < 23) & (h > 1500)
        print('\ninterior (37.5-39.5E, 21-23N, deeper than 1500 m) mean start profile')
        print('  depth ' + ' '.join(f'{n:>8s}' for n in TRACERS))
        for zz in ZS:
            k = np.abs(zr + zz).argmin(axis=0)
            row = [float(np.take_along_axis(np.asarray(d[n][-1], 'f8'), k[None], 0)[0][inner].mean()) for n in TRACERS]
            print(f'  {zz:5d} ' + ' '.join(f'{x:8.3f}' for x in row))
    with Dataset(bry) as d:
        for side in sides:
            print(f'\n{side} boundary, record 1, mean over the line by depth')
            zs = np.asarray(d[f'zeta_{side}'][0], 'f8')
            r = sides[side]
            zr = z_rho(h[r], zs)
            wet = mask[r]
            print('  depth ' + ' '.join(f'{n:>8s}' for n in TRACERS))
            for zz in ZS:
                k = np.abs(zr + zz).argmin(axis=0)
                deep = wet & (h[r] > zz)
                if not deep.any():
                    continue
                row = [float(np.take_along_axis(np.asarray(d[f'{n}_{side}'][0], 'f8'), k[None], 0)[0][deep].mean())
                       for n in TRACERS]
                print(f'  {zz:5d} ' + ' '.join(f'{x:8.3f}' for x in row))
            for n in TRACERS:
                a = np.asarray(d[f'{n}_{side}'][:], 'f8')
                bad = int((~np.isfinite(a)).sum()) + int((a < 0).sum())
                ok &= bad == 0
    report['ok'] = bool(ok)
    report['files'] = {p.name: sha(p) for p in (rst, bry)}
    (out / 'report.json').write_text(json.dumps(report, indent=1) + '\n')
    require(ok, 'non-finite or negative bio values')
    (out / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'\nG3_INPUTS_OK {out}')


if __name__ == '__main__':
    main()
