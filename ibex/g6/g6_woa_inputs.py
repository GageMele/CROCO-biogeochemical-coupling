#!/usr/bin/env python3
"""D0 NPZD round G6, test B: start and boundary files with deep O2 taken from WOA23 instead of Copernicus.

Why: the G5 budget showed that the Copernicus start field has a deep oxygen minimum (about 22 mmol m-3 at 500 m
in the interior) that WOA23 does not have (about 42), and that the model erases it within months. This test
starts O2 below 300 m from the WOA23 annual climatology instead, and uses the same WOA23 O2 below 300 m on the
open boundaries, so the interior is not pulled back toward Copernicus. Everything else (physics, the other five
bio tracers, O2 above 200 m) is exactly the G3 start file and the G4 boundary files.

Blend in depth (z positive down):   O2 = (1 - w) * Copernicus + w * WOA23,
                                    w = 0 above 200 m, rising linearly to 1 at 300 m, 1 below.
WOA23: woa23_o00.nc (annual mean, objectively analysed o_an, umol/kg) from the G2 download, 1 degree.
       Converted to mmol m-3 with a constant density of 1028 kg m-3 (Red Sea water at 300-2000 m: about 21.5 C,
       40.7 psu). Each WOA level is filled horizontally from its nearest wet cell (as G3 does for Copernicus),
       levels below the deepest wet WOA level repeat the level above, then bilinear to the model points and
       linear in z to each model column (constant below the deepest level).

Writes, in WORK/D0_NPZD_R1/g6/inputs_woa/ (temporary names first, renamed after the checks, INPUTS_OK last):
  croco_rst_npzd_start_2023-01_woa.nc      the G3 start file (both records) with O2 replaced as above
  croco_bry_npzd_Y2023M0{1,2,3}_woa.nc     the G4 boundary files with every O2 boundary variable replaced
and prints interior and boundary profiles before / after.

  python -B g6_woa_inputs.py          (inside Slurm; g6_go.sh submits it)
"""
import json
import os
import shutil
import sys
from datetime import datetime
from pathlib import Path

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
BASE_HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1')
sys.path.insert(0, str(BASE_HOME))
sys.path.insert(0, str(W))
import numpy as np  # noqa: E402
from netCDF4 import Dataset  # noqa: E402
from scipy.interpolate import RegularGridInterpolator  # noqa: E402
from scipy.ndimage import distance_transform_edt  # noqa: E402
import spinup_chain as sc  # noqa: E402
import g3_inputs as gi  # noqa: E402
import g4_chain as g4  # noqa: E402

OUT = W / 'g6' / 'inputs_woa'
MONTHS = ['2023-01', '2023-02', '2023-03']
RHO = 1.028                      # kg/L: umol/kg -> mmol m-3
Z_TOP, Z_FULL = 200.0, 300.0     # blend starts / is complete (m)
PROF_Z = [100, 200, 300, 400, 500, 600, 800, 1000, 1200, 1500]


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def start_name():
    return OUT / 'croco_rst_npzd_start_2023-01_woa.nc'


def bry_name(month):
    return OUT / f'croco_bry_npzd_{sc.key(month)}_woa.nc'


# ------------------------------------------------------------------ WOA23 field on model points
class Woa:
    def __init__(self):
        dl = sorted(d for d in gi.SOURCES.glob('*') if (d / 'DOWNLOAD_OK').is_file())
        require(dl, f'no finished G2 download in {gi.SOURCES}')
        self.path = dl[-1] / 'woa23' / 'woa23_o00.nc'
        require(self.path.is_file(), f'{self.path} missing')
        with Dataset(self.path) as d:
            self.lat = np.asarray(d['lat'][:], 'f8')
            self.lon = np.asarray(d['lon'][:], 'f8')
            self.depth = np.asarray(d['depth'][:], 'f8')
            a = d['o_an']
            a = a[0] if a.ndim == 4 else a[:]          # the G2 copy has no time axis
            a = np.ma.masked_invalid(np.ma.asarray(a, 'f8'))
        f = np.empty(a.shape)
        last = None
        for k in range(a.shape[0]):
            m = np.ma.getmaskarray(a[k])
            if m.all():
                require(last is not None, 'WOA23 surface level is all land')
                f[k] = f[k - 1]
                continue
            idx = distance_transform_edt(m, return_distances=False, return_indices=True)
            f[k] = np.ma.filled(a[k], np.nan)[idx[0], idx[1]]
            last = k
        self.deepest_wet = float(self.depth[last])
        self.field = f * RHO
        print(f'WOA23 {self.path}: {len(self.depth)} levels, deepest level with data in the box {self.deepest_wet} m')

    def at(self, lon, lat, z):
        """O2 on model points: lon, lat (shape S), z_rho (N,)+S negative down -> (N,)+S."""
        pts = np.stack([lat.ravel(), lon.ravel()], axis=-1)
        v = np.empty((len(self.depth), lon.size))
        for k in range(len(self.depth)):
            v[k] = RegularGridInterpolator((self.lat, self.lon), self.field[k], bounds_error=False,
                                           fill_value=None)(pts)
        v = v.reshape((len(self.depth),) + lon.shape)
        return gi.vinterp(v[::-1], -self.depth[::-1], z)


def weight(z):
    """Blend weight of WOA23 at z_rho (negative down)."""
    return np.clip((-z - Z_TOP) / (Z_FULL - Z_TOP), 0.0, 1.0)


def profile(o2, z, sel):
    """Mean over the selected columns at PROF_Z depths (z negative down)."""
    out = []
    for zz in PROF_Z:
        k = np.abs(z + zz).argmin(axis=0)
        v = np.take_along_axis(o2, k[None], 0)[0]
        ok = sel & (z[0] < -zz)
        out.append(float(np.nanmean(v[ok])) if ok.any() else float('nan'))
    return out


def main():
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm (g6_go.sh submits it)')
    if (OUT / 'INPUTS_OK').is_file():
        print(f'G6_WOA_INPUTS_OK already done: {OUT}')
        return
    if OUT.exists():
        OUT.rename(OUT.with_name(f'inputs_woa.superseded_{os.environ["SLURM_JOB_ID"]}'))
    OUT.mkdir(parents=True)
    woa = Woa()
    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
    inner = mask & (lon > 37.5) & (lon < 39.5) & (lat > 21) & (lat < 23) & (h > 1500)
    report = {'woa': str(woa.path), 'rho': RHO, 'blend_m': [Z_TOP, Z_FULL], 'deepest_woa_level_m': woa.deepest_wet}

    # ---- start file: the G3 start, both records
    src = g4.g3_start()
    tmp = start_name().with_suffix('.nc.tmp')
    shutil.copyfile(src, tmp)
    with Dataset(tmp, 'a') as d:
        for r in range(d['O2'].shape[0]):
            zeta = np.asarray(d['zeta'][r], 'f8')
            z = gi.z_rho(h, zeta)
            old = np.asarray(d['O2'][r], 'f8')
            new = (1 - weight(z)) * old + weight(z) * woa.at(lon, lat, z)
            require(np.isfinite(new[:, mask]).all() and (new[:, mask] >= 0).all(), 'start O2 non-finite or negative')
            d['O2'][r] = new
            if r == d['O2'].shape[0] - 1:
                p0, p1 = profile(old, z, inner), profile(new, z, inner)
        d.g6_woa = f'O2 below {Z_TOP:.0f}-{Z_FULL:.0f} m from {woa.path} (g6_woa_inputs.py)'
    with Dataset(tmp) as d, Dataset(src) as s:
        for n in s.variables:
            if n != 'O2':
                require(gi.same(d[n][:], s[n][:]), f'{n} changed in the start file')
    print('\ninterior box (37.5-39.5E, 21-23N, h>1500 m) start O2:   depth  Copernicus  WOA-blend')
    for zz, a, b in zip(PROF_Z, p0, p1):
        print(f'  {zz:6d} {a:11.2f} {b:10.2f}')
    report['start_interior_profile'] = {'depth': PROF_Z, 'copernicus': p0, 'woa_blend': p1}

    # ---- boundary files: every O2 boundary variable (O2_south, O2_north and any case variant CROCO reads)
    brys = {}
    sides = {'south': 0, 'north': -1}
    for month in MONTHS:
        bsrc = g4.bry_file(month)
        require((bsrc.parent / 'INPUTS_OK').is_file(), f'G4 boundary {month} not ready')
        btmp = bry_name(month).with_suffix('.nc.tmp')
        shutil.copyfile(bsrc, btmp)
        changed = []
        with Dataset(btmp, 'a') as d:
            for side, r in sides.items():
                names = [n for n in d.variables if n.lower() == f'o2_{side}']
                require(names, f'{month}: no O2_{side} in {bsrc}')
                zs = np.asarray(d[f'zeta_{side}'][:], 'f8')
                for n in names:
                    for t in range(d[n].shape[0]):
                        z = gi.z_rho(h[r][None, :], zs[t][None, :])
                        old = np.asarray(d[n][t], 'f8')[:, None, :]
                        new = (1 - weight(z)) * old + weight(z) * woa.at(lon[r][None, :], lat[r][None, :], z)
                        require(np.isfinite(new).all() and (new >= 0).all(), f'{month} {n} non-finite or negative')
                        d[n][t] = new[:, 0, :]
                        if t == 0 and n == f'O2_{side}':
                            deep = mask[r] & (h[r] > 1000)
                            k = np.abs(z[:, 0, :] + 600).argmin(axis=0)
                            a = np.take_along_axis(old[:, 0, :], k[None], 0)[0][deep].mean()
                            b = np.take_along_axis(new[:, 0, :], k[None], 0)[0][deep].mean()
                            print(f'{month} {side}: O2 at 600 m (h>1000 m) {a:.2f} -> {b:.2f}')
                    changed.append(n)
        with Dataset(btmp) as d, Dataset(bsrc) as s:
            for n in s.variables:
                if n not in changed:
                    require(gi.same(d[n][:], s[n][:]), f'{month}: {n} changed in the boundary file')
        brys[month] = (btmp, changed)
    for month, (btmp, changed) in brys.items():
        btmp.replace(bry_name(month))
        report[f'bry_{month}'] = {'file': str(bry_name(month)), 'source': str(g4.bry_file(month)), 'changed': changed,
                                  'sha256': sc.sha(bry_name(month))}
    tmp.replace(start_name())
    report['start'] = {'file': str(start_name()), 'source': str(src), 'sha256': sc.sha(start_name())}
    sc.write_json(OUT / 'report.json', report)
    (OUT / 'INPUTS_OK').write_text(f'{datetime.utcnow():%FT%TZ}\n')
    print(f'G6_WOA_INPUTS_OK {OUT}')


if __name__ == '__main__':
    main()
