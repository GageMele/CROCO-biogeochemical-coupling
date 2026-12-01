#!/usr/bin/env python3
"""D0 NPZD round G3g, read-only: does the physics show the same drift as NO3 and O2?

In smoke run B, domain-mean NO3 fell by 0.105 and O2 rose by 0.99 mmol m-3 in 5 days, mostly at 150-1000 m and most
strongly a few rows inside the open edges, while the boundary rows follow the boundary file. That looks like water
from above moving down (or mixing down). Temperature has a vertical gradient over the same depths, so the same
budget for temperature and salinity in physics run A (R4, no biology) tells whether this is the physics (a real or
spurious adjustment) or something only the bio tracers do. Also prints the volume (zeta) change.

  python -B g3g_inventory.py 56838819
"""
import json
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
sys.path.insert(0, str(W))
import g3_inputs as gi  # noqa: E402

BANDS = [(0, 50), (50, 150), (150, 300), (300, 1000), (1000, 9999)]


def latest(path):
    with Dataset(path) as d:
        tv = 'scrum_time' if 'scrum_time' in d.variables else 'time'
        t = np.asarray(d[tv][:], 'f8')
    return int(np.argmax(t)), float(t.max()) / 86400


def field(path, name, rec):
    with Dataset(path) as d:
        return np.nan_to_num(np.ma.filled(np.ma.asarray(d[name][rec]).astype('f8'), np.nan))


def main():
    smoke = W / 'smoke' / sys.argv[1]
    rep = json.loads((smoke / 'report.json').read_text())
    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8')) * mask
    M = h.shape[0]
    jj = np.arange(M)[:, None] * np.ones((1, h.shape[1]), int)
    edge = np.minimum(jj, M - 1 - jj)
    regions = {'rows 0-9': edge < 10, 'rows 10-29': (edge >= 10) & (edge < 30),
               'rows 30-79': (edge >= 30) & (edge < 80), 'interior 80+': edge >= 80}
    base_rst = Path(json.loads((Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1') /
                                'nodes/2022-12_qc/report.json').read_text())['run']) / 'croco_rst.nc'
    start_bio = sorted(p for p in (W / 'inputs').glob('*/croco_rst_npzd_start_2023-01.nc')
                       if (p.parent / 'INPUTS_OK').is_file())[-1]
    cases = [('A physics', base_rst, smoke / 'A_phys_5d/croco_rst.nc', ['temp', 'salt']),
             ('B NPZD', start_bio, smoke / 'B_npzd_5d/croco_rst.nc', ['temp', 'salt', 'NO3', 'O2'])]
    vol_tot = None
    for label, f0, f1, names in cases:
        r0, t0 = latest(f0)
        r1, t1 = latest(f1)
        z0, z1 = field(f0, 'zeta', r0), field(f1, 'zeta', r1)
        v0 = np.diff(gi.z_w(h, z0), axis=0) * area[None]
        v1 = np.diff(gi.z_w(h, z1), axis=0) * area[None]
        d0, d1 = -gi.z_rho(h, z0), -gi.z_rho(h, z1)
        vol_tot = v0.sum()
        print(f'\n== {label}: day {t0:.3f} -> {t1:.3f}; volume change {100 * (v1.sum() - v0.sum()) / v0.sum():+.5f} %, '
              f'mean zeta {np.sum(z0 * area) / area.sum():+.4f} -> {np.sum(z1 * area) / area.sum():+.4f} m')
        for n in names:
            a0, a1 = field(f0, n, r0), field(f1, n, r1)
            tot = (np.sum(a1 * v1) - np.sum(a0 * v0)) / vol_tot
            print(f'-- {n}: change of the domain mean {tot:+.5f}; contributions (as domain-mean units), '
                  f'and per unit volume of the region in brackets')
            print('   region         ' + ' '.join(f'{f"{z0_}-{z1_} m":>18s}' for z0_, z1_ in BANDS) + '        column')
            for k, m in regions.items():
                cells = []
                for zz0, zz1 in BANDS:
                    s0 = m[None] & (d0 >= zz0) & (d0 < zz1)
                    s1 = m[None] & (d1 >= zz0) & (d1 < zz1)
                    c = (np.sum(a1 * v1 * s1) - np.sum(a0 * v0 * s0))
                    cells.append(f'{c / vol_tot:+9.5f} ({c / max(np.sum(v0 * s0), 1.0):+7.3f})')
                col = (np.sum(a1 * v1 * m[None]) - np.sum(a0 * v0 * m[None]))
                print(f'   {k:14s} ' + ' '.join(f'{x:>18s}' for x in cells) +
                      f'  {col / vol_tot:+9.5f} ({col / np.sum(v0 * m[None]):+7.3f})')
    print(f"\nfor reference, run A seconds {rep['A']['seconds']}, B {rep['B']['seconds']}")
    print('G3G_INVENTORY_DONE')


if __name__ == '__main__':
    main()
