#!/usr/bin/env python3
"""D0 NPZD round G3c: read-only diagnosis of the negative bio values in smoke run B.

Reads the smoke run folders, the start file, the grid and the NPZD build; writes nothing.
Prints: the advection / nudging / boundary keys compiled in, any positivity code in the bio and
tracer-step source, where the negative values are (depth, distance from the open edges, shelf or deep),
the worst points with their columns, how the negative count grows record by record, and where the
NO3 inventory change of the 5-day run comes from.

  python -B g3c_diag.py 56838819
"""
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
sys.path.insert(0, str(W))
import g3_inputs as gi  # noqa: E402  (grid constants and z_w / z_rho)

BIO = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
BANDS = [(0, 50), (50, 150), (150, 300), (300, 1000), (1000, 9999)]


def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return (r.stdout + r.stderr).rstrip()


def latest(path):
    with Dataset(path) as d:
        tv = 'scrum_time' if 'scrum_time' in d.variables else 'time'
        t = np.asarray(d[tv][:], 'f8')
    return int(np.argmax(t)), t


def field(path, name, rec):
    with Dataset(path) as d:
        return np.ma.filled(np.ma.asarray(d[name][rec]).astype('f8'), np.nan)


def main():
    smoke = W / 'smoke' / sys.argv[1]
    B = smoke / 'B_npzd_5d'
    build = sorted(p.parent for p in gi.BUILDS.glob('*/BUILD_OK'))[-1]
    start = sorted(p for p in (W / 'inputs').glob('*/croco_rst_npzd_start_2023-01.nc')
                   if (p.parent / 'INPUTS_OK').is_file())[-1]
    print(f'run {B}\nbuild {build}\nstart {start}')

    print('\n== 1. compiled keys: advection, mixing, nudging, boundaries, biology')
    print(sh(f"grep -E '^#define [A-Z0-9_]*(ADV|BIO|NUDG|CLIM|SPONGE|OBC|BRY|DIF|MIX|POSIT|OXYGEN|LIMIT|SPLIN|AKIMA|WENO|UP3|C4|TS_)' "
             f"{build}/EVIDENCE/compiled_cpp_macros.txt | awk '{{print $2}}' | tr '\\n' ' '"))

    print('\n== 2. positivity code in the source (bio routine, tracer step, advection)')
    oc = build / 'SOURCE/OCEAN'
    print(sh(f"ls {oc} | grep -iE 'bio|npzd|step3d_t|t3dadv|tadv|weno' | tr '\\n' ' '"))
    print(sh(f"grep -n -iE 'max *\\( *0|max *\\(0|positiv|negativ|clip' {oc}/bio_NChlPZD.F | head -25"))
    print('-- step3d_t.F lines mentioning BIO or positivity:')
    print(sh(f"grep -n -iE 'BIOLOGY|BIO_|positiv|max *\\( *0' {oc}/step3d_t.F | head -25"))
    print('-- other files with a positivity / clipping switch:')
    print(sh(f"grep -l -iE 'positiv|NEGATIVE|CLIP' {oc}/*.F {oc}/*.h 2>/dev/null | xargs -r -n1 basename | tr '\\n' ' '"))

    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
        area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
    M, L = h.shape
    jj = np.arange(M)[:, None] * np.ones((1, L), int)
    edge = np.minimum(jj, M - 1 - jj)            # rows from the nearest open (south or north) edge

    rst = B / 'croco_rst.nc'
    r, t = latest(rst)
    print(f'\n== 3. B restart records (days since 2000): {[round(float(x) / 86400, 4) for x in t]}; using record {r} (latest)')
    zeta = field(rst, 'zeta', r)
    zr = gi.z_rho(h, zeta)
    vol = np.diff(gi.z_w(h, zeta), axis=0) * area[None] * mask[None]
    depth = -zr
    regions = {'edge rows 0-9': edge < 10, 'edge rows 10-29': (edge >= 10) & (edge < 30), 'interior': edge >= 30}
    shelf = {'h<100': h < 100, '100-500': (h >= 100) & (h < 500), 'h>=500': h >= 500}

    for n in BIO:
        a = field(rst, n, r)
        neg = (a < 0) & mask[None]
        print(f'\n-- {n}: {int(neg.sum())} negative wet points, min {np.nanmin(np.where(mask[None], a, np.nan)):.4g}')
        if not neg.any():
            continue
        print('   by depth: ' + '; '.join(f'{z0}-{z1} m {int((neg & (depth >= z0) & (depth < z1)).sum())}'
                                       for z0, z1 in BANDS))
        print('   by row from open edge: ' + '; '.join(f'{k} {int((neg & m[None]).sum())}' for k, m in regions.items()))
        print('   by bottom depth: ' + '; '.join(f'{k} {int((neg & m[None]).sum())}' for k, m in shelf.items()))
        print(f'   by level k (0 = bottom): ' + ' '.join(f'{k}:{int(neg[k].sum())}' for k in range(neg.shape[0])
                                                        if neg[k].any()))
        cols = neg.any(axis=0)
        print(f'   columns with a negative: {int(cols.sum())} of {int(mask.sum())}; '
              f'lon {lon[cols].min():.2f}-{lon[cols].max():.2f} lat {lat[cols].min():.2f}-{lat[cols].max():.2f}')
        if n in ('NO3', 'O2', 'CHLA'):
            s0 = field(start, n, -1)
            flat = np.argsort(np.where(neg, a, np.inf), axis=None)[:min(5, int(neg.sum()))]
            for f in flat:
                k, j, i = np.unravel_index(f, a.shape)
                ks = slice(max(k - 3, 0), min(k + 4, a.shape[0]))
                print(f'   worst k={k} j={j} i={i} lon {lon[j, i]:.3f} lat {lat[j, i]:.3f} z {zr[k, j, i]:.1f} m '
                      f'h {h[j, i]:.0f} m edge-row {edge[j, i]}: {a[k, j, i]:.4g}')
                print(f'      z     ' + ' '.join(f'{x:8.1f}' for x in zr[ks, j, i]))
                print(f'      end   ' + ' '.join(f'{x:8.3f}' for x in a[ks, j, i]))
                print(f'      start ' + ' '.join(f'{x:8.3f}' for x in s0[ks, j, i]))
                nb = a[k, max(j - 2, 0):j + 3, max(i - 2, 0):i + 3]
                print(f'      same level, 5x5 around: min {np.nanmin(nb):.3f} max {np.nanmax(nb):.3f}')

    print('\n== 4. growth of the negatives in the history file')
    his = B / 'croco_his.nc'
    with Dataset(his) as d:
        tv = 'scrum_time' if 'scrum_time' in d.variables else 'time'
        th = np.asarray(d[tv][:], 'f8') / 86400.0
        have = [n for n in ('NO3', 'O2', 'PHYTO') if n in d.variables]
        print(f'history: {len(th)} records, {th[0]:.3f} .. {th[-1]:.3f} days; bio in history: {have}')
        step = max(1, len(th) // 12)
        for rec in list(range(0, len(th), step)) + [len(th) - 1]:
            parts = []
            for n in have:
                a = np.ma.filled(np.ma.asarray(d[n][rec]).astype('f8'), np.nan)
                w = a[:, mask]
                parts.append(f'{n} neg {int((w < 0).sum()):6d} min {np.nanmin(w):8.4f}')
            print(f'   {th[rec] - th[0]:6.3f} d  ' + '   '.join(parts))

    print('\n== 5. where the NO3 inventory change comes from (start -> latest B restart, mmol m-3 volume means)')
    z0 = field(start, 'zeta', -1)
    vol0 = np.diff(gi.z_w(h, z0), axis=0) * area[None] * mask[None]
    d0 = -gi.z_rho(h, z0)
    for n in ('NO3', 'O2'):
        a0, a1 = np.nan_to_num(field(start, n, -1)), np.nan_to_num(field(rst, n, r))
        tot = (np.sum(a1 * vol) - np.sum(a0 * vol0)) / np.sum(vol0)
        print(f'-- {n}: whole domain change {tot:+.4f} (as a domain mean); contributions:')
        for k, m in regions.items():
            c = (np.sum(a1 * vol * m[None]) - np.sum(a0 * vol0 * m[None])) / np.sum(vol0)
            print(f'   {k:16s} {c:+.4f}')
        for zz0, zz1 in BANDS:
            c = (np.sum(a1 * vol * ((depth >= zz0) & (depth < zz1))) -
                 np.sum(a0 * vol0 * ((d0 >= zz0) & (d0 < zz1)))) / np.sum(vol0)
            print(f'   {zz0}-{zz1} m {c:+.4f}')
    print('\nG3C_DIAG_DONE')


if __name__ == '__main__':
    main()
