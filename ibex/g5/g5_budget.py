#!/usr/bin/env python3
"""D0 NPZD round G5, budget analysis: why does 300-1000 m oxygen rise from 32 to 43 mmol m-3 in one year?

The G5 sinking test showed that detritus sinking speed (5 / 15 / 30 m/d) barely changes the deep O2 drift, so this
job splits the O2 (and NO3) change into its physical and biological parts, and checks the initial field.

Part A  Physical budget (DIAGNOSTICS_TS, croco_dia_avg.nc, one monthly-mean record per run).
        For O2 and NO3 (and temp / salt for reference) every budget term found in the file (x/y/vertical advection,
        horizontal / vertical mixing, forcing, rate, ...) is averaged over depth bands, volume weighted on wet
        points. Terms are discovered from the variable names (the tracer name followed by "_"), so nothing about
        CROCO's naming is assumed. The units attribute is printed, and the sum of the terms is compared with the
        rate term (closure) AND with the change of the band mean between the month's start and end restarts
        (an independent check that the terms really are per-second rates).
Part B  Biological terms (DIAGNOSTICS_BIO, croco_diabio_avg.nc): every 3-D flux on rho levels is averaged over the
        same bands, every 2-D field (air-sea O2 flux) over the wet area. Terms on w levels (sinking fluxes) are
        reported at the band edges (the flux through 300 m and 1000 m).
Part C  Initial state: interior box profiles (37.5-39.5 E, 21-23 N, h > 1500 m) of O2, NO3, temp and salt from
        WOA23 (annual, O2 and NO3 only, umol/kg x 1.025 -> mmol m-3), the Copernicus start file (G3), G4 end of
        January and G4 end of December. Plus the 300-1000 m mean of O2 on the south and north open boundaries of
        the January boundary file, to see what the boundary feeds in.

Read-only: nothing in WORK is changed except the output folder g5/budget/ (summary.txt + budget.json).

  python -B g5_budget.py          (Slurm only; about 30-60 min, 4 cores, ~40 GB)
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
sys.path.insert(0, str(W))
import g3_inputs as gi  # noqa: E402  (grid path, vertical grid, Copernicus source folder)

G5 = W / 'g5'
G4 = W / 'g4'
OUT = G5 / 'budget'
VARIANTS = ['w5', 'w15', 'w30']
MONTHS = ['2023-01', '2023-02', '2023-03']
DAYS = {'2023-01': 31, '2023-02': 28, '2023-03': 31}
# Depth bands (m, positive down). 300-1000 m is the band with the O2 drift.
BANDS = [(0, 50), (50, 150), (150, 300), (300, 1000), (1000, 99999)]
DEEP = (300, 1000)
TRACERS = ['O2', 'NO3', 'temp', 'salt']
BOX = dict(lon=(37.5, 39.5), lat=(21.0, 23.0), hmin=1500.0)
PROFILE_Z = [0, 50, 100, 150, 200, 300, 400, 500, 600, 700, 800, 1000, 1200, 1500]
LINES = []


def say(s=''):
    """Print and keep the line for summary.txt."""
    print(s, flush=True)
    LINES.append(s)


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


# ------------------------------------------------------------------ grid and band weights
def grid():
    with Dataset(gi.GRID) as g:
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
        area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
    return h, mask, area, lon, lat


def band_weights(h, mask, area):
    """Cell volume inside each band, (N, eta, xi), from the z_w interfaces at zeta = 0.

    The overlap of each cell [z_w(k), z_w(k+1)] with the band [-bottom, -top] is used, so a band edge that cuts a cell
    takes the right fraction of it. zeta = 0 is fine for bands that start at 50 m or deeper; for 0-50 m the sea-level
    error is a few cm out of 50 m.
    """
    zw = gi.z_w(h, np.zeros_like(h))  # (N+1, eta, xi), negative down
    lo, hi = zw[:-1], zw[1:]
    out = {}
    for top, bot in BANDS:
        ov = np.clip(np.minimum(hi, -top) - np.maximum(lo, -bot), 0, None)
        out[(top, bot)] = ov * area * mask
    return out, zw


def bmean(field, w):
    """Volume-weighted mean of a (N, eta, xi) field with weights w, ignoring masked / non-finite values."""
    f = np.ma.filled(np.ma.asarray(field, 'f8'), np.nan)
    ok = np.isfinite(f) & (w > 0)
    return float((f[ok] * w[ok]).sum() / w[ok].sum()) if ok.any() else float('nan')


def last_record(ds):
    """Index of the latest record of a restart / history file (restarts hold two records)."""
    for t in ('scrum_time', 'ocean_time', 'time'):
        if t in ds.variables:
            return int(np.argmax(np.asarray(ds[t][:])))
    return -1


def state_bands(path, names, wts, rec=None):
    out = {}
    with Dataset(path) as d:
        r = last_record(d) if rec is None else rec
        for n in names:
            if n in d.variables:
                f = d[n][r]
                out[n] = {f'{t}-{b}': bmean(f, w) for (t, b), w in wts.items()}
    return out


def run_dir(v, m):
    rp = G5 / 'months' / v / m / 'report.json'
    require(rp.is_file(), f'{rp} missing')
    rep = json.loads(rp.read_text())
    return Path(rep['run']), Path(rep['start_from'])


# ------------------------------------------------------------------ Part A + B
def term_groups(names, tracer):
    """Variables named <tracer>_<term> or <term>_<tracer> (case-insensitive)."""
    t = tracer.lower()
    return sorted(n for n in names if n.lower().startswith(t + '_') or n.lower().endswith('_' + t))


def part_ab(h, mask, area, wts, zw):
    res = {}
    listed = False
    for v in VARIANTS:
        for m in MONTHS:
            run, start = run_dir(v, m)
            sec = DAYS[m] * 86400.0
            say(f'\n=== {v} {m}   ({run})')
            # observed change of the band means over the month (restart end minus start)
            s0 = state_bands(start, TRACERS, wts)
            s1 = state_bands(run / 'croco_rst.nc', TRACERS, wts)
            entry = {'observed_change': {}, 'phys': {}, 'bio': {}}
            dia = run / 'croco_dia_avg.nc'
            with Dataset(dia) as d:
                names = list(d.variables)
                if not listed:
                    say(f'croco_dia_avg.nc variables ({len(names)}): {" ".join(names)}')
                nrec = d.dimensions[d[names[-1]].dimensions[0]].size if d[names[-1]].dimensions else 1
                for tr in TRACERS:
                    terms = term_groups(names, tr)
                    if not terms:
                        say(f'  {tr}: no budget terms in {dia.name}')
                        continue
                    if not listed:
                        say(f'  {tr} terms: ' + ', '.join(f'{t} [{getattr(d[t], "units", "?")}] {d[t].dimensions}'
                                                         for t in terms))
                    tb = {}
                    for t in terms:
                        if len(d[t].dimensions) != 4:
                            continue
                        f = d[t][-1]  # the single monthly-mean record
                        tb[t] = {f'{a}-{b}': bmean(f, w) * sec for (a, b), w in wts.items()}
                    entry['phys'][tr] = tb
                    # closure: the rate term against the sum of the others, and against the observed change
                    rate = [t for t in tb if 'rate' in t.lower()]
                    others = [t for t in tb if t not in rate]
                    say(f'  {tr}  (per month = mean rate x {DAYS[m]} d; band means)')
                    hdr = '    ' + f'{"term":<16}' + ''.join(f'{f"{a}-{b}":>13}' for a, b in BANDS)
                    say(hdr)
                    for t in others + rate:
                        say('    ' + f'{t:<16}' + ''.join(f'{tb[t][f"{a}-{b}"]:13.4g}' for a, b in BANDS))
                    say('    ' + f'{"sum(non-rate)":<16}' +
                        ''.join(f'{sum(tb[t][f"{a}-{b}"] for t in others):13.4g}' for a, b in BANDS))
                    if tr in s0 and tr in s1:
                        obs = {k: s1[tr][k] - s0[tr][k] for k in s1[tr]}
                        entry['observed_change'][tr] = obs
                        say('    ' + f'{"observed change":<16}' + ''.join(f'{obs[f"{a}-{b}"]:13.4g}' for a, b in BANDS))
                say(f'  ({nrec} record(s) in {dia.name})')
            dbio = run / 'croco_diabio_avg.nc'
            with Dataset(dbio) as d:
                names = list(d.variables)
                if not listed:
                    say(f'croco_diabio_avg.nc variables ({len(names)}): ' +
                        ' '.join(f'{n}[{getattr(d[n], "units", "?")}]{d[n].dimensions}' for n in names
                                 if d[n].ndim >= 3))
                say(f'  bio terms  (per month = mean x {DAYS[m]} d)')
                say('    ' + f'{"term":<18}' + ''.join(f'{f"{a}-{b}":>13}' for a, b in BANDS))
                N = gi.N
                for n in names:
                    var = d[n]
                    if var.ndim == 4 and var.shape[1] == N:
                        f = var[-1]
                        b = {f'{a}-{c}': bmean(f, w) * sec for (a, c), w in wts.items()}
                        entry['bio'][n] = b
                        say('    ' + f'{n:<18}' + ''.join(f'{b[f"{a}-{c}"]:13.4g}' for a, c in BANDS))
                    elif var.ndim == 4 and var.shape[1] == N + 1:
                        # flux on w levels: value at the interface nearest 300 m and 1000 m, area-weighted
                        f = np.ma.filled(np.ma.asarray(var[-1], 'f8'), np.nan)
                        vals = []
                        for zz in DEEP:
                            k = np.argmin(np.abs(zw + zz), axis=0)
                            ok = mask & (h > zz + 10)
                            g = np.take_along_axis(f, k[None], 0)[0]
                            vals.append(float(np.nansum(g[ok] * area[ok]) / area[ok].sum()) * sec)
                        entry['bio'][n] = {'at300': vals[0], 'at1000': vals[1]}
                        say(f'    {n:<18} w-level, area mean x {DAYS[m]} d: at 300 m {vals[0]:.4g}, at 1000 m {vals[1]:.4g}')
                    elif var.ndim == 3 and var.shape[1:] == mask.shape:
                        f = np.ma.filled(np.ma.asarray(var[-1], 'f8'), np.nan)
                        ok = mask & np.isfinite(f)
                        val = float((f[ok] * area[ok]).sum() / area[ok].sum()) * sec
                        entry['bio'][n] = {'area_mean': val}
                        say(f'    {n:<18} 2-D, area mean x {DAYS[m]} d: {val:.4g}')
            listed = True
            res[f'{v}_{m}'] = entry
    return res


# ------------------------------------------------------------------ Part C
def box_profile(path, names, h, mask, lon, lat, rec=None):
    """Mean profile over the interior box at PROFILE_Z depths (linear in z per column, then averaged)."""
    sel = (mask & (lon >= BOX['lon'][0]) & (lon <= BOX['lon'][1]) & (lat >= BOX['lat'][0]) &
           (lat <= BOX['lat'][1]) & (h > BOX['hmin']))
    zr = gi.z_rho(h, np.zeros_like(h))[:, sel]  # (N, ncol), increasing upward
    out = {}
    with Dataset(path) as d:
        r = last_record(d) if rec is None else rec
        for n in names:
            if n not in d.variables:
                continue
            f = np.ma.filled(np.ma.asarray(d[n][r], 'f8'), np.nan)[:, sel]
            prof = []
            for z in PROFILE_Z:
                col = [np.interp(-z, zr[:, j], f[:, j]) for j in range(f.shape[1]) if -z >= zr[0, j]]
                prof.append(float(np.nanmean(col)) if col else float('nan'))
            out[n] = prof
    return out, int(sel.sum())


def woa_profile(c):
    """WOA23 annual mean of variable c ('o' oxygen, 'n' nitrate) over the box, mmol m-3."""
    files = sorted(gi.SOURCES.glob(f'*/woa23/woa23_{c}00.nc'))
    if not files:
        return None, 'no WOA23 file'
    with Dataset(files[-1]) as d:
        la = np.asarray(d['lat'][:])
        lo = np.asarray(d['lon'][:])
        z = np.asarray(d['depth'][:])
        jj = (la >= BOX['lat'][0]) & (la <= BOX['lat'][1])
        ii = (lo >= BOX['lon'][0]) & (lo <= BOX['lon'][1])
        a = d[f'{c}_an']
        # The G2 download stored (depth, lat, lon) without a time axis; the NCEI originals have (time, ...).
        a = a[0] if a.ndim == 4 else a[:]
        f = np.ma.filled(np.ma.asarray(a, 'f8'), np.nan)[:, jj][:, :, ii]
    prof = np.nanmean(f.reshape(f.shape[0], -1), axis=1) * 1.025  # umol/kg -> mmol m-3
    return [float(np.interp(zz, z, prof, right=np.nan)) for zz in PROFILE_Z], str(files[-1])


def boundary_deep_o2(h, mask):
    """300-1000 m mean of O2 (and NO3) on the south and north boundary rows of the January 2023 boundary file."""
    bry = G4 / 'inputs' / '2023-01'
    files = sorted(bry.glob('croco_bry_npzd_*.nc'))
    if not files:
        return {}
    out = {}
    with Dataset(files[0]) as d:
        for side, j in (('south', 0), ('north', -1)):
            hh = h[j]
            zw = gi.z_w(hh, np.zeros_like(hh))
            ov = np.clip(np.minimum(zw[1:], -DEEP[0]) - np.maximum(zw[:-1], -DEEP[1]), 0, None) * mask[j]
            for n in ('O2', 'NO3', 'temp', 'salt'):
                vn = f'{n}_{side}'
                if vn in d.variables:
                    f = np.ma.filled(np.ma.asarray(d[vn][0], 'f8'), np.nan)
                    ok = np.isfinite(f) & (ov > 0)
                    out[vn] = float((f[ok] * ov[ok]).sum() / ov[ok].sum()) if ok.any() else float('nan')
    out['file'] = str(files[0])
    return out


def part_c(h, mask, lon, lat, wts):
    g3 = Path(json.loads((G4 / 'months' / '2023-01' / 'report.json').read_text())['start_from'])
    jan = Path(json.loads((G4 / 'months' / '2023-01' / 'report.json').read_text())['run']) / 'croco_rst.nc'
    dec = Path(json.loads((G4 / 'months' / '2023-12' / 'report.json').read_text())['run']) / 'croco_rst.nc'
    names = ['O2', 'NO3', 'temp', 'salt']
    states = [('start (Copernicus)', g3), ('G4 end Jan', jan), ('G4 end Dec', dec)]
    say('\n=== Part C: interior box 37.5-39.5E, 21-23N, h>1500 m')
    prof = {}
    for lab, p in states:
        prof[lab], ncol = box_profile(p, names, h, mask, lon, lat)
    say(f'  {ncol} model columns in the box')
    woa = {}
    for n, c in (('O2', 'o'), ('NO3', 'n')):
        woa[n], src = woa_profile(c)
        say(f'  WOA23 {n}: {src}')
    for n in names:
        say(f'\n  {n} profile')
        cols = [lab for lab, _ in states] + (['WOA23 annual'] if woa.get(n) else [])
        say('    ' + f'{"depth":>6}' + ''.join(f'{c:>20}' for c in cols))
        for i, z in enumerate(PROFILE_Z):
            row = [prof[lab].get(n, [np.nan] * len(PROFILE_Z))[i] for lab, _ in states]
            if woa.get(n):
                row.append(woa[n][i])
            say('    ' + f'{z:6d}' + ''.join(f'{x:20.3f}' for x in row))
    say('\n  domain band means (all wet points)')
    bands = {lab: state_bands(p, names, wts) for lab, p in states}
    for n in names:
        say(f'    {n:<5}' + ''.join(f'{f"{a}-{b}":>13}' for a, b in BANDS))
        for lab, _ in states:
            say(f'      {lab:<20}' + ''.join(f'{bands[lab].get(n, {}).get(f"{a}-{b}", np.nan):13.4g}' for a, b in BANDS))
    bd = boundary_deep_o2(h, mask)
    say(f'\n  open-boundary 300-1000 m means, first record of {bd.get("file", "?")}:')
    for k, v in bd.items():
        if k != 'file':
            say(f'    {k:<12} {v:.3f}')
    return {'profiles': prof, 'woa': woa, 'bands': bands, 'boundary': bd, 'depths': PROFILE_Z}


def main():
    require('SLURM_JOB_ID' in os.environ, 'run inside a Slurm job (g5_budget_run.sh submits it)')
    OUT.mkdir(parents=True, exist_ok=True)
    h, mask, area, lon, lat = grid()
    wts, zw = band_weights(h, mask, area)
    say(f'G5 budget analysis, job {os.environ["SLURM_JOB_ID"]}')
    res = {'C': part_c(h, mask, lon, lat, wts)}
    res['AB'] = part_ab(h, mask, area, wts, zw)
    (OUT / 'budget.json').write_text(json.dumps(res, indent=1, default=float))
    (OUT / 'summary.txt').write_text('\n'.join(LINES) + '\n')
    say(f'\nG5_BUDGET_DONE {OUT}/summary.txt')


if __name__ == '__main__':
    main()
