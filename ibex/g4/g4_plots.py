#!/usr/bin/env python3
"""D0 NPZD G4: figures for the months of the 2023 pilot that have passed.

  python -B g4_plots.py            (inside Slurm; g4_plots_run.sh submits it)

Reads g4/months/<month>/report.json + RUN_OK for each passed month, then the run's daily history (croco_his.nc)
and daily averages (croco_avg.nc). Per month the reduced numbers are cached in g4/plots/cache/<month>.npz, so a
later rerun (more months done) only reads the new months.

Output in g4/plots/: one PNG per figure, all figures in g4_plots.pdf, and summary.txt.
  00_locator           bathymetry with the two section lines
  01_timeseries        daily surface and depth-band volume means, nitrogen inventory
  02_hovmoller_depth   horizontal-mean profile against time, per tracer
  03_hovmoller_lat     surface value averaged across the basin, latitude against time
  04_maps_<var>        monthly-mean surface maps (from the daily averages)
  05_dcm_depth/value   depth and value of the chlorophyll maximum (monthly mean)
  06_profiles          horizontal-mean profiles: start and each month end
  07_axis_<var>        along-axis section (deepest point of each grid row), start and each month end
  08_22N_<var>         cross-basin section at 22 N, start and each month end
"""
import json
import os
import sys
import warnings
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
BASE_HOME = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1')
sys.path.insert(0, str(BASE_HOME))
sys.path.insert(0, str(W))
import spinup_chain as sc  # noqa: E402
import g3_inputs as gi  # noqa: E402

G4 = W / 'g4'
OUT = G4 / 'plots'
CACHE = OUT / 'cache'
CACHE_VERSION = 1
MONTHS = [f'2023-{m:02d}' for m in range(1, 13)]
BIO = ['NO3', 'CHLA', 'PHYTO', 'ZOO', 'DET', 'O2']
VARS = BIO + ['temp']
UNITS = dict(gi.UNITS, temp='deg C')
EDGES = np.array([0, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 120, 140, 160, 180, 200, 250, 300, 350,
                  400, 500, 600, 700, 800, 1000, 1200, 1500, 2000, 3000, 6000], 'f8')
BANDS = [(0, 50), (50, 150), (150, 300), (300, 1000), (1000, 6000)]
SEC_DEPTH = {'NO3': 1500, 'O2': 1500, 'temp': 1500, 'CHLA': 250, 'PHYTO': 250, 'ZOO': 250, 'DET': 400}
CMAP = {'NO3': 'viridis', 'CHLA': 'YlGn', 'PHYTO': 'YlGn', 'ZOO': 'PuBu', 'DET': 'copper_r', 'O2': 'plasma',
        'temp': 'RdYlBu_r'}
LOG = {'CHLA', 'PHYTO', 'ZOO'}
EPOCH = datetime(2000, 1, 1)


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


def passed_months():
    out = []
    for m in MONTHS:
        node = G4 / 'months' / m
        if (node / 'RUN_OK').is_file():
            out.append((m, Path(json.loads((node / 'report.json').read_text())['run'])))
    return out


def clock(d):
    for name in ('time', 'scrum_time', 'ocean_time'):
        if name in d.variables:
            return np.array([EPOCH + timedelta(seconds=float(s)) for s in sc.clock_seconds(d[name])])
    raise SystemExit('STOP: no time variable')


def field(d, name, rec, level=None):
    v = d[name][rec] if level is None else d[name][rec, level]
    return np.ma.filled(np.ma.asarray(v).astype('f8'), np.nan)


# ------------------------------------------------------------------ geometry
class Grid:
    def __init__(self):
        from netCDF4 import Dataset
        with Dataset(gi.GRID) as g:
            self.h = np.asarray(g['h'][:], 'f8')
            self.mask = np.asarray(g['mask_rho'][:]) > 0.5
            self.lon = np.asarray(g['lon_rho'][:], 'f8')
            self.lat = np.asarray(g['lat_rho'][:], 'f8')
            self.area = 1.0 / (np.asarray(g['pm'][:], 'f8') * np.asarray(g['pn'][:], 'f8'))
        self.row_lat = np.array([np.mean(r) for r in self.lat])
        self.wet_rows = self.mask.any(axis=1)
        # along-axis path: deepest wet point of each row, smoothed (running median), kept on wet points
        jj = np.where(self.wet_rows)[0]
        ii = np.array([int(np.argmax(np.where(self.mask[j], self.h[j], -1))) for j in jj])
        sm = np.array([int(np.median(ii[max(0, k - 7):k + 8])) for k in range(len(ii))])
        for k, j in enumerate(jj):
            if not self.mask[j, sm[k]]:
                sm[k] = ii[k]
        self.axis = (jj, sm)
        j22 = int(np.argmin(np.abs(self.row_lat - 22.0)))
        self.cross = (np.full(self.h.shape[1], j22), np.arange(self.h.shape[1]))
        self.j22 = j22


def depth_bins(grid, zeta):
    """Bin index (wet cells only) and cell volume for one record."""
    dep = -gi.z_rho(grid.h, zeta)
    vol = np.diff(gi.z_w(grid.h, zeta), axis=0) * grid.area[None]
    wet = np.broadcast_to(grid.mask[None], dep.shape)
    idx = np.clip(np.digitize(dep[wet], EDGES) - 1, 0, len(EDGES) - 2)
    return wet, idx, vol[wet], dep[wet]


# ------------------------------------------------------------------ reduce one month
def reduce_month(grid, month, run):
    from netCDF4 import Dataset
    nb = len(EDGES) - 1
    res = {'run': str(run), 'version': CACHE_VERSION}
    with Dataset(run / 'croco_his.nc') as d:
        t = clock(d)
        n = len(t)
        prof = {v: np.full((n, nb), np.nan) for v in VARS}
        band = {v: np.full((n, len(BANDS)), np.nan) for v in VARS}
        ninv = np.full(n, np.nan)
        for r in range(n):
            zeta = np.where(grid.mask, field(d, 'zeta', r), 0.0)
            zeta = np.nan_to_num(zeta)
            wet, idx, vol, dep = depth_bins(grid, zeta)
            vsum = np.bincount(idx, vol, nb)
            bidx = np.full(dep.shape, -1)
            for b, (lo, hi) in enumerate(BANDS):
                bidx[(dep >= lo) & (dep < hi)] = b
            ok = bidx >= 0
            bvol = np.bincount(bidx[ok], vol[ok], len(BANDS))
            nsum = 0.0
            for v in VARS:
                a = field(d, v, r)[wet]
                a = np.where(np.isfinite(a), a, 0.0)
                with np.errstate(invalid='ignore', divide='ignore'):
                    prof[v][r] = np.bincount(idx, a * vol, nb) / vsum
                    band[v][r] = np.bincount(bidx[ok], (a * vol)[ok], len(BANDS)) / bvol
                if v in ('NO3', 'PHYTO', 'ZOO', 'DET'):
                    nsum += float(np.sum(a * vol))
            ninv[r] = nsum / 1000.0
            if r in (0, n - 1):
                tag = 'first' if r == 0 else 'last'
                res[f'zeta_{tag}'] = zeta
                for v in VARS:
                    a = field(d, v, r)
                    for s, (sj, si) in (('axis', grid.axis), ('cross', grid.cross)):
                        res[f'sec_{s}_{v}_{tag}'] = a[:, sj, si]
            print(f'  {month} his {r + 1}/{n}', flush=True)
        res.update(his_time=np.array([(x - EPOCH).total_seconds() for x in t]), ninv=ninv)
        for v in VARS:
            res[f'prof_{v}'] = prof[v]
            res[f'band_{v}'] = band[v]
    with Dataset(run / 'croco_avg.nc') as d:
        t = clock(d)
        n = len(t)
        surf = {v: np.full(n, np.nan) for v in VARS}
        lat = {v: np.full((n, grid.h.shape[0]), np.nan) for v in VARS}
        msum = {v: np.zeros(grid.h.shape) for v in VARS}
        chl3 = np.zeros((len(gi.S_RHO),) + grid.h.shape)
        for r in range(n):
            for v in VARS:
                a = np.where(grid.mask, field(d, v, r, -1), np.nan)
                surf[v][r] = np.nanmean(a)
                with np.errstate(invalid='ignore'):
                    lat[v][r] = np.nanmean(a, axis=1)
                msum[v] += np.nan_to_num(a)
            chl3 += np.nan_to_num(field(d, 'CHLA', r))
            print(f'  {month} avg {r + 1}/{n}', flush=True)
        res['avg_time'] = np.array([(x - EPOCH).total_seconds() for x in t])
        for v in VARS:
            res[f'surf_{v}'] = surf[v]
            res[f'lat_{v}'] = lat[v]
            res[f'map_{v}'] = np.where(grid.mask, msum[v] / n, np.nan)
        chl3 /= n
        z = -gi.z_rho(grid.h, np.zeros_like(grid.h))
        k = np.argmax(chl3, axis=0)
        res['dcm_depth'] = np.where(grid.mask, np.take_along_axis(z, k[None], 0)[0], np.nan)
        res['dcm_value'] = np.where(grid.mask, chl3.max(axis=0), np.nan)
    return res


def load(grid, month, run):
    f = CACHE / f'{month}.npz'
    if f.is_file():
        c = dict(np.load(f, allow_pickle=False))
        if str(c.get('run')) == str(run) and int(c.get('version', 0)) == CACHE_VERSION:
            print(f'{month}: cached', flush=True)
            return c
    print(f'{month}: reading {run}', flush=True)
    res = reduce_month(grid, month, run)
    np.savez_compressed(f, **res)
    return dict(np.load(f, allow_pickle=False))


# ------------------------------------------------------------------ plotting helpers
def dates(sec):
    return np.array([EPOCH + timedelta(seconds=float(s)) for s in sec])


def series(data, tkey, key):
    """Concatenate one quantity over the months, dropping repeated times (month end = next month's start)."""
    t = np.concatenate([c[tkey] for c in data])
    a = np.concatenate([c[key] for c in data])
    keep = np.r_[True, np.diff(t) > 0]
    return dates(t[keep]), a[keep]


def levels(v, arrays):
    vals = np.concatenate([np.ravel(a)[np.isfinite(np.ravel(a))] for a in arrays])
    lo, hi = np.percentile(vals, [1, 99]) if vals.size else (0, 1)
    if v in LOG:
        lo = max(lo, hi * 1e-3, 1e-4)
        return np.geomspace(lo, max(hi, lo * 1.01), 22)
    if hi <= lo:
        hi = lo + 1e-6
    return np.linspace(lo, hi, 22)


def norm(v, lev):
    import matplotlib.colors as mc
    return mc.LogNorm(lev[0], lev[-1]) if v in LOG else mc.Normalize(lev[0], lev[-1])


def panel_grid(n, w=4.2, hgt=3.6):
    import matplotlib.pyplot as plt
    nc = min(4, n)
    nr = int(np.ceil(n / nc))
    fig, ax = plt.subplots(nr, nc, figsize=(w * nc + 1.2, hgt * nr + 0.8), squeeze=False, constrained_layout=True)
    for a in ax.ravel()[n:]:
        a.set_visible(False)
    return fig, ax.ravel()[:n]


def save(fig, name, pdf):
    import matplotlib.pyplot as plt
    fig.savefig(OUT / f'{name}.png', dpi=110)
    pdf.savefig(fig)
    plt.close(fig)
    print(f'  wrote {name}.png', flush=True)


# ------------------------------------------------------------------ figures
def fig_locator(grid, pdf):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 6.5), constrained_layout=True)
    pc = ax.pcolormesh(grid.lon, grid.lat, np.where(grid.mask, grid.h, np.nan), cmap='Blues', shading='auto',
                       rasterized=True)
    ax.set_facecolor('0.75')
    fig.colorbar(pc, ax=ax, label='depth (m)')
    jj, ii = grid.axis
    ax.plot(grid.lon[jj, ii], grid.lat[jj, ii], 'r-', lw=1.5, label='along-axis section')
    ax.plot(grid.lon[grid.j22], grid.lat[grid.j22], 'k--', lw=1.2, label=f'section at {grid.row_lat[grid.j22]:.2f} N')
    ax.set_aspect(1 / np.cos(np.radians(22)))
    ax.legend(loc='upper right')
    ax.set_title('D0 grid: bathymetry and section lines')
    save(fig, '00_locator', pdf)


def fig_timeseries(data, pdf):
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    fig, ax = plt.subplots(3, 3, figsize=(16, 11), constrained_layout=True)
    ax = ax.ravel()
    for k, v in enumerate(BIO):
        a = ax[k]
        th, band = series(data, 'his_time', f'band_{v}')
        td, surf = series(data, 'avg_time', f'surf_{v}')
        for b, (lo, hi) in enumerate(BANDS):
            a.plot(th, band[:, b], lw=1.3, label=f'{lo}-{hi if hi < 6000 else "bottom"} m')
        a.plot(td, surf, 'k', lw=0.9, alpha=0.7, label='surface (daily avg)')
        if v in LOG:
            a.set_yscale('log')
        a.set_title(f'{v} ({UNITS[v]})')
        if k == 0:
            a.legend(fontsize=7)
    th, ninv = series(data, 'his_time', 'ninv')
    ax[6].plot(th, 100 * (ninv / ninv[0] - 1), 'k')
    ax[6].set_title('total nitrogen (NO3+PHYTO+ZOO+DET), % change from start')
    td, st = series(data, 'avg_time', 'surf_temp')
    ax[7].plot(td, st, 'r', label='surface (daily avg)')
    th, tb = series(data, 'his_time', 'band_temp')
    for b, (lo, hi) in enumerate(BANDS[:3]):
        ax[7].plot(th, tb[:, b], lw=1, label=f'{lo}-{hi} m')
    ax[7].legend(fontsize=7)
    ax[7].set_title('temperature (deg C)')
    td, sc_ = series(data, 'avg_time', 'surf_CHLA')
    ax[8].plot(td, sc_, 'g')
    ax[8].set_title('surface CHLA domain mean, daily (mg m-3)')
    for a in ax:
        loc = mdates.AutoDateLocator()
        a.xaxis.set_major_locator(loc)
        a.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
        a.grid(alpha=0.3)
    fig.suptitle('G4 2023: domain means (volume-weighted by depth band; surface from daily averages)')
    save(fig, '01_timeseries', pdf)


def fig_hov_depth(data, pdf):
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    zc = 0.5 * (EDGES[:-1] + EDGES[1:])
    fig, ax = plt.subplots(len(VARS), 1, figsize=(14, 3.0 * len(VARS)), constrained_layout=True)
    for a, v in zip(ax, VARS):
        th, p = series(data, 'his_time', f'prof_{v}')
        th = mdates.date2num(th)
        keep = np.isfinite(p).any(axis=0) & (zc <= SEC_DEPTH[v])
        lev = levels(v, [p[:, keep]])
        cf = a.contourf(th, zc[keep], p[:, keep].T, levels=lev, cmap=CMAP[v], norm=norm(v, lev), extend='both')
        a.set_ylim(min(SEC_DEPTH[v], zc[keep].max()), 0)
        a.set_ylabel('depth (m)')
        a.set_title(f'{v}: horizontal-mean profile ({UNITS[v]})')
        a.xaxis_date()
        a.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
        fig.colorbar(cf, ax=a, format='%.3g')
    save(fig, '02_hovmoller_depth', pdf)


def fig_hov_lat(grid, data, pdf):
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    rows = grid.wet_rows
    fig, ax = plt.subplots(len(VARS), 1, figsize=(14, 2.8 * len(VARS)), constrained_layout=True)
    for a, v in zip(ax, VARS):
        td, p = series(data, 'avg_time', f'lat_{v}')
        td = mdates.date2num(td)
        p = p[:, rows]
        lev = levels(v, [p])
        cf = a.contourf(td, grid.row_lat[rows], p.T, levels=lev, cmap=CMAP[v], norm=norm(v, lev), extend='both')
        a.set_ylabel('latitude')
        a.set_title(f'surface {v}, mean across the basin ({UNITS[v]})')
        a.xaxis_date()
        a.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
        fig.colorbar(cf, ax=a, format='%.3g')
    save(fig, '03_hovmoller_lat', pdf)


def fig_maps(grid, months, data, pdf):
    for v in VARS:
        arrays = [c[f'map_{v}'] for c in data]
        lev = levels(v, arrays)
        fig, ax = panel_grid(len(data), 3.6, 3.6)
        for a, m, arr in zip(ax, months, arrays):
            pc = a.pcolormesh(grid.lon, grid.lat, arr, cmap=CMAP[v], norm=norm(v, lev), shading='auto', rasterized=True)
            a.set_facecolor('0.75')
            a.set_aspect(1 / np.cos(np.radians(22)))
            a.set_title(f'{m}  mean {np.nanmean(arr):.3g}')
        fig.colorbar(pc, ax=list(ax), shrink=0.8, label=f'{v} ({UNITS[v]})', extend='both')
        fig.suptitle(f'surface {v}, monthly mean of the daily averages')
        save(fig, f'04_maps_{v}', pdf)


def fig_dcm(grid, months, data, pdf):
    import matplotlib.colors as mc
    lev = levels('CHLA', [c['dcm_value'] for c in data])
    for key, title, kw, lab in (
            ('dcm_depth', 'depth of the chlorophyll maximum', dict(cmap='viridis_r', vmin=0, vmax=150),
             'depth of CHLA maximum (m)'),
            ('dcm_value', 'value of the chlorophyll maximum', dict(cmap='YlGn', norm=mc.LogNorm(lev[0], lev[-1])),
             'CHLA maximum (mg m-3)')):
        fig, ax = panel_grid(len(data), 3.6, 3.6)
        for a, m, c in zip(ax, months, data):
            pc = a.pcolormesh(grid.lon, grid.lat, c[key], shading='auto', rasterized=True, **kw)
            a.set_facecolor('0.75')
            a.set_aspect(1 / np.cos(np.radians(22)))
            a.set_title(f'{m}  median {np.nanmedian(c[key]):.3g}')
        fig.colorbar(pc, ax=list(ax), shrink=0.8, label=lab, extend='both')
        fig.suptitle(f'{title}, from the monthly-mean CHLA')
        save(fig, f'05_{key}', pdf)


def fig_profiles(months, data, pdf):
    import matplotlib.pyplot as plt
    zc = 0.5 * (EDGES[:-1] + EDGES[1:])
    fig, ax = plt.subplots(1, len(VARS), figsize=(3.0 * len(VARS), 6.5), constrained_layout=True)
    cmap = plt.get_cmap('turbo')
    for a, v in zip(ax, VARS):
        p0 = data[0][f'prof_{v}'][0]
        a.plot(p0, zc, 'k--', lw=1.5, label='start (1 Jan)')
        for k, (m, c) in enumerate(zip(months, data)):
            a.plot(c[f'prof_{v}'][-1], zc, color=cmap(0.1 + 0.85 * k / max(1, len(data) - 1)), lw=1.2,
                   label=f'end {m}')
        a.set_ylim(SEC_DEPTH[v], 0)
        if v in LOG:
            a.set_xscale('log')
        a.set_title(f'{v}\n({UNITS[v]})', fontsize=9)
        a.grid(alpha=0.3)
    ax[0].set_ylabel('depth (m)')
    ax[0].legend(fontsize=7)
    fig.suptitle('horizontal-mean profiles at the start and at each month end')
    save(fig, '06_profiles', pdf)


def fig_sections(grid, months, data, pdf):
    import matplotlib.pyplot as plt
    states = [('start 1 Jan', data[0], 'first')] + [(f'end {m}', c, 'last') for m, c in zip(months, data)]
    for s, (sj, si), xcoord, tag, label in (
            ('axis', grid.axis, grid.lat[grid.axis], '07_axis', 'latitude (along-axis, deepest point per row)'),
            ('cross', grid.cross, grid.lon[grid.cross], '08_22N', f'longitude (row at {grid.row_lat[grid.j22]:.2f} N)')):
        wet = grid.mask[sj, si]
        hs = grid.h[sj, si]
        for v in VARS:
            secs = [c[f'sec_{s}_{v}_{t}'] for _, c, t in states]
            zs = [gi.z_rho(hs, np.where(wet, c[f'zeta_{t}'][sj, si], 0.0)) for _, c, t in states]
            vis = [np.where(wet[None] & (-z <= SEC_DEPTH[v] * 1.05), a, np.nan) for a, z in zip(secs, zs)]
            lev = levels(v, vis)
            fig, ax = panel_grid(len(states), 4.4, 3.2)
            for a, (name, _, _), sec, z in zip(ax, states, secs, zs):
                x = np.broadcast_to(xcoord[None], z.shape)
                cf = a.contourf(x, -z, np.ma.masked_invalid(np.where(wet[None], sec, np.nan)), levels=lev,
                                cmap=CMAP[v], norm=norm(v, lev), extend='both')
                a.fill_between(xcoord, np.where(wet, hs, 0), SEC_DEPTH[v] * 1.1, color='0.6', step='mid')
                a.set_ylim(min(SEC_DEPTH[v], hs[wet].max()), 0)
                a.set_title(name)
            ax[0].set_ylabel('depth (m)')
            fig.colorbar(cf, ax=list(ax), shrink=0.8, label=f'{v} ({UNITS[v]})', format='%.3g')
            fig.supxlabel(label)
            fig.suptitle(f'{v}: {"along-axis" if s == "axis" else "cross-basin"} section')
            save(fig, f'{tag}_{v}', pdf)


def summary(months, data):
    lines = ['G4 plots summary: volume means by depth band at each month end (mmol m-3; CHLA mg m-3; temp deg C)',
             f'{"month":8} {"var":6} ' + ' '.join(f'{f"{lo}-{hi}m":>11}' for lo, hi in BANDS) + f' {"surf mean":>10}']
    for m, c in zip(['start'] + months, [data[0]] + data):
        for v in VARS:
            b = c[f'band_{v}'][0 if m == 'start' else -1]
            s = c[f'surf_{v}'][0 if m == 'start' else -1]
            lines.append(f'{m:8} {v:6} ' + ' '.join(f'{x:11.4g}' for x in b) + f' {s:10.4g}')
    for m, c in zip(months, data):
        lines.append(f'{m}: N inventory {c["ninv"][0]:.4g} -> {c["ninv"][-1]:.4g} mol; median DCM depth '
                     f'{np.nanmedian(c["dcm_depth"]):.0f} m; surface CHLA monthly mean {np.nanmean(c["map_CHLA"]):.4f}')
    text = '\n'.join(lines)
    (OUT / 'summary.txt').write_text(text + '\n')
    print(text)


def main():
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm (g4_plots_run.sh submits it)')
    warnings.filterwarnings('ignore', category=RuntimeWarning)
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib.backends.backend_pdf import PdfPages
    OUT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(exist_ok=True)
    done = passed_months()
    require(done, 'no month has passed yet')
    print('months: ' + ', '.join(m for m, _ in done), flush=True)
    grid = Grid()
    months = [m for m, _ in done]
    data = [load(grid, m, r) for m, r in done]
    with PdfPages(OUT / 'g4_plots.pdf') as pdf:
        fig_locator(grid, pdf)
        fig_timeseries(data, pdf)
        fig_hov_depth(data, pdf)
        fig_hov_lat(grid, data, pdf)
        fig_maps(grid, months, data, pdf)
        fig_dcm(grid, months, data, pdf)
        fig_profiles(months, data, pdf)
        fig_sections(grid, months, data, pdf)
    summary(months, data)
    mb = (OUT / 'g4_plots.pdf').stat().st_size / 2**20
    print(f'G4_PLOTS_DONE {len(months)} months, {OUT / "g4_plots.pdf"} ({mb:.1f} MB)')


if __name__ == '__main__':
    main()
