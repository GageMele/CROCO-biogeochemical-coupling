#!/usr/bin/env python3
"""D0 NPZD: oxygen and chlorophyll against the CRG SBE-911 cruise CTD casts.

Observations: CRG2023 (S1-S20, 19-27 May 2023, to ~500 m) and CRG2024 (ST1-ST21, 28 Apr-3 May 2024, to 1000 m),
files VALIDATION/2021_2025_R1/in_situ/CRG_CTD_RAW_R1/crg_ctd/CRG20*_SBE911_Downcasts_PROCESSED.csv, columns
`oxygen` and `fluorescence`, rows with flag == 0 (as the physics matcher crg_ctd_match.py). Cast position: the
median of its scans. Cast clock taken as UTC (as the physics matcher).

Units are not written in the files, so they are inferred from the near-surface oxygen (0-10 m median, where the
Red Sea is near saturation, about 200-215 umol/kg):  < 10  -> ml/l (x 44.66) or mg/l (x 31.25), whichever lands
closer to 205 mmol m-3;  > 100 -> umol/kg (x 1.025) or umol/l (x 1).  The choice and the factor are printed, so
it can be checked. Fluorescence is taken as factory-calibrated chlorophyll (mg m-3); daytime near-surface
fluorescence is reduced by non-photochemical quenching, so the 0-20 m chlorophyll comparison is indicative only.

Model:
  CRG2023  G4 (2023 pilot, cold start Jan 2023) May 2023 daily averages (croco_avg.nc), nearest wet column within
           5 km, the daily record of the cast day, linear in depth.  Also temperature, as a check of the matching
           against the CTD temperature.
  CRG2024  no NPZD run covers 2024 yet: observed profiles only (the deep O2 state to 1000 m is the main point), next
           to the G4 May 2023 model profile at the same stations (a different year: context, not a skill score).

Output, in WORK/D0_NPZD_R1/g6/crg_bio/: summary.txt (units, mean profiles obs vs model at 10-m bins up to 1000 m,
bias / RMSE by depth band, deep-chlorophyll-maximum depth and value per cast) and crg_bio.pdf (profiles).

  python -B g6_crg_bio.py        (inside Slurm; g6_crg_bio_run.sh submits it)
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset, num2date

W = Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1')
sys.path.insert(0, str(W))
import g3_inputs as gi  # noqa: E402

RAW = Path('/ibex/project/c2383/CROCO_SETUP/VALIDATION/2021_2025_R1/in_situ/CRG_CTD_RAW_R1/crg_ctd')
OUT = W / 'g6' / 'crg_bio'
MODEL_MONTH = '2023-05'
BANDS = [(0, 20), (20, 50), (50, 100), (100, 200), (200, 300), (300, 500), (500, 1000)]
BIN = 10
LINES = []


def say(s=''):
    print(s, flush=True)
    LINES.append(s)


def require(ok, msg):
    if not ok:
        raise SystemExit(f'STOP: {msg}')


# ------------------------------------------------------------------ observations
def read_obs():
    parts = []
    files = sorted(RAW.glob('CRG20*_SBE911_Downcasts_PROCESSED.csv'))
    require(files, f'no CRG files in {RAW}')
    for p in files:
        cruise = p.name[:7]
        d = pd.read_csv(p)
        lat = d['latitude'] if 'latitude' in d else d['Latitude']
        lon = d['longitude'] if 'longitude' in d else d['Longitude']
        o = pd.DataFrame(dict(cruise=cruise, station=cruise + ' ' + d['stn'].astype(str),
                              lat=pd.to_numeric(lat, errors='coerce'), lon=pd.to_numeric(lon, errors='coerce'),
                              time=pd.to_datetime(d['date'].astype(str) + ' ' + d['time'].astype(str), utc=True,
                                                  errors='coerce'),
                              depth=pd.to_numeric(d['depth'], errors='coerce'),
                              temp=pd.to_numeric(d['temperature'], errors='coerce'),
                              oxy=pd.to_numeric(d['oxygen'], errors='coerce'),
                              fluo=pd.to_numeric(d['fluorescence'], errors='coerce'), flag=d['flag']))
        say(f'{p.name}: {len(o)} scans, {o.station.nunique()} casts, flag==0: {(o.flag == 0).sum()}')
        parts.append(o)
    O = pd.concat(parts, ignore_index=True)
    O = O[O.flag.eq(0) & O.depth.notna() & (O.depth >= 0) & O.time.notna()]
    pos = O.groupby('station')[['lat', 'lon']].median()
    O = O.drop(columns=['lat', 'lon']).join(pos, on='station')
    return O


def oxygen_units(O):
    out = {}
    for cruise, c in O.groupby('cruise'):
        s = c[(c.depth < 10) & c.oxy.notna()].oxy
        require(len(s) > 0, f'{cruise}: no near-surface oxygen')
        med = float(s.median())
        # Above 100 the file is in umol per kg or per litre; the two differ by only 2.5 % and the surface value
        # cannot tell them apart, so umol/kg (the Sea-Bird SBE 43 processing default) is used for both cruises.
        if med < 10:
            cands = {'ml/l': 44.66, 'mg/l': 31.25}
            unit = min(cands, key=lambda u: abs(med * cands[u] - 205.0))
        else:
            cands, unit = {'umol/kg': 1.025}, 'umol/kg'
        out[cruise] = (unit, cands[unit])
        say(f'{cruise}: near-surface (0-10 m) oxygen median {med:.3f} -> taken as {unit}, x {cands[unit]} -> '
            f'{med * cands[unit]:.1f} mmol m-3; all depths: min {c.oxy.min():.3f} max {c.oxy.max():.3f}; '
            f'fluorescence min {c.fluo.min():.3f} median {c.fluo.median():.3f} max {c.fluo.max():.3f}')
    return out


def binned(O, units):
    O = O.copy()
    O['O2'] = O.oxy * O.cruise.map(lambda c: units[c][1])
    # Fluorescence has spikes (CRG2024: -0.44 to 47) : values outside 0-10 mg m-3 are dropped, and bins use the
    # median of their scans, for O2 too, so single bad scans do not move a bin.
    O['CHLA'] = O.fluo.where((O.fluo >= 0) & (O.fluo <= 10))
    O['zbin'] = (np.floor(O.depth / BIN) * BIN + BIN / 2).astype(float)
    return O.groupby(['cruise', 'station', 'zbin']).agg(
        time=('time', 'first'), lat=('lat', 'first'), lon=('lon', 'first'), O2=('O2', 'median'), CHLA=('CHLA', 'median'),
        temp=('temp', 'median'), n=('O2', 'size')).reset_index()


# ------------------------------------------------------------------ model
def g4_month_run():
    rep = json.loads((W / 'g4' / 'months' / MODEL_MONTH / 'report.json').read_text())
    require((W / 'g4' / 'months' / MODEL_MONTH / 'RUN_OK').is_file(), f'G4 {MODEL_MONTH} did not pass')
    return Path(rep['run'])


def model_at(B):
    """O2, CHLA, temp of the G4 May 2023 daily averages at every observed bin (nearest wet column within 5 km)."""
    with Dataset(gi.GRID) as g:
        lon = np.asarray(g['lon_rho'][:], 'f8')
        lat = np.asarray(g['lat_rho'][:], 'f8')
        h = np.asarray(g['h'][:], 'f8')
        mask = np.asarray(g['mask_rho'][:]) > 0.5
    avg = g4_month_run() / 'croco_avg.nc'
    say(f'model file {avg}')
    with Dataset(avg) as d:
        tv = d['scrum_time'] if 'scrum_time' in d.variables else d['time']
        # CROCO's scrum_time units attribute is not a CF string ("second"): it counts seconds since the model
        # epoch, 2000-01-01 (gi.EPOCH, as in every G3-G6 script). Checked below: the records must fall in the month.
        if 'since' in getattr(tv, 'units', ''):
            tt = num2date(tv[:], tv.units, only_use_cftime_datetimes=False)
            tt = pd.to_datetime([str(x) for x in tt], utc=True)
        else:
            tt = pd.to_datetime([gi.EPOCH + pd.Timedelta(seconds=float(x)) for x in tv[:]], utc=True)
        require(all(x.strftime('%Y-%m') == MODEL_MONTH for x in tt[1:-1]), f'avg record times not in {MODEL_MONTH}: {tt[:3]}')
        say(f'  {len(tt)} daily records {tt[0]} .. {tt[-1]}')
        rows = []
        for st, c in B.groupby('station'):
            x, y = float(c.lon.iloc[0]), float(c.lat.iloc[0])
            dist = np.hypot((lon - x) * 111.0 * np.cos(np.radians(y)), (lat - y) * 111.0)
            dist[~mask] = np.inf
            j, i = np.unravel_index(np.argmin(dist), dist.shape)
            if dist[j, i] > 5.0:
                say(f'  {st}: nearest wet model point {dist[j, i]:.1f} km away: skipped')
                continue
            t = c.time.iloc[0]
            same_month = t.strftime('%Y-%m') == MODEL_MONTH
            r = int(np.argmin(np.abs((tt - t).total_seconds()))) if same_month else None
            recs = [r] if same_month else list(range(len(tt)))      # other year: May mean as context
            zeta = float(np.mean([d['zeta'][k, j, i] for k in recs]))
            z = gi.z_rho(np.array(h[j, i]), np.array(zeta))
            prof = {n: np.mean([np.ma.filled(d[n][k, :, j, i].astype(float), np.nan) for k in recs], axis=0)
                    for n in ('O2', 'CHLA', 'temp')}
            for _, b in c.iterrows():
                zz = -b.zbin
                ok = zz >= z[0]
                rows.append(dict(station=st, zbin=b.zbin, model_dist_km=dist[j, i], model_h=h[j, i],
                                 model_same_day=same_month,
                                 **{f'm_{n}': float(np.interp(zz, z, prof[n])) if ok else np.nan for n in prof}))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ summary and plots
def stats(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan, np.nan, int(ok.sum())
    d = b[ok] - a[ok]
    return float(d.mean()), float(np.sqrt((d ** 2).mean())), int(ok.sum())


def main():
    require('SLURM_JOB_ID' in os.environ, 'run inside Slurm (g6_crg_bio_run.sh submits it)')
    OUT.mkdir(parents=True, exist_ok=True)
    O = read_obs()
    units = oxygen_units(O)
    B = binned(O, units)
    M = model_at(B)
    X = B.merge(M, on=['station', 'zbin'], how='left')
    X.to_csv(OUT / 'crg_bio_bins.csv', index=False)
    for cruise, c in X.groupby('cruise'):
        same = bool(c.model_same_day.fillna(False).any())
        say(f'\n=== {cruise}: {c.station.nunique()} casts, {c.time.min():%Y-%m-%d} to {c.time.max():%Y-%m-%d}, '
            f'deepest bin {c.zbin.max():.0f} m; model = G4 {MODEL_MONTH} ' +
            ('same day' if same else 'MONTHLY MEAN OF A DIFFERENT YEAR (context only)'))
        say(f'  check: CTD temp vs model temp, all bins: bias/RMSE {stats(c.temp.values, c.m_temp.values)[:2]}')
        say(f'  {"band (m)":>10} {"n":>5} {"O2 obs":>8} {"O2 mod":>8} {"bias":>7} {"rmse":>7}   '
            f'{"Chl obs":>8} {"Chl mod":>8} {"bias":>7} {"rmse":>7}')
        for a, b in BANDS:
            s = c[(c.zbin >= a) & (c.zbin < b)]
            if s.empty:
                continue
            bo, ro, n = stats(s.O2.values, s.m_O2.values)
            bc, rc, _ = stats(s.CHLA.values, s.m_CHLA.values)
            say(f'  {f"{a}-{b}":>10} {n:5d} {s.O2.mean():8.1f} {s.m_O2.mean():8.1f} {bo:7.1f} {ro:7.1f}   '
                f'{s.CHLA.mean():8.3f} {s.m_CHLA.mean():8.3f} {bc:7.3f} {rc:7.3f}')
        say('  mean profile (10-m bins):   depth   O2 obs   O2 mod   Chl obs  Chl mod  casts')
        g = c.groupby('zbin').agg(O2=('O2', 'mean'), mO2=('m_O2', 'mean'), C=('CHLA', 'mean'), mC=('m_CHLA', 'mean'),
                                  n=('station', 'nunique'))
        for z, r in g.iterrows():
            if z < 200 and int(z) % 20 != 5 or z >= 200 and int(z) % 50 != 5:
                continue
            say(f'  {z:30.0f} {r.O2:8.1f} {r.mO2:8.1f} {r.C:9.3f} {r.mC:8.3f} {int(r.n):6d}')
        say('  deep chlorophyll maximum per cast (obs depth / value | model depth / value):')
        for st, s in c.groupby('station'):
            s = s[s.zbin < 250]
            if s.CHLA.notna().any() and s.m_CHLA.notna().any():
                io, im = s.CHLA.idxmax(), s.m_CHLA.idxmax()
                say(f'    {st:12s} {s.zbin[io]:5.0f} m {s.CHLA[io]:6.3f} | {s.zbin[im]:5.0f} m {s.m_CHLA[im]:6.3f}')
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        with PdfPages(OUT / 'crg_bio.pdf') as pdf:
            for cruise, c in X.groupby('cruise'):
                fig, ax = plt.subplots(1, 2, figsize=(10, 7), sharey=True)
                for st, s in c.groupby('station'):
                    s = s.sort_values('zbin')
                    ax[0].plot(s.O2, s.zbin, color='0.7', lw=0.7)
                    ax[1].plot(s.CHLA, s.zbin, color='0.7', lw=0.7)
                g = c.groupby('zbin')[['O2', 'm_O2', 'CHLA', 'm_CHLA']].mean()
                ax[0].plot(g.O2, g.index, 'k', lw=2, label='CTD mean (grey: casts)')
                ax[0].plot(g.m_O2, g.index, 'r', lw=2, label=f'G4 {MODEL_MONTH}')
                ax[1].plot(g.CHLA, g.index, 'k', lw=2, label='CTD fluorescence')
                ax[1].plot(g.m_CHLA, g.index, 'r', lw=2, label=f'G4 {MODEL_MONTH}')
                ax[0].set_xlabel('O2 (mmol m-3)')
                ax[1].set_xlabel('chlorophyll (mg m-3)')
                ax[0].set_ylabel('depth (m)')
                ax[0].invert_yaxis()
                for a in ax:
                    a.grid(alpha=0.3)
                    a.legend(fontsize=8)
                same = bool(c.model_same_day.fillna(False).any())
                fig.suptitle(f'{cruise}: CTD vs G4 {MODEL_MONTH}' + ('' if same else ' (different year: context only)'))
                pdf.savefig(fig)
                plt.close(fig)
        say(f'\nplots {OUT / "crg_bio.pdf"}')
    except Exception as exc:
        say(f'plots not made: {type(exc).__name__}: {exc}')
    (OUT / 'summary.txt').write_text('\n'.join(LINES) + '\n')
    say(f'G6_CRG_BIO_DONE {OUT}/summary.txt')


if __name__ == '__main__':
    main()
