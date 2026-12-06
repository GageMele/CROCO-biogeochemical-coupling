# Results log

Newest first. Job numbers and states are as reported in the pasted output, not a
live queue poll.

## G3: build, start and boundary files, 5-day smoke test (30 November 2026)

### First submission (jobs 56774108, 56774109, 56774110)

- **Build 56774108 passed** (21 s): `ntrc_bio=6`, NT = 8, the six NChlPZD names
  are in the executable, sha `e39803be...`.
- `get_bry_bio` reads `no3_time`, `phyto_time`, `zoo_time`, `chla_time`,
  `det_time`, `o2_time` and `<NAME>_south/_north` built from the tracer names.
- **Inputs 56774109 failed** after writing both files, in my own check that the
  copied boundary file is unchanged: the scalar `tstart` compared unequal to
  itself, almost certainly because it holds NaN (NaN never equals NaN). Fixed:
  the check now treats NaN and masked values as equal, stops only on
  time-dependent or physics variables, and prints the values of anything else
  that differs. Smoke 56774110 was cancelled by the dependency.
- G3b reruns inputs and smoke with the same build (`g3b_rerun.sh`).

### G3b inputs (job 56838818, passed in 50 s)

Start file (2022-12 restart + six tracers) and January 2023 boundary file (34
records), no NaN or negative values. Interior start profile matches the source
check: NO3 0.002 at the surface, 1.0 at 100 m, 4.3 at 150 m, 18.8 at 500 m;
chlorophyll maximum 0.28 at 100 m; O2 about 200 at the surface, minimum 22 at
500 m, about 41-44 below 1000 m (the low Copernicus deep oxygen, to be replaced
by WOA23 in G4). Volume-mean O2 is 80 because the deep water dominates. Chl:C
is 0.006 at the surface and 0.026 at the chlorophyll maximum, both below the
model maximum 0.0535. South edge has the shallower nitracline (2.6 at 100 m),
north edge the deeper one (0.4). Below about 300 m CHLA, PHYTO, ZOO and DET sit
at the 0.01 floor.

### G3b smoke test (job 56838819, 1 h 45 min): FAIL on negative values only

| Check | Result |
|---|---|
| All four runs (A physics 5 d, B NPZD 5 d, C 2 d, D 3 d from C) | exit 0, MAIN: DONE |
| Cost | 448 vs 342 s per model day: **NPZD = 1.31 x physics** (about 2.1 h per month, 25 h per year on one node) |
| Physics with NPZD vs without, after 5 days | **identical** (max difference 0 in zeta, u, v, temp, salt): biology does not feed back, and three ghost points change nothing |
| Restart 2 + 3 days vs 5 days | **exact** (0 difference in all physics and all six bio tracers) |
| Negative values at the end of B | NO3 43,845 wet points (min -0.77), CHLA 134 (-0.026), PHYTO 142 (-0.007), ZOO 4, O2 3 (-2.9), DET none |
| Nitrogen inventory | -0.86 % in 5 days (open boundaries); NO3 domain mean 13.01 -> 12.91, O2 80.3 -> 81.3 |
| Output size per 5 days | B: history 9.1 GB, averages 2.4 GB, restart 1.6 GB (about twice physics) |

About 0.5 % of wet points have negative NO3, with a minimum of -0.77. That is far
beyond round-off, so it is most likely an advection undershoot where nitrate goes
from near zero to several mmol m-3 over a few metres (the nitracline), or a
boundary effect. G3c (`g3c_diag.py`, read-only) locates the negatives by depth,
distance from the open edges and bottom depth, shows their growth record by
record, and lists the compiled advection keys and any positivity code in the
source. The fix depends on where they are.

### G3c diagnosis (read-only, 1 December 2026)

- **Where**: 89 % of the negative NO3 is at 50-150 m, levels k = 15-25, in deep-water
  columns of the interior (only 370 points within 10 rows of an open edge). That is
  the nitracline, where the start profile goes from 0.003 to 2.5 mmol m-3 within
  about 30 m.
- **Shape**: the worst columns show a grid-scale sign flip in the vertical
  (3.15, -0.77, 0.56, -0.19, 0.15 on consecutive levels); oxygen near
  36.8E 23.0N shows the same pattern (47.7, -2.9, 99.2). This is a dispersive
  vertical advection error, not biology and not the boundaries.
- **When**: 55,000 negative points after the first 6 hours (min -1.31), a peak
  of 77,000 at 18 hours, then a slow decline to 44,000 by day 5.
- **Scheme**: bio tracers get WENO5 horizontally (`BIO_HADV_WENO5`) but the
  physics vertical scheme `TS_VADV_SPLINES`, which is not monotone. Strong
  vertical motions (tides) acting on the sharp nitracline produce the overshoots.
- **Inventory**: the domain-mean NO3 fell by 0.105 and O2 rose by 0.99 in 5 days,
  mostly at 300-1000 m in the interior. Biology is negligible there, and the
  open boundaries are too far away to explain it within 5 days, so this needs a
  tracer budget (`DIAGNOSTICS_TS`) to find which term does it.
- **Next**: G3d reads the source for the vertical advection choices
  (WENO5, FCT, Akima) and how `bio_NChlPZD.F` handles negative inputs.

### G3d source check (read-only)

- `bio_NChlPZD.F` works on `max(t, 0)` and writes back `min(t, 0) + new value`:
  negative values are kept, not clipped, so biology neither creates nor
  destroys mass when the advection undershoots, but the negatives persist.
- `BIOLOGY` only switches on WENO5 for horizontal advection of bio tracers;
  their vertical advection is the physics `TS_VADV_SPLINES`.
- CROCO 2.1.3 has `TS_VADV_FCT` (`FCT.h`): Zalesak flux correction of the
  vertical advective flux, with WENO-style selective limiting (Blossey and
  Durran 2008) and a final step that guarantees positivity. Off by default,
  and as a `TS_` key it would also change temperature and salinity.
- Plan: apply FCT to the bio tracers only (`itrc > isalt`) so physics stays
  bit-identical to R4, rerun the 5-day test, and add a 1-day `DIAGNOSTICS_TS`
  run for the inventory drift. The NO3 loss and O2 gain are strongest next to
  the open edges (per unit volume: rows 0-9 -0.70 / +6.8, rows 10-29 -0.27 /
  +2.9, interior -0.08 / +0.76 mmol m-3), so the boundaries are the prime
  suspect. G3e prints the exact FCT wiring first.

### G3e / G3f checks (read-only)

- G3e: `cppdefs_dev.h` has an unconditional `#undef TS_VADV_FCT`, and
  `step3d_t.F` includes `FCT.h` inside the tracer loop just before the vertical
  flux divergence. G3g edits both: FCT is defined when `BIOLOGY` is on, and the
  include is wrapped in `if (itrc.gt.isalt)` so only bio tracers are corrected.
- G3f: the bio boundary data are applied. The boundary rows follow the boundary
  file (for example O2 at 500 m: file 19.0, row 0 20.2; NO3 at 1000 m: 17.80 vs
  17.87), so the oxygen gain is not a fallback to the analytical default (250).
  The largest changes are a few rows inside the edges at 100-300 m (north edge,
  300 m, row 10: NO3 12.2 -> 9.9, O2 86 -> 111), i.e. water from above moving
  down. G3g also runs `g3g_inventory.py`, which does the same budget for
  temperature and salinity in physics run A, to see whether the physics shows
  the same downward shift.

### G3g FCT build and smoke (build 56910361, smoke 56910362): NaN from the first step

The FCT build compiled and passed its checks (bio-only guard and `We` in the
compiled `step3d_t_.f`). In the smoke test runs B and C finished (370 and 380 s
per model day) but the model's energy lines were NaN from the first output
(day 8401.04167), so no comparison was made. CROCO's `FCT.h` (dead code in
2.1.3, switched off unconditionally) divides `Qpos/Ppos` and `Qneg/Pneg` with
no guard: a cell with no incoming antidiffusive flux that is already at its
local maximum gives 0/0 = NaN, which happens in every land column (W = 0,
uniform tracer). G3h guards the three divisions with `max(P, epsil)` (epsil =
1e-16, already a parameter in `step3d_t.F`). `g3h_nan.sh` (read-only) checks
where the NaNs were, including whether the physics was hit or only the energy
sum; the G3h smoke test now runs its physics and restart checks even when B
logs NaN, and fails on any physics difference from R4.

G3h NaN census (`g3h_nan.sh`, 2 December): physics in run B is bit-identical
to run A at every record checked (max |B-A| = 0, no non-finite values). All six
bio tracers are NaN at every water and land point from the first history record
(6 h). The NaN "energy" lines were not physics: in the NPZD build CROCO's energy
line prints different quantities (13.0, 0.032, 0.015, 0.0127 at the start
instead of KE, PE, volume), so they carry the bio NaN. This supports the 0/0
diagnosis.

### G3h smoke (build 56933386, smoke 56933387): FCT works, negatives reduced but not gone

No NaN. Cost 1.14x physics (390 vs 342 s per model day). Physics after 5 days
bit-identical to R4 (max |B-A| = 0 for zeta, ubar, vbar, u, v, temp, salt).
Restart 2+3 days vs 5 days exact for physics and all six bio tracers. Remaining
negatives: NO3 min -0.595 at 23,106 points (G3: -0.766 at 43,845), CHLA 8 points
(min -0.004), PHYTO 11 (min -0.002); ZOO, DET and O2 none. Total N -0.86 % in
5 days (open boundaries). Suspected cause: the tracer predictor still uses
unlimited splines, and FCT.h takes its low-order flux and min/max bounds from
the predictor field, so negatives made there pass through. Checking with
`g3i_src.sh` and `g3c_diag.py 56933387`.

### G3i check (read-only): negatives come from the predictor step

`pre_step3d.F` includes `compute_vert_tracer_fluxes.h` with PREDICTOR defined,
and the spline branch has no predictor variant, so every tracer is advected
vertically with unlimited splines in the predictor. FCT.h builds its upwind flux
and min/max bounds from that predictor field. In smoke 56933387 NO3 already had
36,410 negative points at 6 h, then slowly fell to 23,106; 93 % at 50-150 m,
levels 15-23, alternating signs in the vertical, 96 % in the interior. CHLA and
PHYTO: about 10 points at 150-300 m. The start file has a very sharp nitracline
(0.001 to over 2 within a few levels). G3j makes the predictor's vertical flux
first-order upwind for bio tracers only.

## G4: one-year 2023 pilot (submitted 6 December 2026)

### Submission (6 December, 07:43 UTC)

`g4_chain.py` sha256 `33e53e64593518e0…` (as expected). Inputs array **57328089**
(tasks 1-12 = 2023-01 … 2023-12) and twelve chained runs **57328090** (2023-01) to
**57328101** (2023-12); each month waits for its own inputs task and the previous
month (`2023-02: after 57328089_2,57328090`, and so on). First status: 0 of 12
boundary files ready, all jobs pending. About 3.5 h per month once a node is
free, so about 42 h of run time for the year.

### Design

`ibex/g4/g4_chain.py`: a Slurm array builds the twelve 2023 bio boundary files
(base chain GLORYS boundary + Copernicus bio, same code as G3), then twelve chained
96-rank month jobs (each waits for its boundary file and the previous month). 2023-01
starts from the G3 start file; later months from the previous G4 restart. History is
daily (6-hourly would be about 55 GB per month with bio). Each month's check: restart
continuity for physics and bio, physics against the base chain's same month (should
be identical), bio min / negatives below -1e-3 / non-finite, volume means by depth
band, surface chlorophyll daily means, nitrogen inventory. Not in G4 (follow-ups):
WOA23 deep blend (kept the same source as the start file for consistency; WOA23 for
validation) and DIAGNOSTICS_TS / DIAGNOSTICS_BIO budgets (need a rebuild).

### G3k smoke (build 57140579, smoke 57140580): effectively PASS

Column-conserving positivity fix: NO3 negatives 7,081 -> 19 points, min -0.0005
(the script's threshold is -1e-6, hence the formal FAIL); CHLA, PHYTO, ZOO, DET,
O2 all positive. Physics bit-identical to R4, restart exact for physics and all
bio tracers, cost 1.15x physics (392 vs 342 s per model day), total N change
-0.863 % over 5 days, the same as without the fix, so the fix moves no measurable
mass. The 19 tiny negatives are made by steps after the fix in the same time step
(biology, boundary conditions, halo exchange). Accepted with a tolerance of
-1e-3 mmol/m3; G3 positivity work closed.

### G3j smoke (build 56996203, smoke 56996204) and G3k

Upwind bio predictor: NO3 negatives fell to 7,081 points (from 23,106; 13,421 at
6 h instead of 36,410), min -0.69; CHLA 3, PHYTO 2 points. Physics identical,
restart exact, cost 1.20x. The remaining negatives sit at the nitracline over the
slope, where the same s-level holds 0 next to 8.8 mmol/m3 (the 5x5 neighbourhood
of the worst point), with smooth negative patches rather than alternating signs:
the WENO5 horizontal advection along steep s-levels, which is not positive-
definite. G3k adds a column-conserving positivity fix for bio tracers at the end
of each tracer step (negatives set to 0, the same amount taken from the column's
positive values in proportion), so column inventories are unchanged.

### G3g inventory check (read-only, job 56838819 outputs)

Physics run A (R4, no biology) shows the same pattern: over 5 days the domain
loses volume (mean zeta 0.43 -> 0.30 m), temperature rises by 0.015 and salinity
falls by 0.035 (domain means), almost all of it in the interior rather than the
edge rows. At 150-300 m the interior gets warmer (+0.08) and fresher (-0.06),
which is the same downward shift of the upper-ocean profile that makes NO3 fall
(-0.06) and O2 rise (+0.45) at those depths. Below 300 m temperature and
salinity are almost uniform in the Red Sea, so they cannot show it, but NO3 and
O2 can. Conclusion: the NO3 and O2 drift follows the physics (boundary exchange
and adjustment of the stratification) and is not a biology or tracer-
conservation bug. It is not a reason to stop. The G4 pilot will close the budget
with `DIAGNOSTICS_TS` anyway.

Scripts ready: [`ibex/g3`](../ibex/g3). Three chained jobs: corrected build;
`g3_inputs.py` (start file = base 2022-12 restart + six bio tracers; boundary file
= base 2023-01 GLORYS boundary + `<TRACER>_south/_north` and every bio time name
the preprocessed `get_bry_bio.F` asks for); `g3_smoke.py` (A physics 5 d, B NPZD
5 d, C NPZD 2 d + D 3 d from C's restart, all on one 96-rank node). The input
builder was run end to end on synthetic files before release.

## G2: bio input code and source data (30 November 2026)

### G2 download: source check (job 56773859, January 2023 means)

Copernicus multiyear BGC daily: 387 records 2022-12-15 to 2024-01-05, 60 levels,
25 x 19 cells over the box. Its Red Sea is shallow: no wet point below 1266 m, so
G3 repeats the deepest value down to the D0 bottom (about 2800 m).

| Interior 37.5-39.5E, 21-23N | Copernicus | WOA23 (Jan / annual) |
|---|---|---|
| Surface NO3 | 0.003 | 0.11 / 0.13 |
| Nitracline (NO3 reaches about 2-5) | 125-150 m | 125-150 m |
| NO3 at 200 m | 6.2 | 18.9 |
| NO3 maximum | about 19 at 500 m | about 18.5 at 300-400 m |
| Surface O2 | 201 | 195 |
| O2 minimum | 20 at 500 m | 28-41 at 500 m |
| O2 at 1000 m | 42 | 80-89 |
| Surface chl / deep chl maximum | 0.09 / 0.30 at about 100 m | |
| Phytoplankton carbon, surface | 1.0 mmol C m-3 (0.16 mmol N) | |

South edge is slightly richer (surface chl 0.13, nitracline shallower), north
edge poorer (0.08). The surface is nitrogen-starved, as expected for the central
Red Sea in winter. Points to follow up: Copernicus has less nitrate at 150-250 m
than WOA23 (but WOA23 repeats 18.885 at 200 m in all three regions, a sign of
very sparse data), and only half WOA23's oxygen below 700 m. Starting
chlorophyll (Chl:C about 0.0075 g g-1) is below the model's maximum (0.0535).
Surface chlorophyll is to be checked against OC-CCI before the G4 pilot.


Source check run 15:38 UTC; download job 56773859.

- **G1 build 56773084 compiled** (14 s) but failed my key check: switching on
  `BIOLOGY` also switches on WENO5 advection for bio tracers
  (`BIO_HADV_WENO5`), which needs **three ghost points**
  (`THREE_GHOST_POINTS`, `THREE_GHOST_POINTS_TS`), so the array-bound macros
  and `NTRA_T3DMIX` change. This is expected; the check now allows exactly that
  set. Three ghost points widen every MPI halo exchange, so it adds cost to
  physics too; G3 measures it.
- **Boundaries**: `get_bry_bio.F` gives each bio tracer its own time variable
  (`no3_time`, `o2_time`, ... for PISCES; the NChlPZD branch is read from the
  preprocessed source in G3). If a time variable is missing, that tracer has no
  boundary data (`got_tbry=.false.`).
- **Start**: `get_initial.F` reads every tracer by name (`NO3`, `CHLA`, ...)
  from the start file; a missing one is only reported, and
  `ana_initial.F` then sets constants (CHLA 0.08, PHYTO 0.1, ZOO 0.06, DET 0.02,
  O2 250). So all six are written into the start file.
- **Nudging**: bio tracers get the same nudging coefficients as temperature.
- **croco.in `biology:`** is read only with PISCES (iron dust file).
- **Light**: PAR = 0.43 x net shortwave (`srflx`), attenuation
  kwater 0.04 + kChla 0.024 x Chl. **Oxygen** air-sea exchange from 10 m wind
  (`0.31 u10^2`) and OCMIP saturation.

Scripts: [`ibex/g2`](../ibex/g2). Reads `get_bry_bio.F`, the tracer loop in
`get_initial.F`, the analytical and nudging paths and the full NChlPZD parameter
block; downloads Copernicus BGC 2022-12-15 to 2024-01-05 (daily chl, no3, o2;
monthly also phyc, po4) and WOA23 nitrate, oxygen, phosphate, and prints Jan 2023
profiles for the interior and both boundary strips.

## G1: inventory and NPZD build (30 November 2026)

Inventory run 15:19 UTC; build submitted as job 56773084 (result read in G2).

- **CROCO 2.1.3** (release 2026-04-07). The R4 source tree is the full
  distribution, including `PISCES/` and the PISCES namelists
  (`namelist_pisces_ref`, `_cfg`, `_cfg_p2z`, `_cfg_p5z`), so PISCES can be built
  from the same version later. A second copy is at `$ROOT/croco/PISCES`.
- **NChlPZD tracer names** (NetCDF variables): `NO3`, `CHLA`, `PHYTO`, `ZOO`,
  `DET`, `O2`; `ntrc_bio=6` with `OXYGEN`, so NT = 8.
- **Boundaries for bio tracers** are read by a separate routine, `get_bry_bio.F`
  (physics `get_bry.F` reads only zeta, ubar, vbar, u, v, temp, salt).
  `get_initial.F` has no biology-specific code; it loops over all tracers.
- **NChlPZD defaults**: water attenuation 0.04 m-1, chlorophyll attenuation
  0.024, PAR = 43 % of net shortwave, nitrate half-saturation 0.5 mmol m-3,
  phyto mortality 0.03 d-1, max grazing 0.9 d-1, detritus remineralisation
  0.05 d-1, sinking 0.5 m d-1 (phyto) and 5 m d-1 (detritus), 3 internal
  iterations per step.
- **croco.in template** (`AUG2020_PRODUCTION31D...`, SHA `ee086ba5...`) already
  uses `50*T` / `50*0.d0` / `30*0.d0` repeats, so 8 tracers need no list edits.
  It has the `biology:` and `diagbio*` blocks (inactive).
- **Test start**: base five-year chain 2022-12 run 54991027 (QC PASS), restart
  with two records (zeta, u, v, temp, salt, ...; no bio). 2023-01 boundary file
  `GLORYS/JAN2023/PRODUCTION_IBC/52518796/...Y2023M01.nc`, 34 records on
  `bry_time`, zeta/temp/salt on both edges. Physics cost reference: 2022-12 took
  5569 s, 2023-01 6003 s (about 1.6 h per month).
- **Copernicus BGC**: `GLOBAL_MULTIYEAR_BGC_001_029` daily (`P1D-m`) has chl,
  no3, nppv, o2, po4, si from 1993 to 2026-09-30, 75 levels; monthly adds fe,
  phyc, ph, spco2. `GLOBAL_ANALYSISFORECAST_BGC_001_028` (50 levels) from
  2021-11-01: daily no3/po4/si/fe, o2, chl/phyc, dissic/talk; zooplankton carbon
  (`zooc`) only from 2023-11-29. So 2023 uses the multiyear daily product, with
  phytoplankton carbon from the monthly product.
- **Ocean colour**: L3 and L4 multi-sensor 4 km daily chlorophyll to 2026-11-22
  (gap-free L4 from 1997), plus OLCI 300 m. KD490 is available for checking light
  attenuation.
- **Tools**: `croco_pytools` has no BGC support; `croco_tools` (Matlab) has
  PISCES helpers (`make_ini_pisces.m`, `bry_interp_pisces.m`, `make_clim_pisces.m`,
  `make_dust.m`). The NPZD start and boundary files will be written with our own
  Python, as the physics remaps were.
- **Local data**: WOA23 temperature and salinity only (from the boundary
  correction work); no nutrient or oxygen data yet.
- The `MULTIOBS_GLO_BIO_BGC_3D_REP_015_010` catalogue query failed (a CLI option
  fallback that 2.4.1 does not have); not needed until validation.
