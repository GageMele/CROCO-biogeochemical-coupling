# Results log

Newest first. Job numbers and states are as reported in the pasted output, not a
live queue poll.

## G2: bio input code and source data (30 November 2026)

Scripts ready: [`ibex/g2`](../ibex/g2). Reads `get_bry_bio.F`, the tracer loop in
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
