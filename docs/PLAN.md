# Plan: biogeochemistry in the D0 Red Sea parent

Started 30 November 2026. Goal: add a simple NPZD model to the D0 parent first,
learn what biology costs and needs in this setup, then move to PISCES.

D0 is the full-width central Red Sea parent (35.2-40.75°E, 20-24°N, 576 × 448
interior points at about 1 km, 32 levels, open north and south boundaries, GLORYS
boundaries, ERA5 online bulk fluxes, TPXO tides, R4 executable on 96 ranks). Its
setup is documented in [croco-parent-D0](https://github.com/GageMele/croco-parent-D0)
and the general workflow in [croco-skeleton](https://github.com/GageMele/croco-skeleton).
The physics reference runs are never changed: biology is a separate executable,
separate run folders and separate restarts.

## Which NPZD

CROCO ships three NPZD-type models and PISCES. The first choice is
**`BIO_NChlPZD` with `OXYGEN`** (6 tracers: nitrate, chlorophyll, phytoplankton,
zooplankton, detritus, oxygen). Reasons:

- It is the simplest model in CROCO and the default the official docs show under
  `BIOLOGY`, so it is the best tested.
- Chlorophyll is a separate tracer, so the model can be compared directly with
  ocean-colour chlorophyll and with fluorescence profiles.
- Oxygen lets us check the Red Sea oxygen minimum layer (roughly 300-600 m),
  which is a strong test of the remineralisation and of the deep circulation.
- Its inputs map cleanly onto the Copernicus global biogeochemistry product
  (nitrate, oxygen, chlorophyll, phytoplankton carbon).

Known limits for the Red Sea, to keep in mind when reading results: no nitrogen
fixation (Trichodesmium blooms are common in summer), no phosphate or iron
limitation, one phytoplankton and one zooplankton class, no ammonium recycling. In
the oligotrophic central Red Sea this most likely gives too little summer
production. These limits are one reason PISCES is the later target.

The two-size model `BIO_N2ChlPZD2` (7 tracers) is the fallback if the single
size class cannot hold both the deep chlorophyll maximum and the southern
coastal blooms.

## Stages and tests

Each stage has a pass condition. A stage starts only after the one before passes.

| Stage | Test | Pass condition |
|---|---|---|
| G1 | Inventory of the R4 source, the croco.in template, the test start files and the Copernicus BGC catalogue; build an NPZD executable from the R4 source changing only the biology keys | Bio code present; tracer names and boundary variable names known; build passes with only `BIOLOGY`, `BIO_NChlPZD`, `OXYGEN` (and keys they imply) added |
| G2 | Make start and boundary files: the base five-year run's end-of-2022 restart plus six bio tracers; the 2023 boundary files plus bio boundary values. Sources: Copernicus global BGC (no3, o2, chl, phyc), with zooplankton and detritus from fixed ratios | Every bio field finite and non-negative on wet points; profiles plausible against WOA23 (nitracline about 80-150 m, oxygen minimum about 300-600 m); physics fields byte-identical to the originals |
| G3 | Smoke test, January 2023 on one node: 5 days physics-only R4 and 5 days NPZD in the same allocation; restart test 2 + 3 days against 5 days straight | Runs finish; no NaN or negative bio; physics after 5 days matches the R4 run closely (biology does not feed back on physics unless a light-attenuation feedback is on); bio restart exact; cost ratio measured |
| G4 | One-year pilot, 2023, monthly chain on the base chain's physics settings | Stable all year; surface chlorophyll pattern and seasonality compared with OC-CCI; nitrate and oxygen profiles with WOA23 and Copernicus BGC; budget of total nitrogen (inventory change = boundary fluxes + sinking loss) |
| G5 | Biology spin-up and hindcast: decide spin-up length from G4 drift (likely repeat 2019-2020, as for physics), then run the chosen period | Bio drift below an agreed threshold over the last spin-up year; validation report |
| G6 | Carry to grid B (merged bathymetry) and the children: same biology on the grid B start state; offline child boundaries must carry all six bio tracers | Grid B physics accepted first (running in another thread) |
| P1-P4 | PISCES (see below) | |

Tests are run on the **accepted grid, 32 levels**, starting from the base
five-year chain's checked end-of-2022 restart. That physics is stable and has
2023-2024 reference output; 2023 overlaps the 50-level and grid B tests, so moving
biology to grid B later is a start-file swap.

## Data

| Use | Source | Notes |
|---|---|---|
| Start and boundaries | Copernicus `GLOBAL_MULTIYEAR_BGC_001_029` (PISCES-based reanalysis, 1/4°) and `GLOBAL_ANALYSISFORECAST_BGC_001_028` for the most recent years | Exact datasets, variables and time range are checked in G1. Phytoplankton carbon converts to nitrogen with Redfield 16/106; zooplankton and detritus have no direct product and start as fractions of phytoplankton |
| Climatology check | WOA23 nitrate, phosphate, oxygen | WOA23 T/S were already downloaded for the boundary-correction work; nutrients and oxygen are new |
| Surface chlorophyll | OC-CCI / Copernicus `OCEANCOLOUR_GLO_BGC_L3_MY_009_103` and `L4_MY_009_104` | Satellite chlorophyll sees only the top optical depth, not the deep chlorophyll maximum |
| Subsurface | KAUST CTD casts with oxygen and fluorescence (CR/OW), BGC-Argo floats in the Red Sea, Copernicus `MULTIOBS_GLO_BIO_BGC_3D_REP_015_010` | Fluorescence needs a calibration to chlorophyll |

The southern boundary sits at 20°N, far from Bab el Mandeb. Summer inflow of
nutrient-rich Gulf of Aden intermediate water reaches D0 only through the
southern boundary file, so the boundary product's skill in the southern Red Sea
matters a lot and is checked in G2.

## Settings that change in croco.in

- Tracer-length lists (`wrtT`, `tracer_diff2`, `Akt_bak`, diagnostics lists) need
  8 entries instead of 2. The current template uses `50*T` style repeats, which
  already cover 8 tracers; G1 confirms this.
- Output: one 3-D float field at D0 size is about 33 MB per record. Six bio
  tracers in 6-hourly history would add about 25 GB per month; daily averages add
  about 6 GB. Plan: bio tracers in daily averages only, physics output unchanged.
- Bio diagnostics (`DIAGNOSTICS_BIO`) are off for G1-G3 and turned on in G4 for
  the nitrogen budget.

## Cost

Going from 2 to 8 tracers raises the tracer work roughly fourfold; physics-only
D0 runs about 1.5 h per month on one 96-rank node. G3 measures the real ratio. A
fair guess is 1.5-2.5 times the physics cost for NPZD and 4-6 times for PISCES
(24 tracers). Because biology is mostly local arithmetic, it may scale better
with more ranks than the physics did; the MPI layout test is repeated for the
biology build before any long run.

## PISCES (later)

| Stage | Work |
|---|---|
| P1 | Find a full CROCO source with the `PISCES` directory and namelists (`namelist_pisces_ref`, `namelist_pisces_cfg`), same version as R4 (G1 searches Ibex). Build with `PISCES` and `key_pisces` (24 tracers; 25 with `key_ligand`) |
| P2 | Inputs: dust iron deposition (the croco.in `biology:` file), boundary and start values for nitrate, phosphate, silicate, iron, oxygen, DIC, alkalinity, chlorophyll and phytoplankton from Copernicus BGC; DOC, zooplankton classes and particles from climatology or ratios. Optional river and nitrogen deposition |
| P3 | Same G3 smoke and restart tests and a one-year pilot, run next to NPZD for the same year |
| P4 | Compare NPZD and PISCES against the same observations; choose which model to carry into long runs and the children |

CROCO also has a reduced PISCES (`key_pisces_npzd`, 9 tracers) that may be a
useful step between the two if full PISCES is too costly.

## Not in scope yet

- Online AGRIF nesting with biology (being set up for physics in another thread):
  AGRIF passes all tracers to the child, so biology should follow once the
  physics nesting works, but it needs its own test.
- Benthic coupling, sediment and reef-specific processes (coral calcification,
  benthic nutrient fluxes).
