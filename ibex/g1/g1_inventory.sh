#!/bin/bash
# D0 NPZD biogeochemistry, round G1: READ-ONLY inventory.
# Submits, changes and deletes nothing (only creates the empty work folder).
#
# Collects what is needed to build and test an NPZD (CROCO BIO_NChlPZD + OXYGEN)
# version of the D0 parent:
#   - which biology code the R4 source tree actually contains, its tracer names,
#     parameters and how bio tracers are read at the start and at the boundaries
#   - the production croco.in template's tracer-length lists
#   - the base five-year chain's 2022-12 restart and 2023-01 inputs (the test start)
#   - Copernicus Marine BGC and ocean-colour products for Red Sea initial,
#     boundary and validation data (catalogue only, nothing downloaded)
#   - local CROCO/PISCES/pytools copies and any BGC data already on Ibex
#
#   bash /ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/g1_inventory.sh 2>&1 | tee $HOME/d0_npzd_g1.txt
#
# Login node is fine; it takes a few minutes (the catalogue query is the slow part).

ROOT=/ibex/project/c2383/CROCO_SETUP
R4=$ROOT/BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017
O=$R4/SOURCE/OCEAN
W=$ROOT/WORK/D0_NPZD_R1
TPL=$ROOT/CONFIGS/CROCO_PARENT_D0/AUG2020_PRODUCTION31D_R4_MPI96_FROM_JUL_R1/croco.in
PY=$ROOT/ENVS/croco_pyenv/bin/python
CM=$ROOT/ENVS/croco_pyenv/bin/copernicusmarine
sec() { echo; echo "===== $* ====="; }
mkdir -p $W/logs

sec "0. Date, host, storage"
date -u; hostname
df -h /ibex/project/c2383 | tail -1
echo "my jobs in the queue: $(squeue -u $USER -h | wc -l) (not touched)"

sec "1. R4 build: source layout and CROCO version clues"
ls $R4; echo "-- SOURCE:"; ls $R4/SOURCE
echo "OCEAN files: $(ls $O | wc -l)"
for f in $R4/SOURCE/VERSION* $R4/SOURCE/*/VERSION* $R4/SOURCE/README* $R4/SOURCE/CHANGELOG*; do
  [ -f "$f" ] && { echo "-- $f"; head -8 "$f"; }
done
echo "-- version strings in OCEAN:"
grep -rhoE "CROCO[ _-]?v?[0-9]+\.[0-9]+(\.[0-9]+)?" $O 2>/dev/null | sort | uniq -c | head

sec "2. Biology sources in R4 OCEAN"
ls $O | grep -iE 'bio|pisces|npzd|trc|p4z|o2|nchl|ebus|sed' | tr '\n' ' '; echo
echo "-- files mentioning BIO_NChlPZD:"
grep -l "BIO_NChlPZD" $O/*.F $O/*.h $O/*.F90 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' '; echo
echo "-- Makefile source lines with bio:"
grep -n -iE "bio|pisces" $O/Makefile 2>/dev/null | head -12

sec "3. R4 cppdefs.h: biology lines inside the REGIONAL block, and cppdefs_dev.h logic"
awk '/^#(el)?if[ \t]+defined[ \t]+REGIONAL/{f=1;print NR": "$0;next} f&&/^#(elif|else|endif)/{print NR": "$0" (block end)";f=0} f' $O/cppdefs.h \
  | grep -E "REGIONAL|block end|BIOLOGY|BIO_|PISCES|key_|OXYGEN|NITROUS|DIAGNOSTICS_BIO|DIURNAL|PASSIVE_TRACER|TS_HADV|TNUDG|TCLIM|MPI_NOLAND"
echo "-- cppdefs_dev.h:"
grep -n -E "BIOLOGY|BIO_|PISCES|OXYGEN" $O/cppdefs_dev.h | head -60
echo "-- R4 compiled bio macros (expect none):"
grep -E "BIOLOGY|BIO_|PISCES|OXYGEN" $R4/EVIDENCE/compiled_cpp_macros.txt || echo "none"

sec "4. param.h: tracer counts and bio tracer indices"
grep -n -E "ntrc_bio|indxNO3|indxChla|indxPhy|indxZoo|indxDet|indxSDet|indxO2|NT=|NTA=|ntrc_diabio|NumFluxTerms|NumVSinkTerms|NumGasExcTerms" $O/param.h | head -60

sec "5. Bio tracer names (init_scalars.F) -- these become NetCDF variable names"
grep -n -A1 -E "vname\(1, *indx(NO3|NH4|PO4|Si|Fe|Chl|Phy|Zoo|Det|SDet|LDet|O2|DIC|TAL|DOC|POC|N2O)" $O/init_scalars.F | head -60

sec "6. How bio tracers enter: initial, boundary, nudging, climatology"
for f in get_initial.F get_bry.F get_bry_bio.F set_bry.F get_tclima.F set_nudgcof.F ana_initial.F ana_bry.F t3dbc.F; do
  [ -f $O/$f ] || { echo "$f: absent"; continue; }
  echo "$f: BIOLOGY mentions $(grep -c 'BIOLOGY' $O/$f), BIO_NChlPZD mentions $(grep -c 'BIO_NChlPZD' $O/$f)"
done
echo "-- analytical bio options:"
grep -n -E "ANA_BIOLOGY|ANA_BRY_BIO|ANA_BIO" $O/*.F $O/*.h 2>/dev/null | head -15
echo "-- tracer boundary variable names (get_bry.F):"
grep -n -E "_south|_north|vname\(1, *indxT|itrc" $O/get_bry.F | head -25
echo "-- get_initial.F tracer reading:"
grep -n -E "itrc|indxT|nf_inq_varid|lvar|ierr.ne" $O/get_initial.F | head -40

sec "7. NChlPZD parameters, light and sinking (bio_NChlPZD.F, code lines only)"
f=$O/bio_NChlPZD.F
if [ -f $f ]; then
  wc -l $f
  sed -n '1,320p' $f | grep -v -E '^[!cC*]' | grep -v -E '^[[:space:]]*!' | grep -v -E '^[[:space:]]*$' \
    | grep -n -E "parameter|real|PAR|srflx|kwater|kChla|wPhy|wDet|wSDet|Vm|K_NO3|mu|BioIter|ITERMAX|theta|CN_|Ivlev|alpha|O2|Q10" | head -110
else
  echo "bio_NChlPZD.F ABSENT"
fi

sec "8. Production croco.in template: blocks that need bio-length lists"
sha256sum $TPL
grep -n -E -A2 "^(title|time_stepping|initial|boundary|climatology|primary_history_fields|primary_averages|tracer_diff2|tracer_diff4|vertical_mixing|nudg_cof|sponge|biology|diagnostics_bio|diagbio_avg|diagbioFlux_history_fields|averages|history|restart):" $TPL | cut -c1-160

sec "9. Base five-year chain: 2022-12 restart and 2023-01 inputs (planned test start)"
$PY - <<'EOF'
import json, pathlib
from netCDF4 import Dataset
H = pathlib.Path('/ibex/project/c2383/CROCO_SETUP/WORK/D0_SPINUP5YR_2016_R1')
runs = {}
for m in ('2022-12', '2023-01'):
    q = H / 'nodes' / f'{m}_qc'
    try:
        rep = json.loads((q / 'report.json').read_text()); runs[m] = pathlib.Path(rep['run'])
        qc = [l for l in (q / 'summary.txt').read_text().splitlines() if 'CHAIN_OUTPUT_QC' in l]
        e = runs[m] / 'elapsed_seconds.txt'
        print(m, 'run', runs[m], qc, 'elapsed_s', e.read_text().strip() if e.exists() else '?')
    except Exception as ex:
        print(m, 'ERR', ex)
p = None
try:
    inp = json.loads((H / 'inputs.json').read_text())
    if isinstance(inp, dict):
        p = inp.get('2023-01')
        if p is None:
            for k, v in inp.items():
                if isinstance(v, dict) and '2023-01' in v:
                    p = v['2023-01']; break
    print('inputs.json 2023-01:', json.dumps(p, indent=1)[:1500] if p else f'not found; type {type(inp).__name__}')
except Exception as ex:
    print('inputs.json ERR', ex)
def show(path, label, keep=None):
    try:
        with Dataset(path) as d:
            print(f'-- {label}: {path}')
            print('   dims', {k: len(v) for k, v in d.dimensions.items()})
            for n, v in d.variables.items():
                if keep is None or any(s in n for s in keep):
                    print(f'   {n} {v.dimensions} {getattr(v, "units", "")}')
    except Exception as ex:
        print(f'-- {label} ERR {ex}')
if '2022-12' in runs:
    show(runs['2022-12'] / 'croco_rst.nc', '2022-12 restart')
if p and isinstance(p, dict) and p.get('boundary'):
    show(p['boundary'], '2023-01 boundary', keep=('time', 'temp', 'salt', 'zeta'))
EOF

sec "10. Python environment"
$PY -c "
for m in ('numpy','scipy','netCDF4','xarray','pandas','copernicusmarine','gsw','matplotlib','cmocean'):
    try: mod=__import__(m); print(m, getattr(mod,'__version__','?'))
    except Exception as e: print(m, 'ABSENT')"
ls -la $HOME/.copernicusmarine/ 2>/dev/null | grep -c credentials | sed 's/^/copernicusmarine credentials files: /'

sec "11. Copernicus Marine BGC and ocean-colour products (catalogue only, no download)"
timeout 900 $PY - <<'EOF'
import json, subprocess
from datetime import datetime, timezone
CM = '/ibex/project/c2383/CROCO_SETUP/ENVS/croco_pyenv/bin/copernicusmarine'
PRODUCTS = ['GLOBAL_MULTIYEAR_BGC_001_029', 'GLOBAL_ANALYSISFORECAST_BGC_001_028',
            'OCEANCOLOUR_GLO_BGC_L4_MY_009_104', 'OCEANCOLOUR_GLO_BGC_L3_MY_009_103',
            'MULTIOBS_GLO_BIO_BGC_3D_REP_015_010']
def describe(pid):
    for cmd in ([CM, 'describe', '--product-id', pid], [CM, 'describe', '--include-datasets', '--contains', pid]):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.strip().startswith('{'):
            return json.loads(r.stdout)
    print(f'  describe failed: {r.stderr.strip()[-300:]}')
def datasets(o, out):
    if isinstance(o, dict):
        if 'dataset_id' in o:
            out.append(o); return
        for v in o.values(): datasets(v, out)
    elif isinstance(o, list):
        for v in o: datasets(v, out)
def when(x):
    try:
        x = float(x); x = x / 1000 if x > 1e11 else x
        return datetime.fromtimestamp(x, timezone.utc).strftime('%Y-%m-%d')
    except Exception:
        return str(x)[:10]
def scan(o, names, times, steps):
    if isinstance(o, dict):
        if 'short_name' in o: names.add(o['short_name'])
        if o.get('coordinate_id') == 'time':
            times.append((o.get('minimum_value'), o.get('maximum_value')))
        if o.get('coordinate_id') in ('depth', 'elevation') and o.get('values'):
            steps.add(len(o['values']))
        for v in o.values(): scan(v, names, times, steps)
    elif isinstance(o, list):
        for v in o: scan(v, names, times, steps)
for pid in PRODUCTS:
    print(f'== {pid}')
    cat = describe(pid)
    if not cat: continue
    ds = []; datasets(cat, ds)
    for d in ds:
        names, times, steps = set(), [], set()
        scan(d, names, times, steps)
        t0 = min((t[0] for t in times if t[0] is not None), default=None)
        t1 = max((t[1] for t in times if t[1] is not None), default=None)
        print(f"  {d['dataset_id']}: {when(t0)}..{when(t1)} levels {sorted(steps)} vars {' '.join(sorted(names))[:300]}")
EOF

sec "12. BGC or climatology data already on Ibex"
ls $ROOT/DATA 2>/dev/null | tr '\n' ' '; echo
ls $ROOT/DATA/CROCO_PARENT_D0_FORCING 2>/dev/null | tr '\n' ' '; echo
timeout 180 find $ROOT/DATA -maxdepth 4 \( -iname '*woa*' -o -iname '*bgc*' -o -iname '*no3*' -o -iname '*nitrate*' \
  -o -iname '*oxygen*' -o -iname '*chl*' -o -iname '*pisces*' -o -iname '*oc-cci*' \) 2>/dev/null | head -30

sec "13. Full CROCO distributions, PISCES sources and pre-processing tools"
timeout 300 find /ibex/project/c2383 $HOME -maxdepth 4 -type d \( -name PISCES -o -iname 'croco_pytools*' \
  -o -iname 'croco_tools*' -o -iname 'croco-v*' -o -iname 'croco_v*' \) 2>/dev/null | grep -v '/RUNS/' | head -30 | tee $W/logs/g1_found_dirs.txt
while read d; do
  case "$(basename "$d")" in
    PISCES) echo "-- $d: $(ls "$d" | wc -l) files; namelists:"; find "$(dirname "$d")" -maxdepth 3 -name 'namelist_pisces*' 2>/dev/null | head -5 ;;
    croco_pytools*|croco_tools*) echo "-- $d: files mentioning no3/pisces/bgc:"; grep -rliE "no3|pisces|bgc|make_biol" "$d" --include=*.py --include=*.m 2>/dev/null | head -10 ;;
  esac
done < $W/logs/g1_found_dirs.txt

echo; echo "G1_INVENTORY_DONE $(date -u +%FT%TZ)"
