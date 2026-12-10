#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --job-name=NPZD_G5_BUILD
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=1-3
#SBATCH --export=NONE
#SBATCH --output=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/logs/g5_build_%A_%a.out
# D0 NPZD round G5 (fix round): three executables for the detritus sinking test, all with budget diagnostics.
#
# Why: in G4 the 300-1000 m oxygen minimum fills in (32 -> ~41 mmol m-3 over 2023) and detritus piles up at
# 50-150 m. bio_NChlPZD.F (G5 source print) remineralises detritus at a fixed 0.05 d-1 and sinks it at a
# hard-coded wDet = 5 m d-1, so the e-folding depth of detritus is wDet / mu_D_N = 100 m: almost no oxygen is
# consumed at oxygen-minimum depths. The sinking scheme lets detritus leave through the sea floor (lost; no
# sediment remineralisation), so faster sinking also loses more nitrogen on shallow shelves. The test runs
#   task 1  wDet  5 m/d  (= the G4 executable plus diagnostics; its bio must match G4)   e-folding depth 100 m
#   task 2  wDet 15 m/d                                                                   e-folding depth 300 m
#   task 3  wDet 30 m/d                                                                   e-folding depth 600 m
# Every executable also has DIAGNOSTICS_BIO (NPZD flux terms: uptake, grazing, remineralisation, O2 consumption,
# sinking, air-sea O2 exchange) and DIAGNOSTICS_TS (advection / mixing / forcing terms of every tracer), so the
# oxygen and nitrogen budgets can be closed.
#
# Source: a copy of the passed NPZD build 57140579 (G3k: FCT + upwind bio predictor + column positivity fix).
# Changes, each checked to match exactly once: wDet in bio_NChlPZD.F; DIAGNOSTICS_BIO and DIAGNOSTICS_TS
# switched on in the REGIONAL block of cppdefs.h. Builds go to BUILDS/CROCO_PARENT_D0/D0_NPZD_G5_MPI96_12X8/,
# NOT next to 57140579, whose BUILD_OK the G4 chain still uses (nothing there is touched). Runs nothing.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
ROOT=/ibex/project/c2383/CROCO_SETUP
WDETS=(0 5 15 30)
WDET=${WDETS[$SLURM_ARRAY_TASK_ID]}
REF=$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/57140579
B=$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_G5_MPI96_12X8/${SLURM_ARRAY_JOB_ID}_wdet${WDET}
echo "G5 build task $SLURM_ARRAY_TASK_ID: wDet=$WDET m/d  ->  $B"
test -f $REF/BUILD_OK || { echo "STOP: $REF/BUILD_OK missing"; exit 1; }
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $REF/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE
O=$B/SOURCE/OCEAN

echo "-- context before editing (informational):"
grep -n -B3 -A3 -E '^#\s*undef\s+DIAGNOSTICS_BIO\b' $O/cppdefs_dev.h | head -20 || true
T=$ROOT/CONFIGS/CROCO_PARENT_D0/AUG2020_PRODUCTION31D_R4_MPI96_FROM_JUL_R1/croco.in
echo "-- croco.in template: biology and bio-diagnostic blocks (the run step edits these):"
grep -n -i -A3 -E '^(biology|diag_?bio|diagnostics_?bio|diabio)[A-Za-z_]*:' $T | head -60 || true
echo "-- read_inp.F: bio-diagnostic keywords and what each reads:"
for kw in $(grep -o -i -E "keyword\(1:kwlen\)\.eq\.'[A-Za-z_]*bio[A-Za-z_]*'" $O/read_inp.F | sed "s/.*'\(.*\)'/\1/" | sort -u); do
  L=$(grep -n "'$kw'" $O/read_inp.F | head -1 | cut -d: -f1)
  echo "== keyword $kw (read_inp.F line $L)"; sed -n "${L},$((L+16))p" $O/read_inp.F | grep -v '^ *!' | grep -i -E 'read|keyword|ldef|nwrt|nts|nrpf|wrt' | head -10
done

python3 - $O/cppdefs.h $O/bio_NChlPZD.F $WDET <<'EOF'
import re, sys
cpp, bio, wdet = sys.argv[1], sys.argv[2], float(sys.argv[3])
L = open(cpp).read().split('\n')
start = [i for i, l in enumerate(L) if re.match(r'^#(el)?if\s+defined\s+REGIONAL\b', l)]
assert len(start) == 1, f'REGIONAL block starts found: {start}'
s = start[0]
e = next((i for i in range(s + 1, len(L)) if re.match(r'^#(elif|else|endif)\b', L[i])), len(L))
for key in ('DIAGNOSTICS_BIO', 'DIAGNOSTICS_TS'):
    hits = [i for i in range(s, e) if re.match(rf'^#\s*undef\s+{key}\b', L[i])]
    assert len(hits) == 1, f'{key}: {len(hits)} "#undef {key}" lines in the REGIONAL block (lines {s+1}-{e})'
    i = hits[0]
    new = re.sub(r'undef(\s+)', lambda m: 'define' + m.group(1)[:-1] if len(m.group(1)) > 1 else 'define ', L[i], 1)
    print(f'cppdefs.h line {i + 1}: {L[i].strip()!r} -> {new.strip()!r}')
    L[i] = new
open(cpp, 'w').write('\n'.join(L))
t = open(bio).read()
pat = re.compile(r'(&\s*wDet\s*=\s*)5\.0(\s*\))')
assert len(pat.findall(t)) == 1, f'bio_NChlPZD.F: {len(pat.findall(t))} "wDet = 5.0 )" lines'
t = pat.sub(lambda m: m.group(1) + f'{wdet:.1f}' + m.group(2), t)
open(bio, 'w').write(t)
print(f'bio_NChlPZD.F: wDet = {wdet:.1f} m/d')
EOF
grep -n -E 'wDet *=' $O/bio_NChlPZD.F

n=$(grep -c "$REF" $O/jobcomp || true)
sed -i "s|$REF|$B|g" $O/jobcomp
echo "jobcomp_paths_redirected=$n"; test $n -ge 3
if grep -q "$REF" $O/jobcomp; then echo 'STOP: jobcomp still points at 57140579'; exit 1; fi
echo "-- source differences from 57140579 (must be bio_NChlPZD.F, cppdefs.h and jobcomp; wDet 5 has no bio change):"
diff -rq $REF/SOURCE $B/SOURCE | tee $B/EVIDENCE/source_diff_files.txt || true
got=$( (diff -rq $REF/SOURCE $B/SOURCE || true) | awk '{print $2}' | xargs -n1 basename | sort | tr '\n' ' ')
# (diff exits 1 when files differ; under set -e + pipefail that silently ended G5 build 57500192 here)
want="bio_NChlPZD.F cppdefs.h jobcomp "; [ "$WDET" = 5 ] && want="cppdefs.h jobcomp "
test "$got" = "$want" || { echo "STOP: source differs in: $got (expected $want)"; exit 1; }
diff $REF/SOURCE/OCEAN/cppdefs.h $O/cppdefs.h | tee $B/EVIDENCE/cppdefs_h.diff || true

module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
cd $O
set +e
t0=$(date +%s)
./jobcomp --jobs $SLURM_CPUS_PER_TASK > $B/EVIDENCE/jobcomp.stdout 2> $B/EVIDENCE/jobcomp.stderr
st=$?
set -e
echo "compile_exit_status=$st compile_seconds=$(( $(date +%s) - t0 ))"
test $st -eq 0 || { tail -n 60 $B/EVIDENCE/jobcomp.stdout $B/EVIDENCE/jobcomp.stderr; exit 1; }
test -x $B/croco

cpp -dM -I $B/COMPILE $B/COMPILE/cppdefs.h | sort > $B/EVIDENCE/compiled_cpp_macros.txt
comm -13 $REF/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macros_added.txt
comm -23 $REF/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macros_removed.txt
echo "-- compiled keys added vs 57140579:"; cat $B/EVIDENCE/macros_added.txt
echo "-- compiled keys removed vs 57140579 (must be none):"; cat $B/EVIDENCE/macros_removed.txt
test ! -s $B/EVIDENCE/macros_removed.txt || { echo "STOP: compiled keys removed"; exit 1; }
for k in DIAGNOSTICS_BIO DIAGNOSTICS_TS BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT; do
  grep -q "^#define $k " $B/EVIDENCE/compiled_cpp_macros.txt || { echo "STOP: $k not compiled in"; exit 1; }
done
# The file name jobcomp gives the bio source in COMPILE varies (build 57561879 had no bio_NChlPZD.f): look at every
# COMPILE file whose name contains nchlpzd, and require the wDet line with this value in at least one of them.
echo "-- bio files in COMPILE:"; ls $B/COMPILE | grep -i nchlpzd || true
nw=0
for f in $(ls $B/COMPILE | grep -i nchlpzd || true); do
  grep -H -n -i -E 'wDet *=' $B/COMPILE/$f | head -2 || true
  if grep -q -i -E "wDet *= *${WDET}\.0*(D0)?[ )]" $B/COMPILE/$f; then nw=$((nw+1)); fi
done
echo "COMPILE files with wDet=$WDET: $nw"
test $nw -ge 1 || { echo "STOP: wDet=$WDET not found in the COMPILE copy of bio_NChlPZD"; exit 1; }
echo "-- bio diagnostic counts in the compiled param.h:"
grep -n -E 'NumFluxTerms *=|NumVSinkTerms *=|NumGasExcTerms *=|ntrc_diabio *=' $B/COMPILE/param.h | head -12 || true
echo "-- bio diagnostic variable names (from the executable, informational):"
strings $B/croco | grep -E '^(NFlux|OLoss|OFlux|O2Flux|NFlux_VSink)[A-Za-z0-9_]*' | sort -u | head -30 || true

ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
if grep -q 'not found' $B/EVIDENCE/executable_ldd.txt; then echo 'STOP: missing libraries'; exit 1; fi
chmod 0555 $B/croco
printf 'wdet=%s sha256=%s\n' "$WDET" "$(sha256sum $B/croco | awk '{print $1}')" > $B/G5_BUILD_OK
echo "G5_BUILD_OK wDet=$WDET exe=$B/croco $(cat $B/G5_BUILD_OK)"
