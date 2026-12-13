#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --job-name=NPZD_G6_BUILD
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=1-2
#SBATCH --export=NONE
#SBATCH --output=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/logs/g6_build_%A_%a.out
# D0 NPZD round G6: two executables, both from a copy of the passed NPZD build 57140579 (G3k positivity fixes).
#
#   task 1  w15     wDet 15 m/d, no diagnostics. The executable of the 2018-2022 D0 bio spin-up (G5 chose
#                   15 m/d: it removes the 50-150 m detritus build-up and leaves physics and deep O2 unchanged).
#                   Without the diagnostics it runs at G4 cost (about 340 s per model day instead of 430-650).
#   task 2  w15sed  wDet 15 m/d + seabed remineralisation + DIAGNOSTICS_BIO / DIAGNOSTICS_TS (as the G5 builds,
#                   so its Jan-Mar 2023 test compares directly with G5 w15).
#
# Seabed remineralisation (task 2 only). In CROCO's bio_NChlPZD.F the PPM sinking scheme lets phytoplankton
# and detritus leave the bottom cell through the sea floor, and that nitrogen is lost (G5 source print). Here,
# right after the sinking loop, everything that left through the sea floor in this biological sub-step is
# returned as NO3 to the bottom cell, and O2 there is consumed in the same ratio as water-column detritus
# remineralisation (CN_Phyt + 2 mol O2 per mol N), not below zero. That is an instantaneous benthic
# remineralisation closure: nitrogen is conserved and the deep O2 sink is no longer missing. The amount that left
# is the PPM outflow through the bottom face: w * dtdays * dSB(0,iB) [mmol m-2]; divided by Hz(i,j,1) it is a
# concentration in the bottom cell. Only iB = 2 (phytoplankton N) and 3 (detritus N); iB = 1 is chlorophyll.
#
# Builds go to BUILDS/CROCO_PARENT_D0/D0_NPZD_G6_MPI96_12X8/<array>_<variant>/ with G6_BUILD_OK. Nothing next to
# 57140579 or the G5 builds is touched. Runs nothing.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
ROOT=/ibex/project/c2383/CROCO_SETUP
VARIANTS=(none w15 w15sed)
V=${VARIANTS[$SLURM_ARRAY_TASK_ID]}
WDET=15
REF=$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/57140579
B=$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_G6_MPI96_12X8/${SLURM_ARRAY_JOB_ID}_${V}
echo "G6 build task $SLURM_ARRAY_TASK_ID: variant $V (wDet $WDET m/d)  ->  $B"
test -f $REF/BUILD_OK || { echo "STOP: $REF/BUILD_OK missing"; exit 1; }
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $REF/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE
O=$B/SOURCE/OCEAN

python3 - $O/cppdefs.h $O/bio_NChlPZD.F $WDET $V <<'EOF'
import re, sys
cpp, bio, wdet, v = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
# --- diagnostics on (w15sed only), exactly as the G5 build did it
if v == 'w15sed':
    L = open(cpp).read().split('\n')
    start = [i for i, l in enumerate(L) if re.match(r'^#(el)?if\s+defined\s+REGIONAL\b', l)]
    assert len(start) == 1, f'REGIONAL block starts found: {start}'
    s = start[0]
    e = next((i for i in range(s + 1, len(L)) if re.match(r'^#(elif|else|endif)\b', L[i])), len(L))
    for key in ('DIAGNOSTICS_BIO', 'DIAGNOSTICS_TS'):
        hits = [i for i in range(s, e) if re.match(rf'^#\s*undef\s+{key}\b', L[i])]
        assert len(hits) == 1, f'{key}: {len(hits)} "#undef {key}" lines in the REGIONAL block'
        i = hits[0]
        new = re.sub(r'undef(\s+)', lambda m: 'define' + m.group(1)[:-1] if len(m.group(1)) > 1 else 'define ', L[i], 1)
        print(f'cppdefs.h line {i + 1}: {L[i].strip()!r} -> {new.strip()!r}')
        L[i] = new
    open(cpp, 'w').write('\n'.join(L))
# --- sinking speed
t = open(bio).read()
pat = re.compile(r'(&\s*wDet\s*=\s*)5\.0(\s*\))')
assert len(pat.findall(t)) == 1, f'bio_NChlPZD.F: {len(pat.findall(t))} "wDet = 5.0 )" lines'
t = pat.sub(lambda m: m.group(1) + f'{wdet:.1f}' + m.group(2), t)
print(f'bio_NChlPZD.F: wDet = {wdet:.1f} m/d')
# --- seabed remineralisation (w15sed only): insert right after the end of the sinking loop over iB
if v == 'w15sed':
    anchor = re.compile(r'(?m)^(\s+enddo\s*!\s*<--\s*iB\s*\n)')
    hits = anchor.findall(t)
    assert len(hits) == 1, f'bio_NChlPZD.F: {len(hits)} "enddo  ! <-- iB" lines'
    block = (
        "!\n"
        "! G6 seabed remineralisation: phytoplankton N (iB=2) and detritus N (iB=3) that left\n"
        "! the bottom cell through the sea floor in this sub-step [w*dtdays*dSB(0,iB), mmol m-2]\n"
        "! return as NO3 to the bottom cell; O2 is used as in Det remineralisation (not below 0).\n"
        "!\n"
        "        cff=0.\n"
        "        do iB=2,3\n"
        "          cff=cff+wSB(iB)*dtdays*max(dSB(0,iB),0.)/Hz(i,j,1)\n"
        "        enddo\n"
        "        NO3(1)=NO3(1)+cff\n"
        "# ifdef OXYGEN\n"
        "        O2(1)=max(O2(1)-cff*(CN_Phyt+2.),0.)\n"
        "# endif\n")
    t = anchor.sub(lambda m: m.group(1) + block, t)
    print('bio_NChlPZD.F: seabed remineralisation block inserted after "enddo ! <-- iB"')
open(bio, 'w').write(t)
EOF
grep -n -E 'wDet *=' $O/bio_NChlPZD.F
if [ "$V" = w15sed ]; then
  L=$(grep -n 'G6 seabed' $O/bio_NChlPZD.F | cut -d: -f1)
  echo "-- bio_NChlPZD.F around the insertion (check: inside the ITER loop, before NO3/O2 are written back to t):"
  sed -n "$((L-12)),$((L+16))p" $O/bio_NChlPZD.F
  echo "-- where NO3, O2 and the ITER loop end are written back (must come after the insertion):"
  grep -n -i -E 'enddo *! *<-- *ITER|do *ITER *=|t\(i,j,k,nnew,iNO3_\) *=|t\(i,j,k,nnew,iO2\) *=' $O/bio_NChlPZD.F || true
fi

n=$(grep -c "$REF" $O/jobcomp || true)
sed -i "s|$REF|$B|g" $O/jobcomp
echo "jobcomp_paths_redirected=$n"; test $n -ge 3
if grep -q "$REF" $O/jobcomp; then echo 'STOP: jobcomp still points at 57140579'; exit 1; fi
echo "-- source differences from 57140579:"
diff -rq $REF/SOURCE $B/SOURCE | tee $B/EVIDENCE/source_diff_files.txt || true
got=$( (diff -rq $REF/SOURCE $B/SOURCE || true) | awk '{print $2}' | xargs -n1 basename | sort | tr '\n' ' ')
want="bio_NChlPZD.F jobcomp "; [ "$V" = w15sed ] && want="bio_NChlPZD.F cppdefs.h jobcomp "
test "$got" = "$want" || { echo "STOP: source differs in: $got (expected $want)"; exit 1; }
diff $REF/SOURCE/OCEAN/bio_NChlPZD.F $O/bio_NChlPZD.F | tee $B/EVIDENCE/bio_NChlPZD_F.diff || true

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
if [ "$V" = w15sed ]; then KEYS="DIAGNOSTICS_BIO DIAGNOSTICS_TS BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT"
else KEYS="BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT"
  test ! -s $B/EVIDENCE/macros_added.txt || { echo "STOP: w15 must compile the same keys as 57140579"; exit 1; }
fi
for k in $KEYS; do
  grep -q "^#define $k " $B/EVIDENCE/compiled_cpp_macros.txt || { echo "STOP: $k not compiled in"; exit 1; }
done
# jobcomp's name for the preprocessed bio file varies (G5): check every COMPILE file whose name contains nchlpzd.
echo "-- bio files in COMPILE:"; ls $B/COMPILE | grep -i nchlpzd || true
nw=0; ns=0
for f in $(ls $B/COMPILE | grep -i nchlpzd || true); do
  if grep -q -i -E "wDet *= *${WDET}\.0*(D0)?[ )]" $B/COMPILE/$f; then nw=$((nw+1)); fi
  if grep -q -i 'G6 seabed' $B/COMPILE/$f; then ns=$((ns+1)); fi
done
echo "COMPILE files with wDet=$WDET: $nw; with the seabed block: $ns"
test $nw -ge 1 || { echo "STOP: wDet=$WDET not found in the COMPILE copy of bio_NChlPZD"; exit 1; }
if [ "$V" = w15sed ]; then test $ns -ge 1 || { echo "STOP: seabed block not in COMPILE"; exit 1; }
else test $ns -eq 0 || { echo "STOP: seabed block found in the w15 build"; exit 1; }; fi

ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
if grep -q 'not found' $B/EVIDENCE/executable_ldd.txt; then echo 'STOP: missing libraries'; exit 1; fi
chmod 0555 $B/croco
printf 'variant=%s wdet=%s sha256=%s\n' "$V" "$WDET" "$(sha256sum $B/croco | awk '{print $1}')" > $B/G6_BUILD_OK
echo "G6_BUILD_OK $(cat $B/G6_BUILD_OK) exe=$B/croco"
