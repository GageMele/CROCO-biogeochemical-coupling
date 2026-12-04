#!/bin/bash
#SBATCH --account=pi-foxmd
#SBATCH --partition=batch
#SBATCH --job-name=NPZD_POS_BUILD
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --export=NONE
#SBATCH --output=/ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/logs/g3k_build_%j.out
# NPZD D0 executable, build G3g: the G3 build plus positive-definite vertical advection for the bio tracers only.
# The G3 smoke test showed negative NO3 (min -0.77) from the spline vertical advection at the nitracline. CROCO's
# TS_VADV_FCT (Zalesak flux correction, FCT.h) fixes that, but cppdefs_dev.h switches it off unconditionally and it
# would apply to temperature and salinity too. Two extra source edits, each checked to match exactly once:
#   cppdefs_dev.h  "#undef TS_VADV_FCT"  ->  defined when BIOLOGY is on
#   step3d_t.F     "#include FCT.h"      ->  wrapped in "if (itrc.gt.isalt)", so only bio tracers are corrected
# FCT.h refers to the vertical velocity as W, which CROCO 2.1.3 calls We, so the include is wrapped in #define W We.
# G3h: FCT.h divides Qpos/Ppos and Qneg/Pneg with no guard. Where a cell has no incoming (or outgoing)
# antidiffusive flux and is already at its local max (min), that is 0/0 = NaN, for example in every land column,
# and smoke test 56910362 filled with NaN from the first step. The three divisions now use max(P,epsil), with
# epsil = 1e-16 already declared in step3d_t.F, which gives the intended limiter value of 0 or 1 there.
# G3j: the predictor step (pre_step3d.F) still advected every tracer vertically with unlimited splines, and
# FCT.h in the corrector takes its low-order flux and its min/max bounds from that predictor field, so negatives
# made there passed through (G3h smoke 56933387: 36,410 negative NO3 points after 6 h, alternating signs at the
# nitracline). For bio tracers only (itrc > isalt) the predictor's vertical flux is now first-order upwind, which
# is positive; the corrector keeps splines + FCT, so accuracy at time n+1 is unchanged in smooth regions.
# G3k: after G3j (smoke 56996204) 7,081 NO3 points were still negative, at the nitracline where the same s-level
# holds 0 next to 8.8 mmol/m3 (steep layers over the slope), so the rest comes from the WENO5 horizontal advection,
# which is not positive-definite. For bio tracers only, at the end of each tracer step (after implicit vertical
# mixing), each water column's negative values are set to 0 and the same amount is removed from that column's
# positive values in proportion to them, so the column inventory is unchanged (column-conserving positivity fix).
# Physics must stay bit-identical to R4; the smoke test checks that.
# NPZD D0 executable: a copy of the R4 source (same 12x8 layout, modules, flags, physics keys)
# with only the biology switches changed in the REGIONAL block of cppdefs.h:
#   BIOLOGY on, BIO_NChlPZD on (which turns OXYGEN on), BIO_BioEBUS / BIO_N2ChlPZD2 / PISCES off.
# The job fails unless the source differs from R4 only in cppdefs.h and the jobcomp paths, the compiled macros
# gain BIOLOGY, BIO_NChlPZD and OXYGEN, and every other compiled-key change is in the expected WENO5 / three-ghost-point
# set, and the executable links. Also saves the preprocessed get_bry_bio.F (the bio boundary reader) as evidence.
# It runs nothing; R4 and every running chain are untouched.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
ROOT=/ibex/project/c2383/CROCO_SETUP
R4=$ROOT/BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017
B=$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/$SLURM_JOB_ID
test ! -e $B
mkdir -p $B/EVIDENCE
cp -a $R4/SOURCE $B/SOURCE
chmod -R u+w $B/SOURCE/OCEAN
O=$B/SOURCE/OCEAN

python3 - $O/cppdefs.h <<'EOF'
import re, sys
p = sys.argv[1]
L = open(p).read().split('\n')
start = [i for i, l in enumerate(L) if re.match(r'^#(el)?if\s+defined\s+REGIONAL\b', l)]
assert len(start) == 1, f'REGIONAL block starts found: {start}'
s = start[0]
e = next((i for i in range(s + 1, len(L)) if re.match(r'^#(elif|else|endif)\b', L[i])), len(L))
print(f'REGIONAL block: lines {s + 1}-{e}')

def setkey(name, on, indent):
    hits = [i for i in range(s, e) if re.match(rf'^#\s*(define|undef)\s+{name}\b', L[i])]
    assert len(hits) == 1, f'{name}: {len(hits)} define/undef lines in REGIONAL block'
    i = hits[0]
    new = f"#{' ' * indent}{'define' if on else 'undef '} {name}"
    if re.match(rf'^#\s*{"define" if on else "undef"}\s+{name}\b', L[i]):
        print(f'line {i + 1}: {name} already {"on" if on else "off"}: {L[i].strip()}')
    else:
        print(f'line {i + 1}: {L[i].strip()!r} -> {new.strip()!r}')
        L[i] = new

setkey('BIOLOGY', True, 1)
setkey('BIO_NChlPZD', True, 2)
setkey('BIO_BioEBUS', False, 2)
setkey('BIO_N2ChlPZD2', False, 2)
setkey('PISCES', False, 2)
ox = [i for i in range(s, e) if re.match(r'^#\s*define\s+OXYGEN\b', L[i])]
assert ox, 'No "#define OXYGEN" in the REGIONAL block (expected under "ifdef BIO_NChlPZD")'
print(f'OXYGEN define at line {ox[0] + 1}')
open(p, 'w').write('\n'.join(L))
EOF

python3 - $O/cppdefs_dev.h $O/step3d_t.F <<'FCTEOF'
import re, sys
dev, st = sys.argv[1], sys.argv[2]
s = open(dev).read()
pat = re.compile(r'^#\s*undef\s+TS_VADV_FCT\b.*$', re.M)
hits = pat.findall(s)
assert len(hits) == 1, f'cppdefs_dev.h: {len(hits)} "#undef TS_VADV_FCT" lines'
s = pat.sub('#ifdef BIOLOGY\n# define TS_VADV_FCT  /* D0 NPZD: FCT vertical advection, bio tracers only (step3d_t.F) */'
            '\n#else\n# undef  TS_VADV_FCT\n#endif', s)
open(dev, 'w').write(s)
print('cppdefs_dev.h: TS_VADV_FCT now defined when BIOLOGY is on')
t = open(st).read()
pat = re.compile(r'^(#\s*ifdef\s+TS_VADV_FCT[ \t]*\n)(#\s*include\s+"FCT\.h"[ \t]*\n)(#\s*endif[^\n]*\n)', re.M)
hits = pat.findall(t)
assert len(hits) == 1, f'step3d_t.F: {len(hits)} FCT include blocks'
# FCT.h still calls the vertical velocity W, but CROCO 2.1.3 names it We (compile error #6404 in G3g job 56864015).
# Take the name from the routine that builds the regular vertical tracer flux, and map W to it around the include.
cv = open(st.replace('step3d_t.F', 'compute_vert_tracer_fluxes.h')).read()
o3 = open(st.replace('step3d_t.F', 'ocean3d.h')).read()
names = sorted(set(re.findall(r'\b(We|Wi|W)\s*\(\s*i\s*,\s*j\s*,\s*k\s*\)', cv)))
print(f'vertical velocity names in compute_vert_tracer_fluxes.h: {names}')
assert 'We' in names and re.search(r'\bWe\s*\(', o3), 'expected We in compute_vert_tracer_fluxes.h and ocean3d.h'
assert not re.search(r'^\s+real\s+W\s*\(', o3, re.M), 'ocean3d.h declares W: FCT.h should compile as is'
t = pat.sub(lambda m: m.group(1) + '          if (itrc.gt.isalt) then\n#   define W We\n' + m.group(2)
            + '#   undef W\n          endif\n' + m.group(3), t)
open(st, 'w').write(t)
print('step3d_t.F: FCT.h applied only for itrc > isalt, with W mapped to We')
fh = st.replace('step3d_t.F', 'FCT.h')
u = open(fh).read()
for a, b, n in (('Qpos/Ppos', 'Qpos/max(Ppos,epsil)', 1), ('Qneg/Pneg', 'Qneg/max(Pneg,epsil)', 2)):
    assert u.count(a) == n, f'FCT.h: {u.count(a)} "{a}", expected {n}'
    u = u.replace(a, b)
assert re.search(r'parameter\s*\(\s*epsil\s*=', t), 'step3d_t.F has no epsil parameter'
assert max(len(x) for x in u.splitlines() if 'epsil' in x) <= 72, 'FCT.h: guarded line over 72 columns'
open(fh, 'w').write(u)
print('FCT.h: limiter divisions guarded with max(P,epsil)')
ps = st.replace('step3d_t.F', 'pre_step3d.F')
v = open(ps).read()
anchor = '#  include "compute_vert_tracer_fluxes.h"\n#  undef PREDICTOR\n'
assert v.count(anchor) == 1, f'pre_step3d.F: {v.count(anchor)} predictor flux includes'
assert 'nadv' in open(st.replace('step3d_t.F', 'compute_vert_tracer_fluxes.h')).read()
up = ('#  ifdef TS_VADV_FCT\n'
      '! D0 NPZD: bio tracers, upwind vertical flux in the predictor\n'
      '          if (itrc.gt.isalt) then\n'
      '            do k=1,N-1\n'
      '              do i=Istr,Iend\n'
      '                FC(i,k)=max(We(i,j,k),0.)*t(i,j,k,nadv,itrc)\n'
      '     &                 +min(We(i,j,k),0.)*t(i,j,k+1,nadv,itrc)\n'
      '              enddo\n'
      '            enddo\n'
      '          endif\n'
      '#  endif\n')
assert max(len(x) for x in up.splitlines()) <= 72
v = v.replace(anchor, anchor + up)
open(ps, 'w').write(v)
print('pre_step3d.F: predictor vertical flux is upwind for itrc > isalt')
t = open(st).read()
dec = '      real tmax,tmin,Ppos,Qpos,Pneg,Qneg,lmdmax\n'
assert t.count(dec) == 1, f'step3d_t.F: {t.count(dec)} FCT declaration lines'
t = t.replace(dec, '      real tmax,tmin,Ppos,Qpos,Pneg,Qneg,lmdmax,bneg,bpos\n')
pe = re.compile(r'(#\s*endif\s*/\*\s*CONST_TRACERS\s*\*/[ \t]*\n(?:[ \t]*\n)*)([ \t]+enddo[ \t]+!\s*<--\s*itrc)')
assert len(pe.findall(t)) == 1, f'step3d_t.F: {len(pe.findall(t))} end-of-tracer-loop anchors'
fix = ('#  ifdef TS_VADV_FCT\n'
       '! D0 NPZD: column-conserving positivity fix, bio tracers only\n'
       '          if (itrc.gt.isalt) then\n'
       '            do i=Istr,Iend\n'
       '              bneg=0.\n'
       '              bpos=0.\n'
       '              do k=1,N\n'
       '                if (t(i,j,k,nnew,itrc).lt.0.) then\n'
       '                  bneg=bneg-Hz(i,j,k)*t(i,j,k,nnew,itrc)\n'
       '                  t(i,j,k,nnew,itrc)=0.\n'
       '                else\n'
       '                  bpos=bpos+Hz(i,j,k)*t(i,j,k,nnew,itrc)\n'
       '                endif\n'
       '              enddo\n'
       '              if (bneg.gt.0. .and. bpos.gt.bneg) then\n'
       '                do k=1,N\n'
       '                  t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)\n'
       '     &                              *(1.-bneg/bpos)\n'
       '                enddo\n'
       '              endif\n'
       '            enddo\n'
       '          endif\n'
       '#  endif\n')
assert max(len(x) for x in fix.splitlines() if not x.startswith('!')) <= 72
t = pe.sub(lambda m: m.group(1) + fix + m.group(2), t)
open(st, 'w').write(t)
print('step3d_t.F: column-conserving positivity fix for itrc > isalt at the end of the tracer loop')
FCTEOF

n=0
for old in /ibex/user/meleg/CROCO_SETUP/BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017 $R4; do
  c=$(grep -c "$old" $O/jobcomp || true); n=$((n+c))
  sed -i "s|$old|$B|g" $O/jobcomp
done
echo "jobcomp_paths_redirected=$n"; test $n -ge 3
if grep -q 'GATE3U_EXACT_RESTART_R4' $O/jobcomp; then echo 'STOP: jobcomp still points at R4'; exit 1; fi

echo "-- source differences from R4 (must be FCT.h, cppdefs.h, cppdefs_dev.h, jobcomp, pre_step3d.F and step3d_t.F only):"
diff -rq $R4/SOURCE $B/SOURCE | tee $B/EVIDENCE/source_diff_files.txt || true
test "$(diff -rq $R4/SOURCE $B/SOURCE | awk '{print $2}' | xargs -n1 basename | sort | tr '\n' ' ')" = "FCT.h cppdefs.h cppdefs_dev.h jobcomp pre_step3d.F step3d_t.F "
diff $R4/SOURCE/OCEAN/cppdefs.h $O/cppdefs.h | tee $B/EVIDENCE/cppdefs_h.diff || true
diff $R4/SOURCE/OCEAN/cppdefs_dev.h $O/cppdefs_dev.h | tee $B/EVIDENCE/cppdefs_dev_h.diff || true
diff $R4/SOURCE/OCEAN/step3d_t.F $O/step3d_t.F | tee $B/EVIDENCE/step3d_t_F.diff || true
diff $R4/SOURCE/OCEAN/FCT.h $O/FCT.h | tee $B/EVIDENCE/FCT_h.diff || true
diff $R4/SOURCE/OCEAN/pre_step3d.F $O/pre_step3d.F | tee $B/EVIDENCE/pre_step3d_F.diff || true

module purge
module load intel/2022.3 openmpi/4.1.4/intel2022.3 netcdf/4.9.1_intel22
module list > $B/EVIDENCE/modules.txt 2>&1
cd $O
set +e
t0=$(date +%s)
./jobcomp --jobs $SLURM_CPUS_PER_TASK > $B/EVIDENCE/jobcomp.stdout 2> $B/EVIDENCE/jobcomp.stderr
st=$?
set -e
echo "compile_exit_status=$st compile_seconds=$(( $(date +%s) - t0 ))"
test $st -eq 0 || { tail -n 60 $B/EVIDENCE/jobcomp.stdout $B/EVIDENCE/jobcomp.stderr; exit 1; }
test -x $B/croco
echo "-- compiler warnings mentioning bio files (informational):"
grep -iE "bio|npzd" $B/EVIDENCE/jobcomp.stderr | grep -iE "warn|error" | head -10 || true

cpp -dM -I $B/COMPILE $B/COMPILE/cppdefs.h | sort > $B/EVIDENCE/compiled_cpp_macros.txt
comm -13 $R4/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macros_added.txt
comm -23 $R4/EVIDENCE/compiled_cpp_macros.txt $B/EVIDENCE/compiled_cpp_macros.txt > $B/EVIDENCE/macros_removed.txt
echo "-- compiled keys added vs R4:";   cat $B/EVIDENCE/macros_added.txt
echo "-- compiled keys removed vs R4 (must be none):"; cat $B/EVIDENCE/macros_removed.txt
for k in BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT; do
  grep -q "^#define $k " $B/EVIDENCE/macros_added.txt || { echo "STOP: $k not compiled in"; exit 1; }
done
for k in PISCES BIO_BioEBUS BIO_N2ChlPZD2; do
  if grep -q "^#define $k " $B/EVIDENCE/compiled_cpp_macros.txt; then echo "STOP: $k compiled in"; exit 1; fi
done
ALLOWED=" BIOLOGY BIO_NChlPZD OXYGEN TS_VADV_FCT BIO_HADV_WENO5 THREE_GHOST_POINTS THREE_GHOST_POINTS_TS GLOBAL_1D_ARRAYETA GLOBAL_1D_ARRAYXI GLOBAL_2D_ARRAY START_1D_ARRAYETA START_1D_ARRAYXI START_2D_ARRAY NTRA_T3DMIX "
bad=$(cat $B/EVIDENCE/macros_added.txt $B/EVIDENCE/macros_removed.txt | awk '{print $2}' | sort -u | while read k; do case "$ALLOWED" in *" $k "*) ;; *) echo "$k";; esac; done)
if [ -n "$bad" ]; then echo "STOP: unexpected compiled-key changes: $bad"; exit 1; fi
echo "compiled-key changes are all in the expected set"

echo "-- FCT in the compiled step3d_t (must show the bio-only guard):"
S3=$B/COMPILE/step3d_t_.f; [ -f "$S3" ] || S3=$B/COMPILE/step3d_t.f   # jobcomp writes step3d_t_.f
[ -f "$S3" ] || { echo "STOP: no compiled step3d_t in $B/COMPILE"; ls $B/COMPILE | grep -i step3d; exit 1; }
echo "compiled step3d_t source: $S3"
grep -n -i -A3 "itrc.gt.isalt" $S3 | head -10 || true
n_fct=$(grep -c -i "Ppos" $S3 || true); n_we=$(grep -c -i "cff\*We(i,j,k)" $S3 || true)
echo "FCT limiter lines: $n_fct; FCT lines using We: $n_we"
test "${n_fct:-0}" -ge 1 -a "${n_we:-0}" -ge 1 || { echo "STOP: FCT code not compiled in"; exit 1; }
n_gp=$(grep -c -i "max(Ppos,epsil)" $S3 || true); n_gn=$(grep -c -i "max(Pneg,epsil)" $S3 || true)
n_raw=$(grep -c -i -E "Qpos/Ppos|Qneg/Pneg" $S3 || true)
echo "guarded divisions: Ppos $n_gp, Pneg $n_gn; unguarded left: $n_raw"
test "${n_gp:-0}" -ge 1 -a "${n_gn:-0}" -ge 2 -a "${n_raw:-0}" -eq 0 || { echo "STOP: FCT division guard not compiled in"; exit 1; }
# (mpc rewrites 0. as 0.D0 in the compiled file, so the check matches "max(We(i,j,k),0")
P3=$B/COMPILE/pre_step3d_.f; [ -f "$P3" ] || P3=$B/COMPILE/pre_step3d.f
[ -f "$P3" ] || { echo "STOP: no compiled pre_step3d in $B/COMPILE"; exit 1; }
grep -n -i -B1 -A4 "max(We(i,j,k),0" $P3 | head -8 || true
n_up=$(grep -c -i "max(We(i,j,k),0" $P3 || true); n_ga=$(grep -c -i "itrc.gt.isalt" $P3 || true)
echo "predictor upwind lines: $n_up; bio-only guards: $n_ga"
test "${n_up:-0}" -ge 1 -a "${n_ga:-0}" -ge 1 || { echo "STOP: predictor upwind not compiled in"; exit 1; }
grep -n -i -B2 -A6 "bneg=0" $S3 | head -12 || true
n_fix=$(grep -c -i "bneg" $S3 || true); echo "positivity fix lines using bneg: $n_fix"
test "${n_fix:-0}" -ge 5 || { echo "STOP: positivity fix not compiled in"; exit 1; }
cpp -P -traditional -I$B/COMPILE $B/COMPILE/get_bry_bio.F > $B/EVIDENCE/get_bry_bio_pp.f 2>/dev/null || true
echo "-- preprocessed get_bry_bio.F: names it asks the boundary file for ($(wc -l < $B/EVIDENCE/get_bry_bio_pp.f) lines):"
grep -n -i -E "nf_inq_varid|itrc.eq|//'_|vname\(1" $B/EVIDENCE/get_bry_bio_pp.f | head -60 || true

echo "-- tracer counts in the preprocessed source (informational):"
grep -h -E "parameter *\((ntrc_bio|NT|ntrc_diabio)=" $B/COMPILE/*.f 2>/dev/null | sort | uniq -c | head -8 || true
echo "-- bio tracer names in the executable (informational):"
strings $B/croco | grep -E "^(NO3|Chla|CHLA|Phy|PHY|Zoo|ZOO|Det|SDet|DET|O2)[A-Za-z0-9_]*\b" | sort -u | head -20 || true
grep -c "LLm0=576, MMm0=448, N=32)" $B/COMPILE/param.h || true
grep -E "NP_XI=12, *NP_ETA=8" $B/COMPILE/param.h | head -2 || true

ldd $B/croco > $B/EVIDENCE/executable_ldd.txt
if grep -q 'not found' $B/EVIDENCE/executable_ldd.txt; then echo 'STOP: missing libraries'; exit 1; fi
chmod 0555 $B/croco
for old in $(dirname $B)/*/BUILD_OK; do
  test -e "$old" || continue
  test "$old" = "$B/BUILD_OK" || { mv "$old" "$old.superseded"; echo "set aside $old"; }
done
sha256sum $B/croco | awk '{print $1}' > $B/BUILD_OK
echo "NPZD_BUILD_OK exe=$B/croco sha=$(cat $B/BUILD_OK)"
