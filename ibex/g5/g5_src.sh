#!/bin/bash
# D0 NPZD round G5 (fix round), step 1: read-only source print. Writes nothing.
#
# Why: G4 shows the 300-1000 m oxygen minimum filling in and detritus piling up at 50-150 m. With the default
# detritus sinking (wDet 5 m/d) and remineralisation (0.05 /d) the e-folding depth of detritus is about 100 m,
# so almost no oxygen is consumed at oxygen-minimum depths. Before writing the sinking-speed test and the
# budget-diagnostics build, this prints exactly how bio_NChlPZD.F sinks detritus, what happens to the flux at
# the sea floor, where oxygen is consumed, and how DIAGNOSTICS_BIO / DIAGNOSTICS_TS are wired and configured.
#
#   bash g5_src.sh 2>&1 | tee $HOME/d0_npzd_g5_src.txt
set -u
ROOT=/ibex/project/c2383/CROCO_SETUP
B=$ROOT/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/57140579
O=$B/SOURCE/OCEAN
T=$ROOT/CONFIGS/CROCO_PARENT_D0/AUG2020_PRODUCTION31D_R4_MPI96_FROM_JUL_R1/croco.in
F=$O/bio_NChlPZD.F
test -f $F || { echo "STOP: $F missing"; exit 1; }

echo "== 1. bio_NChlPZD.F: header and parameter block (lines 1-110, licence comments dropped)"
sed -n '1,110p' $F | grep -v -E '^!=+|^! *$'
echo
echo "== 2. bio_NChlPZD.F: oxygen, remineralisation, sinking and sea-floor lines"
grep -n -i -E 'O2|oxygen|mu_D_N|remin|wSB|sink|bottom|FC\(|SB\(|DIAGNOSTICS_BIO|bioFlux|bioVSink|GasExcFlux|NumFluxTerms|NumVSinkTerms' $F | head -120
echo
echo "== 3. bio_NChlPZD.F: the sinking block in full (from the wSB assignments to the end of the vertical loop)"
L=$(grep -n 'wSB(1)' $F | head -1 | cut -d: -f1)
[ -n "$L" ] && sed -n "$((L-10)),$((L+120))p" $F
echo
echo "== 4. DIAGNOSTICS_BIO and DIAGNOSTICS_TS: where they are defined, switched and written"
grep -n -E 'DIAGNOSTICS_BIO|DIAGNOSTICS_TS|DIAGNOSTICS_VRT|DIAGNOSTICS_UV' $O/cppdefs.h $O/cppdefs_dev.h | head -40
grep -l -E 'DIAGNOSTICS_BIO' $O/*.F $O/*.h 2>/dev/null | xargs -n1 basename | tr '\n' ' '; echo
echo "-- param.h bio diagnostic counts:"
grep -n -E 'NumFluxTerms|NumVSinkTerms|NumGasExcTerms|ntrc_diabio|ntrc_diats|NumFluxTermsN|NumVSinkTermsN' $O/param.h | head -20
echo "-- ncscrum.h diagnostic file names and averaging switches:"
grep -n -i -E 'dia(g|bio)|ldefdia|nwrtdia|ntsdia|navgdia|dianame|dianame' $O/ncscrum.h | head -40
echo "-- read_inp.F: keywords for the diagnostic blocks:"
grep -n -i -E "'diag|keyword_diag|diagnostic|diags_|diagbio" $O/read_inp.F | head -30
echo
echo "== 5. croco.in template: diagnostic and biology blocks (with the line after each)"
grep -n -i -A3 -E '^(diag|bio|diagnostic|diags|diagbio|biology)' $T | head -60
echo
echo "== 6. Bio diagnostic variable names written to the output file (wrt/def files)"
for f in def_diags_bio.F wrt_diags_bio.F def_diags.F nf_fread.F; do
  [ -f $O/$f ] && { echo "-- $f:"; grep -n -E "vname|'[A-Za-z_]+'" $O/$f | grep -i -E 'flux|sink|gas|vname\(1' | head -25; }
done
echo
echo "G5_SRC_DONE"
