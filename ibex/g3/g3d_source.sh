#!/bin/bash
# D0 NPZD round G3d: read-only look at how CROCO 2.1.3 advects the bio tracers vertically and what
# positive-definite options it has. Reads the NPZD build's source copy; writes nothing.
#   bash g3d_source.sh 2>&1 | tee $HOME/d0_npzd_g3d.txt
B=/ibex/project/c2383/CROCO_SETUP/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/56774108
O=$B/SOURCE/OCEAN
echo "== 1. every cpp key with FCT, VADV or WENO, and where it is used"
grep -ohE '\b[A-Z0-9_]*(FCT|VADV|WENO)[A-Z0-9_]*\b' $O/*.F $O/*.h | sort | uniq -c | sort -rn | head -40
echo
echo "== 2. cppdefs_dev.h / set_global_definitions.h lines on BIO, VADV, FCT, WENO, splines"
for f in $O/cppdefs_dev.h $O/set_global_definitions.h $O/cppdefs.h; do
  [ -f $f ] && grep -n -E 'BIO_|VADV|FCT|WENO|SPLINES|AKIMA|PASSIVE|positiv' $f | sed "s#^#$(basename $f):#" | head -60
done
echo
echo "== 3. step3d_t.F: vertical advection section (lines that choose the scheme, with 3 lines of context)"
grep -n -E 'VADV|FCT|WENO|itrc *\.(gt|ge|le|lt)\. *(isalt|itemp|NT)|SPLINES|AKIMA' $O/step3d_t.F | head -60
echo "-- step3d_t.F lines 640-780:"
sed -n 640,780p $O/step3d_t.F
echo
echo "== 4. FCT.h header and who includes it"
head -60 $O/FCT.h
grep -ln 'FCT.h' $O/*.F $O/*.h
echo
echo "== 5. bio_NChlPZD.F: how tracers are copied in and written back (positivity handling)"
sed -n 130,200p $O/bio_NChlPZD.F
echo "-- write-back lines:"
grep -n -E 't\(i,j,k,nnew,|t\(i,j,k,nstp,|Bio_bak|Bio\(i,k,itrc\) *=' $O/bio_NChlPZD.F | head -30
echo
echo "== 6. tracer budget diagnostics available (DIAGNOSTICS_TS / DIAGNOSTICS_BIO)"
grep -l -E 'DIAGNOSTICS_TS|DIAGNOSTICS_BIO' $O/*.F | xargs -r -n1 basename | tr '\n' ' '; echo
grep -n -E 'DIAGNOSTICS_TS|DIAGNOSTICS_BIO|DIAGNOSTICS_TS_ADV|DIAGNOSTICS_TS_MLD' $O/cppdefs.h $O/cppdefs_dev.h 2>/dev/null | head -20
echo
echo "G3D_SOURCE_DONE"
