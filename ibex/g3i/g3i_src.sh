#!/bin/bash
# D0 NPZD round G3i: read-only. FCT removed the NaN but not all negatives. Does the tracer PREDICTOR step
# (pre_step3d) still advect the bio tracers vertically with splines, unlimited? Its result t(:,:,:,3) is
# what FCT.h uses for its low-order flux and its min/max bounds, so negatives there pass straight through.
# Prints the relevant source of the guarded FCT build. Writes nothing.
#   bash g3i_src.sh 2>&1 | tee $HOME/d0_npzd_g3i_src.txt
O=/ibex/project/c2383/CROCO_SETUP/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/56933386/SOURCE/OCEAN
echo "== 1. which files include compute_vert_tracer_fluxes.h or FCT.h"
grep -n -E 'include *"(compute_vert_tracer_fluxes|FCT)\.h"' $O/*.F $O/*.h | sed "s#$O/##"
echo
echo "== 2. compute_vert_tracer_fluxes.h (whole file, without the licence header)"
sed -n '12,$p' $O/compute_vert_tracer_fluxes.h
echo
echo "== 3. pre_step3d.F: tracer part around the vertical flux and the t(...,nnew) update"
P=$O/pre_step3d.F
grep -n -E 'compute_vert_tracer_fluxes|do itrc|t\(i,j,k,nnew,itrc\) *=|FC\(i,k\)-FC\(i,k-1\)|BIO_HADV_WENO5|itrc.gt|itrc.le|Hz_half|nnew' $P | head -60
L=$(grep -n 'compute_vert_tracer_fluxes' $P | head -1 | cut -d: -f1)
[ -n "$L" ] && { echo "-- pre_step3d.F lines $((L-30)) to $((L+70)):"; sed -n "$((L-30)),$((L+70))p" $P; }
echo
echo "== 4. step3d_t.F as compiled into the guarded build: the FCT block and the 6 lines before it"
grep -n -B6 -A8 'itrc.gt.isalt' $O/step3d_t.F | head -30
echo
echo "G3I_SRC_DONE"
