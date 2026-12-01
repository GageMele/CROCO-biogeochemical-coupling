#!/bin/bash
# D0 NPZD round G3e: read-only. Shows exactly how TS_VADV_FCT (positive-definite vertical advection)
# is wired into CROCO 2.1.3, so it can be switched on for the bio tracers only. Writes nothing.
#   bash g3e_fct.sh 2>&1 | tee $HOME/d0_npzd_g3e.txt
O=/ibex/project/c2383/CROCO_SETUP/BUILDS/CROCO_PARENT_D0/D0_NPZD_R1_MPI96_12X8/56774108/SOURCE/OCEAN
echo "== 1. cppdefs_dev.h lines 470-525 (bio and tracer vertical advection defaults)"
sed -n 470,525p $O/cppdefs_dev.h | cat -n | sed 's/^/   /'
echo
echo "== 2. step3d_t.F lines 100-140"
sed -n 100,140p $O/step3d_t.F
echo
echo "== 3. step3d_t.F lines 440-640 (vertical advection and the FCT include)"
sed -n 440,640p $O/step3d_t.F
echo
echo "== 4. FCT.h from line 60 to the end"
sed -n '60,$p' $O/FCT.h
echo
echo "== 5. isalt / itemp / ntrc_bio definitions"
grep -n -E 'isalt *=|itemp *=|iNO3_ *=|parameter *\(.*isalt' $O/param.h | head
echo
echo "G3E_FCT_DONE"
