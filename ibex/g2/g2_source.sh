#!/bin/bash
# D0 NPZD round G2, part 1: READ-ONLY.
# Shows the G1 build result, then the exact CROCO 2.1.3 code that reads the NPZD
# tracers at the start (get_initial.F) and at the open boundaries (get_bry_bio.F),
# the analytical and nudging paths, and the full NChlPZD parameter block.
# These decide how the G3 start and boundary files must be written.
#
#   bash /ibex/project/c2383/CROCO_SETUP/WORK/D0_NPZD_R1/g2_source.sh 2>&1 | tee $HOME/d0_npzd_g2.txt

ROOT=/ibex/project/c2383/CROCO_SETUP
W=$ROOT/WORK/D0_NPZD_R1
O=$ROOT/BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017/SOURCE/OCEAN
sec() { echo; echo "===== $* ====="; }
code() { grep -v -E '^[!cC*]|^[[:space:]]*!|^[[:space:]]*$' "$1"; }   # drop comment and blank lines

sec "1. G1 build job"
sacct -j 56773084 -n -X --format=JobID,JobName%12,State,Elapsed,MaxRSS
L=$(ls -t $W/logs/g1_build_*.out 2>/dev/null | head -1); echo "log: $L"
[ -n "$L" ] && tail -45 "$L"

sec "2. get_bry_bio.F: boundary variable and time names for bio tracers"
wc -l $O/get_bry_bio.F
code $O/get_bry_bio.F | grep -n -E "ifdef|ifndef|if defined|elif|endif|nf_inq_varid|_time|_south|_north|vname|indx|lstr|lvar|itrc|bry_id|bry_file|stop|ierr.ne|may_day|cycle" | head -120

sec "3. get_initial.F: tracer loop and what happens when a tracer is missing"
grep -n -E "do itrc|itrc=|indxT\+itrc|vname\(1,indxT|ANA_INITIAL|BIOLOGY|got_t|ierr.ne.nf_noerr|may_day|t\(.*itrc" $O/get_initial.F | head -40
n=$(grep -n -E "do itrc" $O/get_initial.F | head -1 | cut -d: -f1)
[ -n "$n" ] && { echo "-- get_initial.F lines $n..$((n+40)):"; sed -n "${n},$((n+40))p" $O/get_initial.F; }

sec "4. Analytical bio start (ana_initial.F) and nudging (set_nudgcof.F)"
grep -n -B2 -A28 "BIO_NChlPZD" $O/ana_initial.F | head -70
grep -n -B4 -A14 "BIOLOGY" $O/set_nudgcof.F | head -40

sec "5. read_inp.F: biology keyword and tracer-list parsing"
grep -n -B2 -A14 "'biology'" $O/read_inp.F | head -40
grep -n -E "wrtT|wrtT_avg|tnu2|Akt_bak|NT\)" $O/read_inp.F | head -20

sec "6. bio_NChlPZD.F: full parameter block and sinking/oxygen code"
sed -n '30,62p' $O/bio_NChlPZD.F
grep -n -E "wPhyt|wDet|Sinking|bottom|O2satu|Kv_O2|GasExc|stflx|srflx" $O/bio_NChlPZD.F | head -30

sec "7. biology.F: when biology is called and with which time step"
code $O/biology.F | head -60

echo; echo "G2_SOURCE_DONE $(date -u +%FT%TZ)"
