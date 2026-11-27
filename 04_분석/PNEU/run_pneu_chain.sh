#!/bin/bash
# run_pneu_chain.sh - Runs the full analysis chain (panel versions, principal model, multiverse blocks, sensitivity versions, maps, sensitivity suite). Set ST_GRAPH to the 593-edge adjacency graph.
# Part of the code for: Analysis code for a district-level Bayesian spatiotemporal study of pneumonia deaths in Korea, 2011-2024. License: MIT.
set -u
SK="${ST_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}"; SC="$SK/01_스크립트"; L="$SK/04_분석/PNEU"; T=PNEU; RS="$SC/rslot.sh"
export TAG=$T ST_THREADS=1 SK_RSLOTS="${SK_RSLOTS:-2}" ST_GRAPH="${ST_GRAPH:?set ST_GRAPH}"
RC="$L/run_pneu_rc.log"; rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RC"; }; LG="$L/logs"; mkdir -p "$LG"
for V in main s577 s2 sc x2021 y1524 x2011; do (cd "$SK" && ST_VER=$V python3 01_스크립트/80_build_disease_panel_v.py $T) > "$LG/80_$V.log" 2>&1; rcl "80_$V" $?; done
cd "$SC"
ST_VER=main ST_MV_DEFER=1 ST_MV_PARTS=4 $RS Rscript 81_fit_inla_pneu.R $T > "$LG/81_main.log" 2>&1 & P81=$!
while [ ! -f "$L/results_main/S7_multiverse_specs.csv" ]; do sleep 5; kill -0 $P81 2>/dev/null || break; done
P=(); for R in 1-50 51-100 101-150 151-200; do ST_VER=main ST_MV_RANGE=$R $RS Rscript 81_fit_inla_pneu.R $T > "$LG/81_mv_$R.log" 2>&1 & P+=($!); sleep 3; done
ST_VER=main $RS Rscript 81R_pneu_refit_lik.R $T > "$LG/81R.log" 2>&1 & P81R=$!
for V in s577 s2 sc x2021 y1524 x2011; do ( [ $V = s577 ] && unset ST_GRAPH; ST_VER=$V ST_MV_N=2 ST_SENS_LITE=1 $RS Rscript 81_fit_inla_pneu.R $T ) > "$LG/81_$V.log" 2>&1 & P+=($!); sleep 2; done
wait $P81; rcl 81_main $?
for p in "${P[@]}"; do wait $p; done; rcl 81_blocks_and_sensitivity 0
ST_VER=main ST_MV_PARTS=4 $RS Rscript 81_fit_inla_pneu.R $T > "$LG/81_merge.log" 2>&1; rcl 81_multiverse_merge $?
wait $P81R; rcl 81R $?
(cd "$SK" && python3 01_스크립트/87_window_grid.py $T main) > "$LG/87.log" 2>&1; rcl 87_window_grid $?
for G in nb struct kh review; do ST_VER=main TAG=$T $RS Rscript 88k_struct_kh.R $G > "$LG/88k_$G.log" 2>&1; rcl "88k_$G" $?; done
(cd "$SK" && python3 01_스크립트/88g_sens_prep.py $T main DROWN,TRANS) > "$LG/88gprep.log" 2>&1; rcl 88g_sens_prep $?
for G in 1 2 3 4 5 6; do TAG=$T ST_VER=main NCO=DROWN,TRANS GROUP=$G $RS Rscript 88g_sens_suite.R > "$LG/88g_$G.log" 2>&1; rcl "88g_$G" $?; done
TAG=$T ST_VER=main WHICH=rsr $RS Rscript 88x_posthoc_extra.R > "$LG/88x.log" 2>&1; rcl 88x_rsr $?
TAG=$T ST_VER=main WHICH=bnd DROPREG='대구시군위군|세종시세종시|충청북도청주시|경기도부천시' $RS Rscript 88x_posthoc_extra.R > "$LG/88x_bnd.log" 2>&1; rcl 88x_bnd $?
TAG=$T ST_VER=main REV=ext__influenza_vaccination_rate,general_hospitals_per_100k AXIS='{"care":["ltc_hospitals_per_100k_65","general_hospitals_per_100k"],"host":["current_smoking_rate","ext__chewing_discomfort_65plus"]}' MBP=ext__ill_defined_death_share MBP_PANEL=panel_PNEU_main.csv $RS Rscript 88r_reverse_check.R > "$LG/88r.log" 2>&1; rcl 88r $?
(cd "$L" && python3 90_pneu_numbers.py) > "$LG/90.log" 2>&1; rcl 90_numbers $?
echo ALL_DONE
