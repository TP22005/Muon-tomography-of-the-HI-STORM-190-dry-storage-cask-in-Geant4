#!/bin/bash
# usage: ./run_short.sh <exe> <outdir>   (skip-aware: finished samples are never repeated; stop: pkill -f run_short.sh; pkill -x full)
EXE=$(readlink -f "$1"); OUT=$2; TH=$(nproc)
TPL=$(dirname "$EXE")/../macros/sample.mac.in; mkdir -p "$OUT"
run() { d="$OUT/$1"; [ -f "$d/exposure.txt" ] && return; rm -rf "$d"; mkdir -p "$d"
  sed -e "s/@THREADS@/$TH/" -e "s/@SEED1@/$2/" -e "s/@SEED2@/$(( $2 * 7 + 3 ))/" -e "s|@MISSING@|$4|" -e "s/@EVENTS@/$3/" "$TPL" > "$d/run.mac"
  ( cd "$d" && "$EXE" run.mac > run.log 2>&1 ); echo "$(date +%H:%M) $1: $(cat $d/exposure.txt)"; }
M2='/cask/missingAssembly 0\n/cask/missingAssembly 1'
M4='/cask/missingAssembly 0\n/cask/missingAssembly 1\n/cask/missingAssembly 2\n/cask/missingAssembly 3'
ST='/cask/dummyMaterial G4_STAINLESS-STEEL\n/cask/dummyAssembly 0'; PB='/cask/dummyMaterial G4_Pb\n/cask/dummyAssembly 0'
# round 1: reference + every scenario once
for i in 1 2 3 4; do run template_$i $((1000+i)) 240000 ""; done
run scen_empty_1 11 120000 '/cask/empty true'
run test_1 12 240000 '/cask/missingAssembly 0'
run scen_miss2_1 13 120000 "$M2";  run scen_miss4_1 14 120000 "$M4"
run scen_miss1_near_1 15 120000 '/cask/missingAssembly 27'; run scen_miss1_far_1 16 120000 '/cask/missingAssembly 29'
run scen_dummy_steel_1 17 120000 "$ST"; run scen_dummy_lead_1 18 120000 "$PB"
# round 2
run test_2 19 240000 '/cask/missingAssembly 0'
run scen_empty_2 20 120000 '/cask/empty true'; run scen_miss2_2 21 120000 "$M2"; run scen_miss4_2 22 120000 "$M4"
# round 3
run template_5 1005 240000 ""; run test_3 23 240000 '/cask/missingAssembly 0'
run scen_miss1_near_2 24 120000 '/cask/missingAssembly 27'; run scen_miss1_far_2 25 120000 '/cask/missingAssembly 29'
run scen_dummy_steel_2 26 120000 "$ST"; run scen_dummy_lead_2 27 120000 "$PB"
run test_4 28 240000 '/cask/missingAssembly 0'; run template_6 1006 240000 ""
echo ALL DONE
