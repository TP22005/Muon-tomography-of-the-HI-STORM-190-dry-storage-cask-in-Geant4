#!/bin/bash
# usage: ./run_all.sh <exe> <outdir> [N_TEMPLATE=8] [N_TEST=8] [MISSING_INDEX=0] [EVENTS=240000]
# One sample = EVENTS events (~30 min of equivalent exposure, see exposure.txt in each folder).
EXE=$(readlink -f "$1"); OUT=$2; NT=${3:-8}; NS=${4:-8}; MISS=${5:-0}; EV=${6:-240000}
TH=$(nproc); TPL=$(dirname "$EXE")/macros/sample.mac.in
[ -f "$TPL" ] || TPL=$(dirname "$EXE")/../macros/sample.mac.in
mkdir -p "$OUT"
run() { # name seed missingline
  d="$OUT/$1"; [ -f "$d/exposure.txt" ] && { echo "skip $1"; return; }
  mkdir -p "$d"; sed -e "s/@THREADS@/$TH/" -e "s/@SEED1@/$2/" -e "s/@SEED2@/$(( $2 * 7 + 3 ))/" \
      -e "s|@MISSING@|$3|" -e "s/@EVENTS@/$EV/" "$TPL" > "$d/run.mac"
  ( cd "$d" && "$EXE" run.mac > run.log 2>&1 ); echo "$1 done: $(cat $d/exposure.txt)"
}
for i in $(seq 1 $NT); do run template_$i $((1000+i)) ""; done
for i in $(seq 1 $NS); do run test_$i $((2000+i)) "/cask/missingAssembly $MISS"; done
echo ALL DONE
