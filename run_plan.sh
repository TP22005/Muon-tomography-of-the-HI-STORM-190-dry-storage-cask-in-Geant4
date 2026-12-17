#!/bin/bash
# usage: ./run_plan.sh <exe> <outdir> [EVENTS=240000]   (skip-aware: finished samples are not repeated; stop any time with pkill -f run_plan.sh; pkill -x full)
EXE=$(readlink -f "$1"); OUT=$2; EV=${3:-240000}; TH=$(nproc)
TPL=$(dirname "$EXE")/../macros/sample.mac.in; [ -f "$TPL" ] || TPL=$(dirname "$EXE")/macros/sample.mac.in
mkdir -p "$OUT"
run() { d="$OUT/$1"; [ -f "$d/exposure.txt" ] && return
  mkdir -p "$d"; sed -e "s/@THREADS@/$TH/" -e "s/@SEED1@/$2/" -e "s/@SEED2@/$(( $2 * 7 + 3 ))/" \
      -e "s|@MISSING@|$3|" -e "s/@EVENTS@/$EV/" "$TPL" > "$d/run.mac"
  ( cd "$d" && "$EXE" run.mac > run.log 2>&1 ); echo "$(date +%H:%M) $1 done: $(cat $d/exposure.txt)"; }
# scenario name -> macro lines (placed before /run/initialize)
declare -A SC
SC[test]='/cask/missingAssembly 0'
SC[empty]='/cask/empty true'
SC[miss1_near]='/cask/missingAssembly 27'
SC[miss1_far]='/cask/missingAssembly 29'
SC[miss2]='/cask/missingAssembly 0\n/cask/missingAssembly 1'
SC[miss4]='/cask/missingAssembly 0\n/cask/missingAssembly 1\n/cask/missingAssembly 2\n/cask/missingAssembly 3'
SC[dummy_steel]='/cask/dummyMaterial G4_STAINLESS-STEEL\n/cask/dummyAssembly 0'
SC[dummy_lead]='/cask/dummyMaterial G4_Pb\n/cask/dummyAssembly 0'
seed=3000
sample() { s=$1; i=$2; seed=$(( 2000 + i + 100 * $(echo -n $s | cksum | cut -c1-3) % 9000 ))
  if [ "$s" = template ]; then run template_$i $((1000+i)) ""; else
    n=$s; [ "$s" = test ] && run test_$i $((2000+i)) "${SC[$s]}" || run scen_${s}_$i $seed "${SC[$s]}"; fi; }
for i in 1 2 3 4 5 6; do sample template $i; done          # reference ensemble
for i in 1 2 3; do sample test $i; done                    # centre missing (paper scenario)
for i in 1 2; do for s in empty miss1_near miss1_far miss2 miss4 dummy_steel dummy_lead; do sample $s $i; done; done
for i in 4 5; do sample test $i; done
for i in 7 8; do sample template $i; done
for i in 3; do for s in empty miss1_near miss1_far miss2 miss4 dummy_steel dummy_lead; do sample $s $i; done; done
echo ALL DONE
