#!/bin/bash
# usage: ./run_highland.sh <exe> <outdir> [N]   (N muons per configuration, default 50000)
EXE=$(readlink -f $1); OUT=$2; N=${3:-50000}; mkdir -p $OUT
for mat in G4_Al G4_Fe G4_Pb; do
  case $mat in G4_Al) TS="10 30 100 300";; G4_Fe) TS="2 6 20 60";; G4_Pb) TS="0.6 2 6 20";; esac
  for t in $TS; do for p in 1 3 10; do
    f=$OUT/${mat}_${t}_${p}.csv; [ -f $f ] || $EXE $mat $t $p $N $f > /dev/null 2>&1; echo $mat $t $p done
  done; done
done
