#!/bin/bash
# Experiments C (prior [50,90], 4000 reps) and D (prior [40,100], 4800 reps). Seeds: C 5000+i, D 6000+i (i enumerates cells in loop order).
cd "$(dirname "$0")/.."
i=0
for exp in C D; do
 if [ $exp = C ]; then lo=50; hi=90; reps=4000; base=5000; else lo=40; hi=100; reps=4800; base=6000; fi
 for sm in fixed tied; do for nf in 0.05 0.1 0.2; do for f in 0.0 0.3; do
  i=$((i+1)); echo python3 exp2/prior_avg.py $nf $f $lo $hi $reps $((base+i)) $sm results/exp$exp/pa_nf${nf}_f${f}_${sm}.json
 done; done; done
done
