#!/bin/bash
# Experiment A full: 2000 reps, B=200, truth 70, zh 0.035. Seeds 8000+i.
cd "$(dirname "$0")/.."; i=0
for nf in 0.05 0.1 0.2; do for f in 0.3 0.0; do i=$((i+1)); echo python3 exp2/detect_full.py $nf $f 2000 200 $((8000+i)) results/expA_full/full_nf${nf}_f${f}; done; done
