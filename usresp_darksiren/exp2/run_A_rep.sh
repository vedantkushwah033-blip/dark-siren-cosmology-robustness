#!/bin/bash
# Experiment A independent-seed replicate (same design as run_A.sh, seeds 9001-9004; 5% and 10% noise only).
cd "$(dirname "$0")/.."; i=0
for nf in 0.05 0.1; do for f in 0.3 0.0; do i=$((i+1)); echo python3 exp2/detect_full.py $nf $f 2000 200 $((9000+i)) results/expA_rep/rep_nf${nf}_f${f}; done; done
