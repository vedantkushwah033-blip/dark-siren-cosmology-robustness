#!/bin/bash
# Experiment B cells. Seeds 7000+i. Original conditions (truth 70, zh 0.035) are in results/primary_*.json and are not rerun.
cd "$(dirname "$0")/.."; i=0
for nf in 0.05 0.1; do
 for spec in "60 0.3 0.035" "80 0.3 0.035" "70 0.3 0.025" "60 0.0 0.035" "80 0.0 0.035"; do
  set -- $spec; i=$((i+1)); echo python3 exp2/mc_general.py $1 $nf $2 $3 2000 $((7000+i)) results/expB/gen_t$1_nf${nf}_f$2_zh$3.json
 done; done
