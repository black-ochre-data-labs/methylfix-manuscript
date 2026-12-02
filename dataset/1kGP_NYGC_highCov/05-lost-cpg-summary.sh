#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

set -euo pipefail

DIR="/home/${USER}/al-biohub/methylfix"
OUT="${DIR}/manuscript/dataset/analyses/methylfix-1kgp-nygc/results"
FOFN="all_cpgs.fofn"

export OUT

rm -f "${OUT}/1kgp-lost-cpg-summary.tsv"
echo -e "sample\tn" \
  > "${OUT}/1kgp-lost-cpg-summary.tsv"

summarise() {
  SAMPLE_ID=$(basename "$1" .all_cpgs.tsv.gz)
  DATA="${OUT}/${SAMPLE_ID}/bed/${SAMPLE_ID}.lost.bed.gz"
  
  COUNT=$(zcat ${DATA} | wc -l)
  echo -e "${SAMPLE_ID}\t${COUNT}"
}

export -f summarise
parallel --joblog "${OUT}/parallel.log" -j 24 --group --halt soon,fail=1 \
  summarise {} :::: "${FOFN}" >> "${OUT}/1kgp-lost-cpg-summary.tsv"
