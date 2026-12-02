#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

set -euo pipefail

DIR="/home/${USER}/al-biohub/methylfix"
OUT="${DIR}/manuscript/dataset/analyses/methylfix-1kgp-nygc/results"
FOFN="all_cpgs.fofn"

rm -f "${OUT}/1kgp-cpg-summary.tsv"
echo -e "sample\tn\thom_created\tclassification\tde_novo\toffset_cpg\tgenotype" \
  > "${OUT}/1kgp-cpg-summary.tsv"

summarise() {
  SAMPLE_ID=$(basename "$1" .all_cpgs.tsv.gz)
  gzip -dc "$1" |
  awk -v sid="$SAMPLE_ID" 'BEGIN{FS=OFS="\t"}
      NR==1{next}
      {k=$4 FS $5 FS $6 FS $7 FS $8; c[k]++}
      END{for (k in c) print sid, c[k], k}'
}

export -f summarise
parallel --joblog "${OUT}/parallel.log" -j 24 --group --halt soon,fail=1 \
  summarise {} :::: "${FOFN}" >> "${OUT}/1kgp-cpg-summary.tsv"
