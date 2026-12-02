#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

DIR="/home/${USER}/al-biohub/methylfix/manuscript/dataset"
SHEETS="${DIR}/1kgp_nygc/sample-sheets"
OUT="${DIR}/analyses/methylfix-1kgp-nygc/results"

TSV=$(fd .tsv "${SHEETS}" | tr '\n' ' ' | cut -d ' ' -f "${SLURM_ARRAY_TASK_ID}")
BN=$(basename "${TSV}" .tsv)

rm -f "${BN}.fofn"
touch "${BN}.fofn"

while IFS=$'\t' read -r SAMPLE _; do
    echo "${OUT}/${SAMPLE}/${SAMPLE}.all_cpgs.tsv.gz" >> "${BN}.fofn"
done < "${TSV}"

rs-cpgset -fofn "${BN}.fofn" -output "${OUT}/${BN}_cpgset.tsv.gz"
