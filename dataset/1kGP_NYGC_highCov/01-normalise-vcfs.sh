#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

set -euo pipefail

# How to use
# sbatch --export=ALL,OFFSET=1000 submission.sh

DIR="/home/${USER}/al-biohub/methylfix"
VCFS="${DIR}/manuscript/dataset/1kgp_nygc/sample_vcfs"
OUT="${DIR}/manuscript/dataset/1kgp_nygc/normalised_vcfs"

mkdir -p "${OUT}"

ID=$((SLURM_ARRAY_TASK_ID + OFFSET))
SAMPLE=$(sed -n "${ID}p" sample-ids.txt)
VCF=${VCFS}/${SAMPLE}.vcf.gz

echo "SAMPLE: ${SAMPLE}"
echo -e "\t- Array: ${ID} (actual SLURM array ID: ${SLURM_ARRAY_TASK_ID})"
echo -e "\t- Machine: ${SLURM_JOB_NODELIST}"

eval "$(micromamba shell hook --shell=bash)"
micromamba activate bcftools

bcftools norm -d all -o "${OUT}/${SAMPLE}.vcf.gz" "${VCF}"
tabix -f "${OUT}/${SAMPLE}.vcf.gz"

micromamba deactivate
