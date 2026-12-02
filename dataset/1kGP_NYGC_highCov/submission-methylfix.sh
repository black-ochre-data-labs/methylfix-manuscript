#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

# How to use
# sbatch --export=ALL,OFFSET=1000 submission.sh

module load Python/3.13.5-GCCcore-14.3.0

DIR="/home/${USER}/al-biohub/methylfix"
CHROMS="${DIR}/manuscript/dataset/chromosomes.txt"
VCFS="${DIR}/manuscript/dataset/1kgp_nygc/sample_vcfs"
REF="${DIR}/manuscript/dataset/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa"
OUT="${DIR}/manuscript/dataset/analyses/methylfix-1kgp-nygc/results"

mkdir -p "${OUT}"

ID=$((SLURM_ARRAY_TASK_ID + OFFSET))
SAMPLE=$(sed -n "${ID}p" sample-ids.txt)
VCF=${VCFS}/${SAMPLE}.vcf.gz

source "${DIR}/.venv/bin/activate"

echo "SAMPLE: ${SAMPLE}"
echo -e "\t- Array: ${ID} (actual SLURM array ID: ${SLURM_ARRAY_TASK_ID})"
echo -e "\t- Machine: ${SLURM_JOB_NODELIST}"

if [[ ! -f ${VCF} ]]; then
    echo "Stopping: VCF not on Phoenix"
    exit 0
fi

if [[ -f "${OUT}/${SAMPLE}/${SAMPLE}.ok" ]]; then
    echo "Skipping: ${SAMPLE}"
    exit 0
fi

methylfix run \
    -r "${REF}" \
    -i "${VCF}" \
    -o "${OUT}/${SAMPLE}" \
    -p "${SAMPLE}" \
    -b "${CHROMS}"

# Cleanup
rm "${OUT}/${SAMPLE}/${SAMPLE}_GRCh38_full_analysis_set_plus_decoy_hla.fa"
rm "${OUT}/${SAMPLE}/${SAMPLE}_GRCh38_full_analysis_set_plus_decoy_hla.fa.fai"
rm "${OUT}/${SAMPLE}/bed/${SAMPLE}.shared_ref.bed.gz"

touch "${OUT}/${SAMPLE}/${SAMPLE}.ok"

deactivate
