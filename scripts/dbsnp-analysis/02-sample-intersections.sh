#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

# Usage
# sbatch --export=ALL,OFFSET=1000 submission.sh

DIR="/home/${USER}/al-biohub/methylfix/manuscript/dataset"
RESULTS="${DIR}/analyses/dbSNP-analysis/results/sample_overlaps"
mkdir -p "${RESULTS}"

# CpG Sets
CPG_IN_DBSNP="${RESULTS}/../cpg_sets/cpgs_overlapping_dbsnp.bed"
CPG_OUT_DBSNP="${RESULTS}/../cpg_sets/cpgs_not_overlapping_dbsnp.bed"

# Set dynamically for each sample
IDS="${DIR}/analyses/methylfix-1kgp-nygc/sample-ids.txt"
DIR_MF="${DIR}/analyses/methylfix-1kgp-nygc/results"

INT=$((SLURM_ARRAY_TASK_ID + OFFSET))
ID=$(sed -n "${INT}p" "${IDS}")
STRICT="${DIR_MF}/${ID}/bed/${ID}.core_strict.bed.gz"
RELAXED="${DIR_MF}/${ID}/bed/${ID}.core_relaxed.bed.gz"

echo -e "Sample: ${ID}"
echo -e "\t-SLURM: ${SLURM_ARRAY_TASK_ID}"
echo -e "\t-Actual SLURM: ${INT}"

# For a given Sample

# Relaxed data
N_OUT=$(wc -l < "${CPG_OUT_DBSNP}")
N_IN=$(wc -l < "${CPG_IN_DBSNP}")

N_BOTH_RETAINED=$(
    bedtools intersect -a "${CPG_OUT_DBSNP}" -b "${RELAXED}" -f 1.0 -r -u | wc -l
)

N_METHYLFIX_ONLY=$(
    bedtools intersect -a "${CPG_IN_DBSNP}" -b "${RELAXED}" -f 1.0 -r -u | wc -l
)

N_DBSNP_ONLY=$((N_OUT - N_BOTH_RETAINED))
N_BOTH_EXCLUDED=$((N_IN - N_METHYLFIX_ONLY))

# Strict
N_BOTH_RETAINED_STRICT=$(
    bedtools intersect -a "${CPG_OUT_DBSNP}" -b "${STRICT}" -f 1.0 -r -u | wc -l
)

N_METHYLFIX_ONLY_STRICT=$(
    bedtools intersect -a "${CPG_IN_DBSNP}" -b "${STRICT}" -f 1.0 -r -u | wc -l
)

N_DBSNP_ONLY_STRICT=$((N_OUT - N_BOTH_RETAINED_STRICT))
N_BOTH_EXCLUDED_STRICT=$((N_IN - N_METHYLFIX_ONLY_STRICT))

# Write lines
# sample,dataset,both_retained,methylfix_only,dbsnp_only,both_excluded
echo -e "${ID},relaxed,${N_BOTH_RETAINED},${N_METHYLFIX_ONLY},${N_DBSNP_ONLY},${N_BOTH_EXCLUDED}" > "${RESULTS}/${ID}.csv"
echo -e "${ID},strict,${N_BOTH_RETAINED_STRICT},${N_METHYLFIX_ONLY_STRICT},${N_DBSNP_ONLY_STRICT},${N_BOTH_EXCLUDED_STRICT}" >> "${RESULTS}/${ID}.csv"