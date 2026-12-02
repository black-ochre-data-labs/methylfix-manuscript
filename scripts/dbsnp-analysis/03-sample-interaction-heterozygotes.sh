#!/usr/bin/env bash
# <SBATCH CONTENT HERE>

# Usage
# sbatch --export=ALL,OFFSET=1000 submission.sh

DIR="/home/${USER}/al-biohub/methylfix/manuscript/dataset"
RESULTS="${DIR}/analyses/dbSNP-analysis/results/sample_overlaps"
mkdir -p "${RESULTS}"

# CpG Sets
CPG_IN_DBSNP="${RESULTS}/../cpg_sets/cpgs_overlapping_dbsnp.bed"

# Set dynamically for each sample
IDS="${DIR}/analyses/methylfix-1kgp-nygc/sample-ids.txt"
DIR_MF="${DIR}/analyses/methylfix-1kgp-nygc/results"

INT=$((SLURM_ARRAY_TASK_ID + OFFSET))
ID=$(sed -n "${INT}p" "${IDS}")
ALL_CPGS="${DIR_MF}/${ID}/${ID}.all_cpgs.tsv.gz"

echo -e "Sample: ${ID}"
echo -e "\t-SLURM: ${SLURM_ARRAY_TASK_ID}"
echo -e "\t-Actual SLURM: ${INT}"

# Heterozygous reference CpGs classified by methylfix and dbSNP status
HET_TMP=$(mktemp \
    "${RESULTS}/${ID}.heterozygotes.XXXXXX.bed"
)
trap 'rm -f "${HET_TMP}"' EXIT

gzip -dc "${ALL_CPGS}" |
awk 'BEGIN { FS = OFS = "\t" }
    NR == 1 { next }
    $8 != "het" { next }
    $4 != "false" { next }
    $6 != "false" { next }
    $5 == "confounding" {
        print $1, $2, $3, $5
        next
    }
    $5 == "non-confounding" && $7 == "false" {
        print $1, $2, $3, $5
    }
' > "${HET_TMP}"

bedtools intersect \
    -a "${HET_TMP}" \
    -b "${CPG_IN_DBSNP}" \
    -f 1.0 \
    -r \
    -c |
awk -v sample="${ID}" 'BEGIN { FS = OFS = "\t" }
    {
        status = $5 > 0 ? "masked" : "retained"
        count[$4, status]++
    }
    END {
        for (key in count) {
            split(key, fields, SUBSEP)
            print sample, fields[1], fields[2], count[key]
        }
    }
' > "${RESULTS}/${ID}.heterozygotes.tsv"