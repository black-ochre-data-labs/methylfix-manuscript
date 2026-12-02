#!/usr/bin/env bash

DIR="/home/${USER}/al-biohub/methylfix/manuscript/dataset"
REF="${DIR}/reference/GRCh38_full_analysis_set_plus_decoy_hla.cpg.autosomes.bed"
DBSNP="${DIR}/dbsnp/dbSnp155Common-autosomes.bed.gz"

RESULTS="${DIR}/analyses/dbSNP-analysis/results/cpg_sets"
mkdir -p "${RESULTS}"

# Hg38 CpGs overlapping dbSNP
bedtools intersect \
    -a "${REF}" \
    -b "${DBSNP}" \
    -u > "${RESULTS}/cpgs_overlapping_dbsnp.bed"

# Reference CpGs retained after dbSNP mask
bedtools intersect \
    -a "${REF}" \
    -b "${DBSNP}" \
    -v > "${RESULTS}/cpgs_not_overlapping_dbsnp.bed"