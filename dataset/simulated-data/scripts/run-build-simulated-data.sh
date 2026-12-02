#!/usr/bin/env bash

# Build a simulated read dataset. All files to run this script exist in this
# directory (or the parent directory).
# RUN ON DUG

set -euo pipefail

fd_die() {
    local msg=$1
    echo "$msg"
    exit 1
}

usage() {
    cat <<EOF
Usage: $(basename "$0") -g FASTA -c CHROM -o OUTDIR
    -g Reference FASTA
    -c Chromosome from reference FASTA
    -o Output directory
    -h Help

About
-------
Entry point to build sample-VCF + haplotypes and simulate WGBS sequence data.
EOF
    exit "${1:-0}"
}

while getopts ":c:o:g:h" opt; do
    case "${opt}" in
        g) GENOME="${OPTARG}" ;;
        c) CHROM="${OPTARG}" ;;
        o) OUTDIR="${OPTARG}" ;;        
        h) usage 0 ;;
        :) fd_die "Option -${OPTARG} requires an argument" ;;
        \?) fd_die "Unknown option: -${OPTARG}" ;;
    esac
done
shift $((OPTIND - 1))

[ -z "${GENOME}" ] && fd_die "Provide a reference genome (-g)..."
[ -z "${CHROM}" ] && fd_die "Provide a chromosome (-c)..."
[ -z "${OUTDIR}" ] && fd_die "Provide an output directory (outdir)..."

mkdir -p "${OUTDIR}"

# 0. Generate candidate sites
# echo -e "[scan-variant-scenarios]\tObtaining 'curated' positions"
# ./scan-variant-scenarios.py \
#     -f "${GENOME}" \
#     -b "${GENOME%.*}.cpg.bed" \
#     -c "${CHROM}" \
#     --min-gap 1000 \
#     -o "${OUTDIR}/scenarios.tsv"

# echo -e "[scenarios-to-expected-cpgs]\tBuilding 'expected' CpG table"
# ./scenarios-to-expected-cpgs.py \
#     -t "${OUTDIR}/scenarios.tsv" \
#     -g "${GENOME}" \
#     -o "${OUTDIR}/scenarios-expected-cpgs.csv" 

# 1. build dataset
# echo -e "[build-vcf-and-haplotypes]\tInserting SNPs into sequences"
# python3 build-vcf-and-haplotypes.py \
#     -g "${GENOME}" \
#     -c "${CHROM}" \
#     -t "${OUTDIR}/scenarios.tsv" \
#     -o "${OUTDIR}"

# 2. simulate reads
echo -e "[bsbolt]\tSimulate reads from haplotypes"
pids=()
for i in {1..2}; do
    bsbolt Simulate \
        -G "${OUTDIR}/haplotype_${i}.fa" \
        -O "${OUTDIR}/haplotype_${i}" \
        -PE \
        -RL 150 \
        -RD 15 \
        -FM 800 \
        -IM 500 \
        -SM 70 \
        -MR 0 \
        -RS ${i} \
        -overwrite &
    pids+=($!)
done

status=0
for pid in "${pids[@]}"; do
    wait "$pid" || status=$?
done
[[ $status -eq 0 ]] || fd_die "[bsbolt] Simulate failed (exit ${status})"

bgzip -@ 4 ${OUTDIR}/haplotype_*.fq

# Reheader FASTQ files (unique identifiers for each haplotype)
zcat < "${OUTDIR}/haplotype_1_1.fq.gz" | awk 'NR % 4 == 1 {sub(/^@/, "@hap1_")} 1' | bgzip -@ 4 > "${OUTDIR}/haplotype_1_reheader_R1.fastq.gz"
zcat < "${OUTDIR}/haplotype_1_2.fq.gz" | awk 'NR % 4 == 1 {sub(/^@/, "@hap1_")} 1' | bgzip -@ 4 > "${OUTDIR}/haplotype_1_reheader_R2.fastq.gz"

zcat < "${OUTDIR}/haplotype_2_1.fq.gz" | awk 'NR % 4 == 1 {sub(/^@/, "@hap2_")} 1' | bgzip -@ 4 > "${OUTDIR}/haplotype_2_reheader_R1.fastq.gz"
zcat < "${OUTDIR}/haplotype_2_2.fq.gz" | awk 'NR % 4 == 1 {sub(/^@/, "@hap2_")} 1' | bgzip -@ 4 > "${OUTDIR}/haplotype_2_reheader_R2.fastq.gz"

# 4. Aggregate hap1/2 FASTQ files
cat ${OUTDIR}/*reheader_R1.fastq.gz > "${OUTDIR}/simulated_R1.fastq.gz"
cat ${OUTDIR}/*reheader_R2.fastq.gz > "${OUTDIR}/simulated_R2.fastq.gz"

# # cleanup
rm -v ${OUTDIR}/haplotype_1_1.fq.gz ${OUTDIR}/haplotype_1_2.fq.gz
rm -v ${OUTDIR}/haplotype_2_1.fq.gz ${OUTDIR}/haplotype_2_2.fq.gz