#!/usr/bin/env bash

# Downloading phased-VCF sets by chromosome
DL_PATH='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV'

mkdir 1kgp_vcfs; cd 1kgp_vcfs || exit 1

wget "${DL_PATH}/20220804_manifest.txt"

for i in {2..22}; do
    VCF="1kGP_high_coverage_Illumina.chr${i}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    TBI="${VCF}.tbi"

    wget "${DL_PATH}/${VCF}"
    wget "${DL_PATH}/${TBI}"
done

