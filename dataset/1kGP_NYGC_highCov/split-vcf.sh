#!/usr/bin/env bash

mkdir -p ./sample_vcfs/by_chrom

for batch in id_batch_*; do
    echo "[batch] $batch"

    for i in {1..22}; do
        echo -e "\t- chromosome: $i"
        vcf="./1kgp_vcfs/1kGP_high_coverage_Illumina.chr${i}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
        outdir="./sample_vcfs/by_chrom/chr${i}"
        mkdir -p "${outdir}"
        bcftools +split -S "${batch}" -Oz -o "${outdir}" -i 'GT="alt"' "${vcf}"
    done

    echo "[concat]"
    while read -r sample; do
        [[ -z "${sample}" || "${sample}" == \#* ]] && continue
        echo -e "\t- $sample"
        list=$(mktemp)
        for i in {1..22}; do
            echo "./sample_vcfs/by_chrom/chr${i}/${sample}.vcf.gz" >> "${list}"
        done
        bcftools concat -f "${list}" | bcftools annotate -x INFO -Oz -o "./sample_vcfs/${sample}.vcf.gz"
        bcftools index -t "./sample_vcfs/${sample}.vcf.gz"

        for i in {1..22}; do
            rm -f "./sample_vcfs/by_chrom/chr${i}/${sample}.vcf.gz"
        done
        rm -f "${list}"
    done < "${batch}"

    mv "${batch}" ./completed_samples
done
