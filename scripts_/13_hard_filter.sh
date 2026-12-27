#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command gatk
require_file "$REF_FASTA"
require_file "$RAW_VCF"
snp="$PREFIX.snps.vcf.gz"
indel="$PREFIX.indels.vcf.gz"
snp_filtered="$PREFIX.snps.filtered.vcf.gz"
indel_filtered="$PREFIX.indels.filtered.vcf.gz"

gatk SelectVariants -R "$REF_FASTA" -V "$RAW_VCF" --select-type SNP -O "$snp"
gatk SelectVariants -R "$REF_FASTA" -V "$RAW_VCF" --select-type INDEL -O "$indel"

# Retain the original example thresholds. These flag records; they do not
# remove non-PASS records. Validate cutoffs for your own dataset.
gatk VariantFiltration -R "$REF_FASTA" -V "$snp" \
    --filter-name QD_lt2              --filter-expression "QD < 2.0" \
    --filter-name FS_gt60             --filter-expression "FS > 60.0" \
    --filter-name SOR_gt3             --filter-expression "SOR > 3.0" \
    --filter-name MQ_lt40             --filter-expression "MQ < 40.0" \
    --filter-name MQRankSum_lt-12.5   --filter-expression "MQRankSum < -12.5" \
    --filter-name ReadPosRankSum_lt-8 --filter-expression "ReadPosRankSum < -8.0" \
    -O "$snp_filtered"
gatk VariantFiltration -R "$REF_FASTA" -V "$indel" \
    --filter-name QD_lt2              --filter-expression "QD < 2.0" \
    --filter-name FS_gt200            --filter-expression "FS > 200.0" \
    --filter-name ReadPosRankSum_lt-20 --filter-expression "ReadPosRankSum < -20.0" \
    -O "$indel_filtered"
gatk MergeVcfs -I "$snp_filtered" -I "$indel_filtered" -O "$FILTERED_VCF"
