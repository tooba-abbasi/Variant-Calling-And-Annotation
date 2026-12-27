#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command gatk
require_command samtools
require_file "$REF_FASTA"
require_file "$REF_FASTA.fai"
require_file "$REF_DICT"
require_file "$MARKED_BAM"
snps="$SUBSET_DIR/1000G_phase1.snps.high_confidence.hg38.$CONTIG.vcf.gz"
mills="$SUBSET_DIR/Mills_and_1000G_gold_standard.indels.hg38.$CONTIG.vcf.gz"
for resource in "$snps" "$mills"; do
    require_file "$resource"
    require_file "$resource.tbi"
done
mkdir -p "$BQSR_DIR"

# Use a contig-restricted BAM with the matching known-sites subsets.
# Recalibration is an interval-specific example, not a whole-exome analysis.
region_bam="$BQSR_DIR/$SAMPLE.$CONTIG.marked.bam"
samtools view -b -o "$region_bam" "$MARKED_BAM" "$CONTIG"
samtools index "$region_bam"
before="$BQSR_DIR/$SAMPLE.$CONTIG.before.table"
after="$BQSR_DIR/$SAMPLE.$CONTIG.after.table"
gatk BaseRecalibrator -R "$REF_FASTA" -I "$region_bam" \
    --known-sites "$snps" --known-sites "$mills" -O "$before"
gatk ApplyBQSR -R "$REF_FASTA" -I "$region_bam" \
    --bqsr-recal-file "$before" -O "$RECAL_BAM"
samtools index "$RECAL_BAM"
gatk BaseRecalibrator -R "$REF_FASTA" -I "$RECAL_BAM" \
    --known-sites "$snps" --known-sites "$mills" -O "$after"
if [[ "$BQSR_PLOTS" == 1 ]]; then
    gatk AnalyzeCovariates -before "$before" -after "$after" \
        -plots "$BQSR_DIR/$SAMPLE.$CONTIG.bqsr_difference.pdf"
fi
