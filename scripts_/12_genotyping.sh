#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command gatk
require_file "$REF_FASTA"
require_file "$GVCF"
# Single-sample genotyping, not cohort-level joint genotyping.
gatk GenotypeGVCFs -R "$REF_FASTA" -V "$GVCF" -O "$RAW_VCF"
