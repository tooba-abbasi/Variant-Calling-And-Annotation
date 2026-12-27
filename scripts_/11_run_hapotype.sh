#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command gatk
require_file "$REF_FASTA"
require_file "$RECAL_BAM"
mkdir -p "$VAR_DIR"
# GVCF mode defers the final calling threshold to genotyping.
gatk HaplotypeCaller -R "$REF_FASTA" -I "$RECAL_BAM" -O "$GVCF" \
    --emit-ref-confidence GVCF --standard-min-confidence-threshold-for-calling 30.0 \
    -L "$CONTIG"
