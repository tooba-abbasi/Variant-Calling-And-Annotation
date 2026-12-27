#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

# Historical filename retained; the contig is now configurable.
require_command bcftools
require_command tabix
mkdir -p "$SUBSET_DIR"
for name in "${KNOWN_SITES[@]}"; do
    input="$KNOWN_DIR/$name.vcf.gz"
    output="$SUBSET_DIR/$name.$CONTIG.vcf.gz"
    require_file "$input"
    require_file "$input.tbi"
    bcftools view -r "$CONTIG" "$input" -Oz -o "$output"
    tabix -f -p vcf "$output"
done
