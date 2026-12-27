#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command bwa
require_command samtools
require_file "$READ1"
require_file "$READ2"
for suffix in amb ann bwt pac sa; do
    require_file "$BWA_PREFIX.$suffix"
done
mkdir -p "$ALIGN_DIR"

# Provide the sample and read group needed by downstream GATK tools.
printf -v read_group '@RG\\tID:%s\\tSM:%s\\tPL:%s\\tLB:%s\\tPU:%s' \
    "$SAMPLE" "$SAMPLE" "$PLATFORM" "$LIBRARY" "$SAMPLE"
bwa mem -t "$THREADS" -R "$read_group" "$BWA_PREFIX" "$READ1" "$READ2" \
    | samtools sort -@ "$THREADS" -o "$SORTED_BAM" -
samtools index "$SORTED_BAM"
