#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command gatk
if (( $# != 0 && $# != 2 )); then
    die "Usage: $0 [input.bam output.bam]"
fi
input="${1:-$SORTED_BAM}"
output="${2:-$MARKED_BAM}"
require_file "$input"
[[ "$input" != "$output" ]] || die "Input and output BAM must be different"
mkdir -p "$(dirname "$output")"
gatk MarkDuplicates -I "$input" -O "$output" -M "${output%.bam}.metrics.txt" --CREATE_INDEX true
