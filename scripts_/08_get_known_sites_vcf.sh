#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

# Explicit download step; these public resources can be large.
for name in "${KNOWN_SITES[@]}"; do
    fetch_resource "$name.vcf.gz" "$KNOWN_DIR/$name.vcf.gz"
    fetch_resource "$name.vcf.gz.tbi" "$KNOWN_DIR/$name.vcf.gz.tbi"
done
