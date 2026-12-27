#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

# This explicit stage downloads the large public GRCh38 reference if missing.
fetch_resource Homo_sapiens_assembly38.fasta "$REF_FASTA"
