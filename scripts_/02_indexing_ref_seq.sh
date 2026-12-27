#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command samtools
require_file "$REF_FASTA"
samtools faidx "$REF_FASTA"
