#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command bwa
require_file "$REF_FASTA"
mkdir -p "$(dirname "$BWA_PREFIX")"
bwa index -p "$BWA_PREFIX" -a bwtsw "$REF_FASTA"
