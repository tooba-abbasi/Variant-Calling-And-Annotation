#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command fastqc
require_file "$READ1"
require_file "$READ2"
mkdir -p "$QC_DIR"
fastqc -t "$THREADS" "$READ1" "$READ2" -o "$QC_DIR" --extract
