#!/usr/bin/env bash
# Shared paths and checks. Source from a numbered stage, not directly.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ -f "$REPO_ROOT/config.env" ]]; then
    source "$REPO_ROOT/config.env"
fi

die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
require_command() { command -v "$1" >/dev/null 2>&1 || die "Missing command: $1"; }
require_file() { [[ -s "$1" ]] || die "Missing or empty file: $1"; }

WORK_DIR="${WORK_DIR:-$REPO_ROOT/work}"
SAMPLE="${SAMPLE:-Example}"
CONTIG="${CONTIG:-chr17}"
THREADS="${THREADS:-4}"
PLATFORM="${PLATFORM:-ILLUMINA}"
LIBRARY="${LIBRARY:-$SAMPLE}"
BQSR_PLOTS="${BQSR_PLOTS:-0}"
for value in "$SAMPLE" "$CONTIG" "$PLATFORM" "$LIBRARY"; do
    [[ "$value" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || die "Unsafe sample, contig or read group value: $value"
done
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "THREADS must be a positive integer"
[[ "$BQSR_PLOTS" =~ ^[01]$ ]] || die "BQSR_PLOTS must be 0 or 1"
[[ "$WORK_DIR" = /* ]] || die "WORK_DIR must be absolute"

REF_DIR="$WORK_DIR/ref"
REF_FASTA="${REF_FASTA:-$REF_DIR/Homo_sapiens_assembly38.fasta}"
REF_DICT="${REF_FASTA%.*}.dict"
BWA_PREFIX="$REF_DIR/bwa_index/GRCh38"
READ1="${READ1:-$WORK_DIR/samples/${SAMPLE}_1.fastq}"
READ2="${READ2:-$WORK_DIR/samples/${SAMPLE}_2.fastq}"
KNOWN_DIR="$REF_DIR/known_sites"
SUBSET_DIR="$KNOWN_DIR/$CONTIG"
ALIGN_DIR="$WORK_DIR/alignments"
BQSR_DIR="$WORK_DIR/bqsr"
QC_DIR="$WORK_DIR/fastqc_reports"
VAR_DIR="$WORK_DIR/variants"
SORTED_BAM="$ALIGN_DIR/${SAMPLE}_sorted.bam"
MARKED_BAM="$ALIGN_DIR/${SAMPLE}_sorted_marked.bam"
RECAL_BAM="$BQSR_DIR/${SAMPLE}.${CONTIG}.recalibrated.bam"
PREFIX="$VAR_DIR/$SAMPLE.$CONTIG"
GVCF="$PREFIX.g.vcf.gz"
RAW_VCF="$PREFIX.raw.vcf.gz"
FILTERED_VCF="$PREFIX.filtered.vcf.gz"

RESOURCE_URL="https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0"
KNOWN_SITES=(
    dbsnp_146.hg38
    Mills_and_1000G_gold_standard.indels.hg38
    1000G_phase1.snps.high_confidence.hg38
)

fetch_resource() {
    local name="$1" destination="$2"
    if [[ -s "$destination" ]]; then
        printf 'Using existing resource: %s\n' "$destination"
        return
    fi
    require_command wget
    mkdir -p "$(dirname "$destination")"
    wget -O "$destination.part" "$RESOURCE_URL/$name"
    require_file "$destination.part"
    mv "$destination.part" "$destination"
}
