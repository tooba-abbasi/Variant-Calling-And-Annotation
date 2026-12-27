#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

require_command perl
require_command gzip
require_file "$FILTERED_VCF"
ANNOVAR_HOME="${ANNOVAR_HOME:-$HOME/tools/annovar}"
ANNOVAR_DB="${ANNOVAR_DB:-$ANNOVAR_HOME/humandb}"
require_file "$ANNOVAR_HOME/convert2annovar.pl"
require_file "$ANNOVAR_HOME/table_annovar.pl"

# Install all original database versions separately under their applicable terms.
for database in refGene avsnp150 gnomad211_genome clinvar_20221231 cosmic70 dbnsfp42a; do
    require_file "$ANNOVAR_DB/hg38_$database.txt"
done
require_file "$ANNOVAR_DB/hg38_refGeneMrna.fa"

# Use plain VCF input for convert2annovar. The annotated output may include
# variants with filter flags; review the original VCF FILTER field downstream.
tmp_vcf="$(mktemp "$VAR_DIR/.annotation.XXXXXX")"
trap 'rm -f "$tmp_vcf"' EXIT
gzip -dc "$FILTERED_VCF" > "$tmp_vcf"
perl "$ANNOVAR_HOME/convert2annovar.pl" -format vcf4 -allsample -withfreq \
    -includeinfo "$tmp_vcf" > "$PREFIX.avinput"
perl "$ANNOVAR_HOME/table_annovar.pl" "$PREFIX.avinput" "$ANNOVAR_DB" \
    -buildver hg38 -out "$PREFIX.annotated" -remove \
    -protocol refGene,avsnp150,gnomad211_genome,clinvar_20221231,cosmic70,dbnsfp42a \
    -operation g,f,f,f,f,f -nastring . -polish -otherinfo
