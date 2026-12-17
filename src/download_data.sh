#!/usr/bin/env bash
set -euo pipefail

BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
OUT="data/raw"

# 1. Sample-to-population labels
curl -C - -o "$OUT/samples.panel" "$BASE/integrated_call_samples_v3.20130502.ALL.panel"

# 2. HBB region on chr11 (GRCh37), streamed via the tabix index
tabix -h "$BASE/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" \
  11:5240000-5260000 > "$OUT/hbb_region.vcf"

# 3. Compress and index it
bgzip -f "$OUT/hbb_region.vcf"
tabix -p vcf "$OUT/hbb_region.vcf.gz"
