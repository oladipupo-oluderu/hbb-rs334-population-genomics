#!/usr/bin/env bash
set -euo pipefail

BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
FILE="ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
OUT="data/raw"

# 5 Mb slice of chr22 (GRCh37): biallelic SNPs only, minor allele frequency >= 5%
tabix -h "$BASE/$FILE" 22:20000000-25000000 \
  | bcftools view -m2 -M2 -v snps -q 0.05:minor -Oz -o "$OUT/chr22_common_snps.vcf.gz"

bcftools index -t "$OUT/chr22_common_snps.vcf.gz"
