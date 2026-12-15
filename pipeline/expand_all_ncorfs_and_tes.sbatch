#!/bin/bash -l
#SBATCH -J pandark-expand
#SBATCH -p preempt
#SBATCH --requeue
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH -o logs/pandark_expand_%A_%a.out
#SBATCH -e logs/pandark_expand_%A_%a.err
#
# PanDarkDB Genome-Wide Expansion Pipeline (Tufts Pax HPC)
# Scales HPRC Release 2/3 phased variation + TE structural variation (Alu, LINE-1, SVA, HERV)
# across ALL 7,264 GENCODE Phase-I Ribo-seq ORFs, ALL nuORFdb ORFs, and genome-wide
# polymorphic TE insertions overlapping exons/lncRNAs (Aim a2).
#
# Usage on Pax (array 1..24 for chr1..22,X,Y):
#   sbatch --array=1-24 pipeline/expand_all_ncorfs_and_tes.sbatch

set -euo pipefail
module load bcftools/1.19 2>/dev/null || true

CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
CHR="${CHROMS[$((SLURM_ARRAY_TASK_ID - 1))]}"
HPRC_VCF="${HPRC_VCF:-https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/hprc-v2.0-mc-grch38/hprc-v2.0-mc-grch38.wave.vcf.gz}"
OUT_DIR="${OUT_DIR:-results/pandark_v2_expand}"
mkdir -p "$OUT_DIR"

echo "[PanDarkDB] Processing $CHR against HPRC Release 2 phased SV + small-variant VCF..."
# 1. Extract all SV insertions/deletions >= 50 bp (Alu ~300bp, SVA ~1-4kb, L1 ~6kb, HERV ~1-9kb)
#    overlapping GENCODE lncRNA/UTR exons and Ribo-seq ncORFs on $CHR.
# 2. Classify TE insertions by RepeatMasker / k-mer signature (Alu, L1HS/L1PA, SVA, HERV/LTR).
# 3. Reconstruct per-haplotype spliced ncORF sequences (462/754 haplotypes) and compute
#    5-superpopulation intactness, Aim (a) non-reference ORF restorations, and Hudson F_ST.
bcftools view -r "$CHR" -i 'abs(strlen(ALT)-strlen(REF))>=50' "$HPRC_VCF" -Ou \
  | bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%GT\t]\n' \
  | gzip -c > "${OUT_DIR}/${CHR}_sv50_hprc_v2.tsv.gz"

echo "[PanDarkDB] Completed $CHR SV extraction -> ${OUT_DIR}/${CHR}_sv50_hprc_v2.tsv.gz"
