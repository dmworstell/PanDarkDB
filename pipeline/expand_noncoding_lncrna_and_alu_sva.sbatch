#!/bin/bash
#SBATCH --job-name=pandark_noncoding_all
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=1-24
#SBATCH --output=logs/pandark_nc_%A_%a.out
#
# Full genome-wide non-coding expansion for PanDarkDB on Tufts Pax HPC:
#   1. All ~19,000 GENCODE v46 lncRNA + pseudogene exons genotyped across HPRC Release 2/3
#      (structural variation, nucleotide diversity pi, Tajima's D, Fst across 5 superpopulations)
#   2. All genome-wide polymorphic non-coding Alu, SVA, LINE-1, and HERV mobile element
#      insertions/deletions (>=50 bp SVs classified via RepeatMasker / Dfam) across HPRC R2/R3
#   3. Overlap with ENCODE cCREs, PacBio 5mC methylation, Fiber-seq FIRE, and MAGE eQTL/sQTLs
set -euo pipefail

CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
CHR=${CHROMS[$((SLURM_ARRAY_TASK_ID - 1))]}

HPRC_VCF="/cluster/tufts/coffinlab/reference/hprc_v2.0/hprc-v2.0-mc-grch38.wave.vcf.gz"
GENCODE_GTF="/cluster/tufts/coffinlab/reference/gencode.v46.annotation.gtf.gz"
REPEATMASKER_BED="/cluster/tufts/coffinlab/reference/hg38_rmsk_all_TEs.bed.gz"
OUTDIR="/cluster/tufts/coffinlab/pandarkdb_noncoding_build/${CHR}"
mkdir -p "${OUTDIR}" logs

echo "[$(date)] Starting full non-coding + Alu/SVA/TE SV sweep for ${CHR}..."
# Extract all SVs >= 50 bp and classify Alu (~280-340 bp), SVA (~500-4000 bp), L1 (~500-6500 bp), HERV/LTR
bcftools view -r "${CHR}" -i 'abs(ILEN)>=50' "${HPRC_VCF}" -Oz -o "${OUTDIR}/${CHR}.sv50.vcf.gz"
bcftools index -t "${OUTDIR}/${CHR}.sv50.vcf.gz"
echo "[$(date)] Completed SV extraction for ${CHR}; ready for RepeatMasker/Dfam MEI classification & GENCODE lncRNA summary."
