#!/bin/bash -l
#SBATCH -J pairtools
#SBATCH -o pairtools.output
#SBATCH -e pairtools.error
#SBATCH --mail-user=opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 08-00:00:00                  # 10 days max runtime
#SBATCH -A uppmax2025-2-6
#SBATCH -p core                         # to build the bwa index genome in pelle --ntasks=1 --cpus-per-task=2 --mem=500000
#SBATCH -n 16

# --------------------------
# Load required modules
# --------------------------
ml bioinfo-tools bwa-mem2/2.2.1-20211213-edc703f samtools/1.20 python3/3.12.7
#ml bwa-mem2/2.2.1-GCC-13.3.0 SAMtools/1.22-GCC-13.3.0                       # for pelle

# --------------------------
# Reference genome setup
# --------------------------
ln -sf ../../Purge_dups/P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta ./  # symlink reference locally
REF="P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta"

PREFIX=$(basename $REF)
CPU=16

# Create reference index if not present
if [ ! -f "${REF}.fai" ]; then
    samtools faidx $REF
fi

FAIDX="$REF.fai"
CHR_SIZES="Pdec_chr.sizes"
cut -f1,2 $FAIDX > $CHR_SIZES

# --------------------------
# Input fastq files
# --------------------------
FASTQ_DIR="/crex/proj/snic2021-6-151/private/DataDelivery_2025-02-10_15-24-20_ngisthlm01340/files/P33212/P33212_101/02-FASTQ/20250131_LH00202_0193_A22L55JLT4"
R1_FILES=($FASTQ_DIR/*_R1_001.fastq.gz)
R2_FILES=($FASTQ_DIR/*_R2_001.fastq.gz)


# --------------------------
# Activate Pairtools environment
# --------------------------
source /crex/proj/snic2021-6-151/private/scripts/miniconda3/bin/activate
conda activate pairtools

# --------------------------
# Index reference genome (BWA-MEM2)
# --------------------------
if [ ! -f "${PREFIX}.bwt.2bit.64" ]; then
    bwa-mem2 index -p $PREFIX $REF
fi

# --------------------------
# Map reads and generate valid pairs
# --------------------------
bwa-mem2 mem -5SP -T0 -t $CPU $REF <(zcat "${R1_FILES[@]}") <(zcat "${R2_FILES[@]}") | \
pairtools parse --min-mapq 40 --walks-policy 5unique --max-inter-align-gap 30 \
  --nproc-in $CPU --nproc-out $CPU -c $CHR_SIZES | \
pairtools sort --tmpdir=$SNIC_TMP --nproc $CPU | \
pairtools dedup --nproc-in $CPU --nproc-out $CPU --mark-dups --output-stats P33212_stats.txt | \
pairtools split --nproc-in $CPU --nproc-out $CPU --output-pairs P33212.mapped.pairs --output-sam - | \
samtools view -bS -@ $CPU | \
samtools sort -n -@ $CPU -O bam -o P33212.mapped.PT.bam

# --------------------------
# Cleanup Conda environment
# --------------------------
conda deactivate
conda deactivate

# --------------------------
# Library QC
# --------------------------
ml bioinfo-tools python3/3.12.7
python3 /crex/proj/snic2021-6-151/private/scripts/Omni-C/get_qc.py -p P33212_stats.txt > P33212_stats.final.txt
