#!/bin/bash -l 
#SBATCH -J phasing_pipeline 
#SBATCH -o phasing_pipeline_%j.output 
#SBATCH -e phasing_pipeline_%j.error 
#SBATCH --mail-user opalacios7@gmail.com 
#SBATCH --mail-type=ALL 
#SBATCH -t 00-01:00:00                   
#SBATCH -A uppmax2025-2-421
#SBATCH -p pelle              # -p gpu for deepvariant Job 2 call_variants; pelle for the rest
#SBATCH --cpus-per-task=1    # --cpus-per-task=32      ###SBATCH--mem=700G only to run bwa-mem2
#SBATCH --mem=700G           # SBATCH --mem=300G (600G for assemble step) --gpus=l40s:1 for gpu partition, only for deepvariant

set -euo pipefail
trap 'echo "[ERROR] Script failed at line $LINENO" 1>&2' ERR

# ===========================
# Phasing pipeline: HiFi + Hi-C → hap-X / hap-Y assembly
# ===========================

# ---------- USER INPUTS ----------
REF="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/BUSCO/HiFi.ONT.p_ctg.clean_purge_dups1_yahs/Pdec.reference.split.fasta"

HIFI_DIR="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/Phasing"
HIFI=(
    m84045_240514_130949_s1.hifi_reads.bc2001.fastq.gz
    m84045_240517_085310_s1.hifi_reads.bc2001.fastq.gz
    m84045_240528_111859_s2.hifi_reads.bc2001.fastq.gz
    m84045_240531_105139_s2.hifi_reads.bc2001.fastq.gz
    m84045_240604_130021_s2.bc2001--bc2001.fastq.gz
    m84045_240612_144854_s2.hifi_reads.bc2002.fastq.gz
    m84045_240618_161051_s2.hifi_reads.bc2002.fastq.gz
    m84045_240702_080013_s1.hifi_reads.bc2001.fastq.gz
    m84045_240702_080013_s1.hifi_reads.bc2002.fastq.gz
    m84045_240702_095921_s2.hifi_reads.bc2001.fastq.gz
    m84045_240702_095921_s2.hifi_reads.bc2002.fastq.gz
)

# Prepend directory to each filename
HIFI_PATHS=("${HIFI[@]/#/$HIFI_DIR/}")

# HERRO-corrected reads — EXCLUDED from all steps, except hifiasm step.
# Reason: HERRO outputs FASTA with no base quality scores (crashes DeepVariant),
# and without quality scores reads cannot be haplotagged for haplotype assembly.
# See: https://github.com/google/deepvariant/issues/1011
HERRO="$HIFI_DIR/herro_both_flowcells_corrected.fasta"

# ONT reads (optional — remove from hifiasm calls if not available)
# ONT=""  # <-- SET THIS or leave commented out to skip ONT in assembly

HIC_DIR="/crex/proj/snic2021-6-151/private/DataDelivery_2025-02-10_15-24-20_ngisthlm01340/files/P33212/P33212_101/02-FASTQ/20250131_LH00202_0193_A22L55JLT4"

# Define Hi-C reads explicitly — used in steps 2 and 11
HIC_R1_FILES=(
    "$HIC_DIR/P33212_101_S1_L001_R1_001.fastq.gz"
    "$HIC_DIR/P33212_101_S1_L002_R1_001.fastq.gz"
)
HIC_R2_FILES=(
    "$HIC_DIR/P33212_101_S1_L001_R2_001.fastq.gz"
    "$HIC_DIR/P33212_101_S1_L002_R2_001.fastq.gz"
)

THREADS=${SLURM_CPUS_PER_TASK:-1}
OUTPUT_DIR="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/Phasing/phasing_pipeline_output"
CONDA_BASE="/crex/proj/snic2021-6-151/private/scripts/miniconda3"
HiFiasm="/crex/proj/snic2021-6-151/private/scripts/hifiasm/hifiasm"
YAHSDIR="/crex/proj/snic2021-6-151/private/scripts/YaHS"

# Optional tandem repeat BED for pbsv (strongly recommended — improves SV sensitivity).
# Generate with TRF or download a pre-built one if available for your species.
# Leave empty ("") to skip.
#TANDEM_REPEATS=""  # e.g. "/crex/.../repeats.bed"

#mkdir -p "$OUTPUT_DIR"

# ==========================================================================
# NOTE: All conda environments (hapcut2, whatshap) must be
# created BEFORE submitting this job. Run these once interactively:
#   source $CONDA_BASE/bin/activate
#   mamba create -y -n hapcut2  -c conda-forge -c bioconda hapcut2
#   mamba create -y -n hiphase  -c bioconda hiphase
#   mamba create -y -n pbsv     -c bioconda pbsv
#   (DeepVariant uses Singularity — see Step 4, no conda env needed)
#   (whatshap no longer needed — replaced by hiphase in Steps 5 & 6)
# ==========================================================================

# ---------- STEP 0: Index the reference FASTA ----------
# The .fai must exist before DeepVariant, pbsv, HiPhase, and minimap2 run.
# The index is written next to the FASTA, so the path must be writable.
#ml SAMtools/1.22-GCC-13.3.0
#echo "[0] Indexing reference FASTA..."
#samtools faidx "$REF"
#echo "[0] Done."

# ---------- STEP 1: Map HiFi reads to reference ----------
#ml minimap2/2.29-GCCcore-13.3.0 SAMtools/1.22-GCC-13.3.0

#REF_INDEX="$OUTPUT_DIR/ref.mmi"

#echo "[1] Indexing reference for HiFi mapping..."
#minimap2 -t "$THREADS" -I 100G -d "$REF_INDEX" "$REF"

# Map standard HiFi only → used for DeepVariant, pbsv, HiPhase
# HERRO reads are excluded (no base qualities — see note in USER INPUTS)
#echo "[1] Mapping HiFi reads to reference..."
# -R adds a read group tag required by pbsv and other PacBio tools
#minimap2 -ax map-hifi -t "$THREADS" --eqx --secondary=no \
#    -R "@RG\tID:HiFi\SM:default\tPL:PACBIO\tDS:READTYPE=CCS" \
#    "$REF_INDEX" "${HIFI_PATHS[@]}" \
#    | samtools view -@ "$THREADS" -bS - \
#    | samtools sort -@ "$THREADS" -o "$OUTPUT_DIR/hifi_to_ref.bam"
#samtools index -c -@ "$THREADS" "$OUTPUT_DIR/hifi_to_ref.bam"
# pbsv requires a BAI index (does not support CSI) — create both
#set +e
#samtools index -@ "$THREADS" "$OUTPUT_DIR/hifi_to_ref.bam"
#set -e

# Add read group tag (required by pbsv) and remove hard-clipped reads
# (pbsv does not support hard clips — these come from supplementary alignments).
# We also filter out supplementary/secondary alignments with -F 2048 -F 256
# which are the main source of hard clips from minimap2.
#samtools view -@ "$THREADS" -b \
#    -F 2304 \
#    "$OUTPUT_DIR/hifi_to_ref.bam" \
#    | samtools addreplacerg \
#        -r "@RG\tID:HiFi\tSM:Pdechambrei\tPL:PACBIO\tDS:READTYPE=CCS" \
#        -m overwrite_all \
#        -@ "$THREADS" \
#        -o "$OUTPUT_DIR/hifi_to_ref.rg.bam" \
#         -

#mv "$OUTPUT_DIR/hifi_to_ref.rg.bam" "$OUTPUT_DIR/hifi_to_ref.bam"
# Reindex after modification
#samtools index -c -@ "$THREADS" "$OUTPUT_DIR/hifi_to_ref.bam"
#set +e
#samtools index -@ "$THREADS" "$OUTPUT_DIR/hifi_to_ref.bam"
#set -e
#echo "[1] Done."

# ---------- STEP 2: Map Hi-C reads to reference ----------
#ml bwa-mem2/2.2.1-GCC-13.3.0 SAMtools/1.22-GCC-13.3.0 #SBATCH --mem=700G only to run  bwa-mem2

##echo "[2] Indexing reference for Hi-C mapping..."
#bwa-mem2 index -p "$OUTPUT_DIR/ref_bwamem2" "$REF" 

#echo "[2] Mapping Hi-C R1 reads..."
# Sort by name (-n) for fixmate later; do NOT index name-sorted BAMs
#bwa-mem2 mem -t "$THREADS" -5SP -M \
#    "$OUTPUT_DIR/ref_bwamem2" \
#    <(zcat "${HIC_R1_FILES[@]}") \
#    | samtools sort -@ "$THREADS" -m 2G -n -O BAM \
#    -o "$OUTPUT_DIR/hic1_to_ref.bam"

#echo "[2] Mapping Hi-C R2 reads..."
#bwa-mem2 mem -t "$THREADS" -5SP -M \
#    "$OUTPUT_DIR/ref_bwamem2" \
#    <(zcat "${HIC_R2_FILES[@]}") \
#    | samtools sort -@ "$THREADS" -m 2G -n -O BAM \
#    -o "$OUTPUT_DIR/hic2_to_ref.bam"

#echo "[2] Done."

# ---------- STEP 3: Repair Hi-C pairs, fixmate, mark duplicates ----------
#source "${CONDA_BASE}/bin/activate"
#conda activate hapcut2

#echo "[3] Repairing Hi-C read pairs..."
#python /crex/proj/snic2021-6-151/private/scripts/HapCUT2/utilities/HiC_repair.py \
#	-b1 "$OUTPUT_DIR/hic1_to_ref.bam" \
#	-b2 "$OUTPUT_DIR/hic2_to_ref.bam" \
#	-m 10 \
#        -o  "$OUTPUT_DIR/hic_to_ref_repaired.bam"

#conda deactivate

#ml SAMtools/1.22-GCC-13.3.0

# fixmate requires name-sorted input; -m adds mate score tags needed for markdup
#samtools fixmate -@ "$THREADS" -m \
#    "$OUTPUT_DIR/hic_to_ref_repaired.bam" - \
#    | samtools sort -@ "$THREADS" -m 2G - \
#    -o "$OUTPUT_DIR/hic_to_ref_repaired_fix.sort.bam"
#samtools index -c -@ "$THREADS" "$OUTPUT_DIR/hic_to_ref_repaired_fix.sort.bam"

# markdup – mark and remove duplicate alignments in a coordinate sorted file
#samtools markdup \
#  -r \
#  -@ "$THREADS" \
#  -f "$OUTPUT_DIR/markdup.metrics" \
#  -O BAM \
#  "$OUTPUT_DIR/hic_to_ref_repaired_fix.sort.bam" \
#  "$OUTPUT_DIR/hic_to_ref_repaired_fix.sort.md.bam" \
#  2> "$OUTPUT_DIR/hic.markdup.log"

# CSI indexing with samtools
#samtools index -c -@ "$THREADS" "$OUTPUT_DIR/hic_to_ref_repaired_fix.sort.md.bam"

#echo "[3] Done."

# ---------- STEP 4: Call variants with DeepVariant ----------
# Bind your project directory into the container.
# host_path = directory on cluster, container_path = where it appears inside container
##HOST_PATH="/proj/snic2021-6-151"
##CONTAINER_PATH="/proj"

# The container needs to see all paths exactly as they appear on the host.
# We bind /crex (the top-level mount) so every path under it is visible,
# including the FASTA, its .fai, the BAM, and the output directory.
# --bind $PWD:$PWD also exposes the working directory for output files.
#SIF="/crex/proj/snic2021-6-151/private/scripts/DeepVariant/deepvariant_1.10.0.sif"
#SIFGPU="/crex/proj/snic2021-6-151/private/scripts/DeepVariant/deepvariant_1.10.0-gpu.sif"

#echo "[4] Calling variants with DeepVariant with one command on GPU image...."
#SCRATCH=${SNIC_TMP:-/scratch}
#INTERMEDIATE="$OUTPUT_DIR/intermediate_results_dir"
#mkdir -p "$INTERMEDIATE"

#singularity run \
#    --nv \
#    --cleanenv \
#    --env TMPDIR="$SCRATCH" \
#    --env PYTHONNOUSERSITE=1 \
#    --bind /crex:/crex \
#    --bind "$SCRATCH:$SCRATCH" \
#    --bind $PWD:$PWD \
#    "$SIFGPU" \
#    /opt/deepvariant/bin/run_deepvariant \
#    --model_type=PACBIO \
#    --vcf_stats_report=true \
#    --ref="$REF" \
#    --reads="$OUTPUT_DIR/hifi_to_ref.bam" \
#    --output_vcf="$OUTPUT_DIR/variants.vcf.gz" \
#    --output_gvcf="$OUTPUT_DIR/variants.g.vcf.gz" \
#    --intermediate_results_dir="$INTERMEDIATE" \
#    --num_shards="$THREADS" \
#    --logging_dir="$OUTPUT_DIR/logs"

#echo "DeepVariant done"

#echo "[4] Calling variants with DeepVariant step-by-step..."
# --writable-tmpfs uses FUSE overlay which is unstable on some nodes — removed.
# Instead we bind SNIC_TMP (fast local scratch) for intermediate files,
# and pass it to --intermediate_results_dir so DeepVariant writes there.
# Set scratch directory safely
#SCRATCH=${SNIC_TMP:-/scratch}
#DV_TMP="$SCRATCH/deepvariant_tmp"
#mkdir -p "$DV_TMP"

#echo "SCRATCH is: $SCRATCH"
#echo "DV_TMP is: $DV_TMP"
#echo "THREADS is: $THREADS"
 
# Job 1: make_examples (CPU node, it takes ~10h) 
#for i in $(seq 0 $((THREADS - 1))); do
#    singularity run \
#        --cleanenv \
#        --env TMPDIR="$SCRATCH" \
#        --env PYTHONNOUSERSITE=1 \
#        --bind /crex:/crex \
#        --bind "$SCRATCH:$SCRATCH" \
#        --bind $PWD:$PWD \
#        "$SIF" make_examples \
#        --mode calling \
#        --ref="$REF" \
#        --reads="$OUTPUT_DIR/hifi_to_ref.bam" \
#        --examples="$DV_TMP/examples.tfrecord@${THREADS}.gz" \
#        --gvcf="$DV_TMP/gvcf.tfrecord@${THREADS}.gz" \
#        --channel_list=read_base,base_quality,mapping_quality,strand,read_supports_variant,base_differs_from_ref,haplotype,insert_size,diff_channels_alternate_allele_1,diff_channels_alternate_allele_2 \
#	--call_small_model_examples=false \
#        --keep_supplementary_alignments=true \
#        --max_reads_per_partition=1500 \
#        --min_mapping_quality=1 \
#        --partition_size=25000 \
#        --phase_reads=true \
#	 --pileup_image_height=100 \
#        --pileup_image_width=147 \
#        --realign_reads=false \
#        --small_model_indel_gq_threshold=22 \
#        --small_model_snp_gq_threshold=19 \
#        --small_model_vaf_context_window_size=51 \
#        --sort_by_haplotypes=true \
#        --track_ref_reads=true \
#        --trim_reads_for_pileup=true \
#        --vsc_min_indel_fraction_for_small_indels=0.12 \
#        --vsc_min_indel_fraction_for_large_indels=0.05 \
#        --vsc_small_indel_threshold=1 \
#        --vsc_min_fraction_indels=0.12 \
#        --task="$i" &
#done
#wait
#echo "make_examples done"

# Verify output before moving on
#echo "Files in DV_TMP after make_examples:"
#ls -lh "$DV_TMP/"

# Copy intermediate files to OUTPUT_DIR so they survive after job ends
#echo "Copying intermediate files to OUTPUT_DIR..."
#mkdir -p "$OUTPUT_DIR/intermediate_results_dir"
#cp -r "$DV_TMP/" "$OUTPUT_DIR/intermediate_results_dir/"
#echo "Copy done"

# Job 2: call_variants (GPU node, ≤2 days)
#SIFGPU="/crex/proj/snic2021-6-151/private/scripts/DeepVariant/deepvariant_1.10.0-gpu.sif"
#INTERMEDIATE="$OUTPUT_DIR/intermediate_results_dir"
#THREADS=32

#echo "DV_TMP is: $INTERMEDIATE"
#echo "Running call_variants..."

#singularity run \
#	--nv \
#	--cleanenv \
#	--env TMPDIR=/scratch \
#	--env PYTHONNOUSERSITE=1 \
#	--bind /crex:/crex \
#	--bind /scratch:/scratch \
#        --bind $PWD:$PWD \
#	"$SIFGPU" call_variants \
#	--outfile="$INTERMEDIATE/call_variants_output.tfrecord.gz" \
#	--examples="$INTERMEDIATE/deepvariant_tmp/examples.tfrecord@${THREADS}.gz" \
#	--checkpoint=/opt/models/pacbio
#echo "call_variants done"

# Job 3: postprocess_variants (CPU node, must match the number used in Job 1): 
# The heavy parallel work happens in Job 1 (make_examples) and Job 2 (call_variants, uses the GPU). By the time you reach Job 3, it's just merging and formatting the final VCF — fast and lightweight.
#SIF="/crex/proj/snic2021-6-151/private/scripts/DeepVariant/deepvariant_1.10.0.sif"
#INTERMEDIATE="$OUTPUT_DIR/intermediate_results_dir"
# uses --cpus 4

#echo "Running postprocess_variants..."
#singularity run \
#	--cleanenv \
#	--env TMPDIR=/scratch \
#	--env PYTHONNOUSERSITE=1 \
#	--bind /crex:/crex \
#	--bind /scratch:/scratch \
#        --bind $PWD:$PWD \
#	"$SIF" postprocess_variants \
#	--cpus "$THREADS" \
#	--ref="$REF" \
#	--infile="$INTERMEDIATE/call_variants_output@16.tfrecord.gz" \
#	--outfile="$OUTPUT_DIR/variants.vcf.gz" \
#	--disable_haplotype_resolution=true

#echo "postprocess_variants done"
#echo "Final output files:"
#ls -lh "$OUTPUT_DIR/"

#echo "[4] Done."

# ---------- STEP 4b: Call structural variants with pbsv ----------
# pbsv runs in two stages:
#   discover → scans the HiFi BAM per-contig and writes SV signatures (.svsig.gz)
#   call     → clusters signatures and genotypes SVs into a VCF
# Processing per-contig in discover is strongly recommended for large genomes.
# A tandem repeat BED (TANDEM_REPEATS) greatly increases sensitivity if available.
#
#ml Python/3.13.5-GCCcore-14.3.0
#python3 convert_bed_to_split_ref.py \
#    --fai /crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/BUSCO/HiFi.ONT.p_ctg.clean_purge_dups1_yahs/Pdec.reference.split.fasta.fai \
#    --bed /crex/proj/snic2021-6-151/nobackup/private/Octavio/SatDNAgrasshoopers/Pdechambrei/RMSK/out_JBAT.FINAL.reordered.renamed.fa_rm.bed.filtTRC.bed \
#    --out /crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/Phasing/tandem_repeats_split_ref.bed \
#    2>&1 | tail -5
#ml purge

#TANDEM_REPEATS="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/Phasing/tandem_repeats_split_ref.bed"

#source "${CONDA_BASE}/bin/activate"
#conda activate pbsv

#echo "[4b] Discovering SV signatures per contig..."
#mkdir -p "$OUTPUT_DIR/pbsv_svsig"
#mkdir -p "$OUTPUT_DIR/pbsv_splitbam"

# BAI index limit is 512 Mb per contig. Contigs larger than this must be
# extracted into their own single-contig BAM (indexed with CSI) and processed
# without --region, since pbsv does not support CSI on the main BAM.
#BAI_LIMIT=536870912  # 512 Mb in bytes

# pbsv discover: extract every contig into its own single-contig BAM.
# This avoids all BAI size limitations (pbsv does not support CSI on multi-contig BAMs)
# and is the most reliable approach for large genomes.
#ml SAMtools/1.22-GCC-13.3.0

#while IFS=$'\t' read -r CONTIG LENGTH REST; do
#    SVSIG="$OUTPUT_DIR/pbsv_svsig/${CONTIG}.svsig.gz"
#    SPLIT_BAM="$OUTPUT_DIR/pbsv_splitbam/${CONTIG}.bam"
#    TR_ARGS=()
#    [[ -n "$TANDEM_REPEATS" && -f "$TANDEM_REPEATS" ]] && \
#        TR_ARGS=(--tandem-repeats "$TANDEM_REPEATS")
 
#    echo "  [4b] Processing contig ${CONTIG} (${LENGTH} bp)..."
#    # Extract contig using CSI index (works for all contig sizes)
#    samtools view -@ "$THREADS" -b \
#        "$OUTPUT_DIR/hifi_to_ref.bam" "$CONTIG" \
#        > "$SPLIT_BAM"
#    # Use BAI for small contigs (< 512 Mb), CSI for large ones
#    if (( LENGTH > BAI_LIMIT )); then
#        samtools index -c -@ "$THREADS" "$SPLIT_BAM"
#    else
#        samtools index -@ "$THREADS" "$SPLIT_BAM"
#    fi
#    pbsv discover \
#        "${TR_ARGS[@]}" \
#        "$SPLIT_BAM" \
#        "$SVSIG"
#    # Remove split BAM after discover to save disk space
#    rm -f "$SPLIT_BAM" "${SPLIT_BAM}.bai" "${SPLIT_BAM}.csi"
#done < <(awk '{print $1"\t"$2"\t"$0}' "${REF}.fai")
 
#echo "[4b] Calling SVs..."
#pbsv call \
#    -j "$THREADS" \
#    --ccs \
#    "$REF" \
#    "$OUTPUT_DIR"/pbsv_svsig/*.svsig.gz \
#    "$OUTPUT_DIR/svs.vcf"

#ml tabixpp/1.1.2-GCC-13.3.0 BCFtools/1.22.1-GCC-13.3.0
#bgzip -@ "$THREADS" -c "$OUTPUT_DIR/svs.vcf" > "$OUTPUT_DIR/svs.vcf.gz"
#tabix -@ "$THREADS" -C -p vcf "$OUTPUT_DIR/svs.vcf.gz"

# Rename pbsv sample to match DeepVariant ("default").
# HiPhase requires identical sample names across all input VCFs.
##PBSV_SAMPLE=$(bcftools view -h "$OUTPUT_DIR/svs.vcf.gz" | awk '/#CHROM/{print $NF}')
##if [[ "$PBSV_SAMPLE" != "default" ]]; then
##    echo "Renaming pbsv sample '${PBSV_SAMPLE}' to 'default' to match DeepVariant..."
##    echo "${PBSV_SAMPLE} default" > "$OUTPUT_DIR/rename_sample.txt"
##    bcftools reheader \
##        -s "$OUTPUT_DIR/rename_sample.txt" \
##        "$OUTPUT_DIR/svs.vcf.gz" \
##        -o "$OUTPUT_DIR/svs.renamed.vcf.gz"
##    mv "$OUTPUT_DIR/svs.renamed.vcf.gz" "$OUTPUT_DIR/svs.vcf.gz"
##fi
##tabix -C -p vcf "$OUTPUT_DIR/svs.vcf.gz"

#conda deactivate
#echo "[4b] Done."

# ---------- STEP 5: Phase variants with HiPhase (HiFi only), then extend with HapCUT2 (Hi-C) ----------
# HiPhase only accepts HiFi BAMs — do NOT pass Hi-C or other technology BAMs.
# Strategy:
#   5a. HiPhase      → read-based phasing with HiFi → phased VCF + haplotagged HiFi BAM
#   5b. extractHAIRS + HapCUT2 → extend phase blocks chromosome-wide using Hi-C contacts

#source "${CONDA_BASE}/bin/activate"
#conda activate hiphase

#echo "[5a] Phasing with HiPhase (HiFi reads only, SNPs + SVs)..."
# Passing both the SNP VCF (DeepVariant) and SV VCF (pbsv) lets HiPhase
# use both variant types jointly, producing longer and more accurate phase blocks.
# HiPhase output (hifi_haplotagged.bam) is the final phasing result.

#hiphase \
#    --reference "$REF" \
#    --bam "$OUTPUT_DIR/hifi_to_ref.bam" \
#    --vcf "$OUTPUT_DIR/variants.vcf.gz" \
#    --vcf "$OUTPUT_DIR/svs.vcf.gz" \
#    --output-vcf "$OUTPUT_DIR/hiphase_snp_phased.vcf.gz" \
#    --output-vcf "$OUTPUT_DIR/hiphase_sv_phased.vcf.gz" \
#    --output-bam "$OUTPUT_DIR/hifi_haplotagged.bam" \
#    --haplotag-file "$OUTPUT_DIR/hifi_haplotag.tsv" \
#    --stats-file "$OUTPUT_DIR/hiphase_stats.tsv" \
#    --blocks-file "$OUTPUT_DIR/hiphase_blocks.tsv" \
#    --csi-index \
#    --threads "$THREADS"

#conda deactivate

# No sort/index needed — Step 6 uses samtools view -d HP:1/2 which streams
# the whole file and does not require coordinate sorting or an index.
 
# Step 5b (HapCUT2 + Hi-C) is SKIPPED.
# The filtered VCF contains 0 heterozygous variants — all PASS calls are
# homozygous (1/1). This is expected when calling variants against a de novo
# assembly used as its own reference. HapCUT2 requires heterozygous sites
# to extract Hi-C fragments, so it cannot add phasing information here.
# HiPhase output (hifi_haplotagged.bam) is the final phasing resul

#cho "[5a] Done. Skipping Step 5b (HapCUT2) — no heterozygous variants available."

# ---------- STEP 6: Split HiFi reads by haplotype ----------
# HiPhase produces a haplotag TSV mapping read names to haplotypes (1 or 2).
# We use this TSV to extract read names per haplotype, then filter the
# original HiFi BAM by read name and convert to FASTA for hifiasm.
# The TSV approach works regardless of whether --output-bam succeeded.
#ml SAMtools/1.22-GCC-13.3.0

#echo "[6] Splitting haplotagged HiFi reads into hapX and hapY..."

#HAPLOTAG_TSV="$OUTPUT_DIR/hifi_haplotag.tsv"

# Extract read names for each haplotype (column 5 = read_name, last col = haplotag)
#awk 'NR>1 && $NF==1 {print $5}' "$HAPLOTAG_TSV" > "$OUTPUT_DIR/hapX_readnames.txt"
#awk 'NR>1 && $NF==2 {print $5}' "$HAPLOTAG_TSV" > "$OUTPUT_DIR/hapY_readnames.txt"

#echo "    hapX read names: $(wc -l < "$OUTPUT_DIR/hapX_readnames.txt")"
#echo "    hapY read names: $(wc -l < "$OUTPUT_DIR/hapY_readnames.txt")"

# Filter original HiFi BAM by read name and convert to FASTA
# -N flag filters BAM to only reads whose names appear in the file
#samtools view -@ "$THREADS" -b -N "$OUTPUT_DIR/hapX_readnames.txt" \
#    "$OUTPUT_DIR/hifi_to_ref.bam" \
#    | samtools fasta -@ "$THREADS" - > "$OUTPUT_DIR/hapX_reads.fasta"
 
#samtools view -@ "$THREADS" -b -N "$OUTPUT_DIR/hapY_readnames.txt" \
#    "$OUTPUT_DIR/hifi_to_ref.bam" \
#    | samtools fasta -@ "$THREADS" - > "$OUTPUT_DIR/hapY_reads.fasta"
 
#echo "[6] Done."
#echo "    hapX reads: $(grep -c '^>' "$OUTPUT_DIR/hapX_reads.fasta") sequences"
#echo "    hapY reads: $(grep -c '^>' "$OUTPUT_DIR/hapY_reads.fasta") sequences"

# Extract unphased reads and add to BOTH haplotype assemblies.
# Standard practice in haplotype-resolved assembly — see doi:10.1186/s13059-021-02430-y.
# Unphased reads cannot be assigned to a haplotype but contain sequence information
# needed for complete assembly. Adding them to both ensures neither haplotype
# assembly is missing coverage in unphased regions (e.g. pseudoautosomal regions).
#echo "[6] Extracting unphased reads..."
 
# All phased read names from haplotag TSV
#awk 'NR>1 {print $5}' "$OUTPUT_DIR/hifi_haplotag.tsv" | sort -u \
#    > "$OUTPUT_DIR/all_phased_readnames.txt"
 
# All mapped read names from HiFi BAM
#samtools view -@ "$THREADS" -F 4 "$OUTPUT_DIR/hifi_to_ref.bam" | \
#    cut -f1 | sort -u > "$OUTPUT_DIR/all_readnames.txt"
 
# Unphased = mapped but not in haplotag TSV
#comm -23 \
#    "$OUTPUT_DIR/all_readnames.txt" \
#    "$OUTPUT_DIR/all_phased_readnames.txt" \
#    > "$OUTPUT_DIR/unphased_readnames.txt"
 
#echo "    Unphased reads: $(wc -l < "$OUTPUT_DIR/unphased_readnames.txt")"
 
#samtools view -@ "$THREADS" -b \
#    -N "$OUTPUT_DIR/unphased_readnames.txt" \
#    "$OUTPUT_DIR/hifi_to_ref.bam" \
#    | samtools fasta -@ "$THREADS" - \
#    > "$OUTPUT_DIR/unphased_reads.fasta"
 
# Append unphased reads to both haplotype FASTAs
#cat "$OUTPUT_DIR/unphased_reads.fasta" >> "$OUTPUT_DIR/hapX_reads.fasta"
#cat "$OUTPUT_DIR/unphased_reads.fasta" >> "$OUTPUT_DIR/hapY_reads.fasta"
 
#echo "    hapX total: $(grep -c '^>' "$OUTPUT_DIR/hapX_reads.fasta") sequences"
#echo "    hapY total: $(grep -c '^>' "$OUTPUT_DIR/hapY_reads.fasta") sequences"
#echo "[6] Unphased reads added to both haplotypes. Done."

# Append HERRO-corrected reads to both haplotype assemblies.
# HERRO reads are HiFi-quality but cannot be phased (no base qualities)
# so they are added to both haplotypes, same as unphased HiFi reads.
#if [[ -f "$HERRO" ]]; then
#    echo "    Appending HERRO-corrected reads to both haplotypes..."
#    cat "$HERRO" >> "$OUTPUT_DIR/hapX_reads.fasta"
#    cat "$HERRO" >> "$OUTPUT_DIR/hapY_reads.fasta"
#fi
 
#echo "    hapX final: $(grep -c '^' "$OUTPUT_DIR/hapX_reads.fasta") sequences"
#echo "    hapY final: $(grep -c '^' "$OUTPUT_DIR/hapY_reads.fasta") sequences"

# ---------- STEP 7: Assemble hap-X ----------
#echo "[7] Assembling hap-X with hifiasm..."
# ONT reads (if available) are passed via --ul as they are a different technology.
#ONT_ARGS=()
#[[ -n "${ONT:-}" && -f "$ONT" ]] && ONT_ARGS=(--ul "$ONT")

#"$HiFiasm" -o "$OUTPUT_DIR/hapX.asm" -t "$THREADS" \
#    "${ONT_ARGS[@]}" \
#    "$OUTPUT_DIR/hapX_reads.fasta" 

# Convert hifiasm GFA output to FASTA
#awk '/^S/{print ">"$2; print $3}' \
#    "$OUTPUT_DIR/hapX.asm.bp.p_ctg.gfa" > "$OUTPUT_DIR/hapX.asm.fa"
#echo "[7] Done."

# ---------- STEP 8: Assemble hap-Y ----------
#echo "[8] Assembling hap-Y with hifiasm..."
# ONT_ARGS already set in Step 7
#"$HiFiasm" -o "$OUTPUT_DIR/hapY.asm" -t "$THREADS" \
#    "${ONT_ARGS[@]}" \
#    "$OUTPUT_DIR/hapY_reads.fasta" 

#awk '/^S/{print ">"$2; print $3}' \
#    "$OUTPUT_DIR/hapY.asm.bp.p_ctg.gfa" > "$OUTPUT_DIR/hapY.asm.fa"
#echo "[8] Done."

# ---------- STEP 9: Index haplotype assemblies ----------
#ml SAMtools/1.22-GCC-13.3.0

#echo "[9] Indexing haplotype assemblies..."
#samtools faidx -@ "$THREADS" "$OUTPUT_DIR/hapX.asm.fa"
#samtools faidx -@ "$THREADS" "$OUTPUT_DIR/hapY.asm.fa"
#echo "[9] Done."

# ---------- STEP 10: Combine haplotypes as diploid reference ----------
#echo "[10] Combining hap-X and hap-Y into diploid reference..."
# Add haplotype prefix to contig names to avoid duplicate sequence names
# when both assemblies use the same hifiasm naming (ptg000001l etc.)
#sed 's/^>/>hapX_/' "$OUTPUT_DIR/hapX.asm.fa" > "$OUTPUT_DIR/hapX.asm.renamed.fa"
#sed 's/^>/>hapY_/' "$OUTPUT_DIR/hapY.asm.fa" > "$OUTPUT_DIR/hapY.asm.renamed.fa"
#cat "$OUTPUT_DIR/hapX.asm.renamed.fa" "$OUTPUT_DIR/hapY.asm.renamed.fa" > "$OUTPUT_DIR/diploid_ref.fa"
#samtools faidx -@ "$THREADS" "$OUTPUT_DIR/diploid_ref.fa"
#echo "    hapX contigs: $(grep -c '^>' "$OUTPUT_DIR/hapX.asm.renamed.fa")"
#echo "    hapY contigs: $(grep -c '^>' "$OUTPUT_DIR/hapY.asm.renamed.fa")"
#echo "    Total diploid contigs: $(grep -c '^>' "$OUTPUT_DIR/diploid_ref.fa")"
#echo "[10] Done."

# ---------- STEP 11: Map Hi-C reads to each haplotype assembly separately ----------
# Uses chromap (much faster than bwa-mem2 for Hi-C) with HapHiC quality filter.
# chromap is called from its own conda env via full path to avoid conflicts with
# the haphic env which is activated for the HapHiC filter step.
# chromap has a 2.1B minimizer limit which the 26Gb diploid reference exceeds.
# Solution: map Hi-C reads separately to hapX and hapY assemblies (~13Gb each),
# then use the haplotype-specific BAMs directly for scaffolding in Step 13.
# Step 12 (haplotype assignment) is simplified — reads mapped to hapX go to hapX,
# reads mapped to hapY go to hapY.
#
# Note: WORKDIR for chromap outputs is set to OUTPUT_DIR for consistency.

#CHROMAP="$CONDA_BASE/envs/chromap/bin/chromap"
#HAPHIC="/crex/proj/snic2021-6-151/private/scripts/HapHiC"
##DIPLOID_REF="$OUTPUT_DIR/diploid_ref.fa"
#HAPX_REF="$OUTPUT_DIR/hapX.asm.renamed.fa"
#HAPY_REF="$OUTPUT_DIR/hapY.asm.renamed.fa"
#WORKDIR="$OUTPUT_DIR/hic_diploid"
#mkdir -p "$WORKDIR/sort_tmp"
 
#[[ -f "$HAPX_REF" ]] || { echo "ERROR: hapX reference not found: $HAPX_REF" >&2; exit 1; }
#[[ -f "$HAPY_REF" ]] || { echo "ERROR: hapY reference not found: $HAPY_REF" >&2; exit 1; }
#[[ -x "$CHROMAP" ]]  || { echo "ERROR: chromap not found: $CHROMAP" >&2; exit 1; }
#for f in "${HIC_R1_FILES[@]}" "${HIC_R2_FILES[@]}"; do
#    [[ -f "$f" ]] || { echo "ERROR: Hi-C read file missing: $f" >&2; exit 1; }
#done
 
#R1_CSV=$(IFS=,; echo "${HIC_R1_FILES[*]}")
#R2_CSV=$(IFS=,; echo "${HIC_R2_FILES[*]}")
 
#echo "[11] Started $(date) on $(hostname), $THREADS threads"

# ── Map Hi-C to hapX ─────────────────────────────────────────────────────────
#echo "[11] Building chromap index for hapX..."
#HAPX_INDEX="$WORKDIR/hapX.index"
#if [[ ! -f "$HAPX_INDEX" || "$HAPX_REF" -nt "$HAPX_INDEX" ]]; then
#    "$CHROMAP" -i -w 14 -r "$HAPX_REF" -o "$HAPX_INDEX" -t "$THREADS"
#fi
 
#echo "[11] Aligning Hi-C reads to hapX..."
#if [[ ! -f "$WORKDIR/hapX_HiC.bam" ]]; then
#    "$CHROMAP" \
#	    --preset hic \
#	    -w 14 \
#	    --low-mem \
#	    -r "$HAPX_REF" \
#	    -x "$HAPX_INDEX" \
#	    --remove-pcr-duplicates \
#	    -1 "$R1_CSV" \
#	    -2 "$R2_CSV" \
#	    --SAM \
#	    -o "$WORKDIR/hapX_HiC.unsorted.sam" \
#	    -t "$THREADS"

#    ml SAMtools/1.22-GCC-13.3.0
#    samtools view -bh -@ "$THREADS" -F 3340 "$WORKDIR/hapX_HiC.unsorted.sam" -o "$WORKDIR/hapX_HiC.unsorted.bam"
#    rm "$WORKDIR/hapX_HiC.unsorted.sam"
 
#    samtools sort -@ "$THREADS" -n -m 2G -T "$WORKDIR/sort_tmp/hapX" -o "$WORKDIR/hapX_HiC.bam" "$WORKDIR/hapX_HiC.unsorted.bam"
#    rm "$WORKDIR/hapX_HiC.unsorted.bam"
#fi
 
#echo "[11] Filtering hapX Hi-C BAM (MAPQ≥1, NM<3)..."
#if [[ ! -f "$WORKDIR/hapX_HiC.filtered.bam" ]]; then
#    source "${CONDA_BASE}/bin/activate"
#    conda activate haphic
    # filter_bam.py: MAPQ>=1, NM<3 (removes pairs with >=3 mismatches per end)
    # Input BAM must NOT be coordinate-sorted — chromap output is unsorted/name-sorted
#    python "$HAPHIC/utils/filter_bam.py" \
#	    "$WORKDIR/hapX_HiC.bam" 1 \
#	    --NM 3 \
#	    --remove_singletons \
#	    --threads "$THREADS" | samtools view -b -@ "$THREADS" -o "$WORKDIR/hapX_HiC.filtered.bam"
#    conda deactivate
#fi
 
# ── Map Hi-C to hapY ─────────────────────────────────────────────────────────
#echo "[11] Building chromap index for hapY..."
#HAPY_INDEX="$WORKDIR/hapY.index"
#if [[ ! -f "$HAPY_INDEX" || "$HAPY_REF" -nt "$HAPY_INDEX" ]]; then
#    "$CHROMAP" -i -w 14 -r "$HAPY_REF" -o "$HAPY_INDEX" -t "$THREADS"
#fi
 
#echo "[11] Aligning Hi-C reads to hapY..."
#if [[ ! -f "$WORKDIR/hapY_HiC.bam" ]]; then
#    "$CHROMAP" \
#	    --preset hic \
#	    -w 14 \
#	    --low-mem \
#	    -r "$HAPY_REF" \
#	    -x "$HAPY_INDEX" \
#	    --remove-pcr-duplicates \
#	    -1 "$R1_CSV" \
#	    -2 "$R2_CSV" \
#	    --SAM \
#	    -o "$WORKDIR/hapY_HiC.unsorted.sam" \
#	    -t "$THREADS"
    
#    ml SAMtools/1.22-GCC-13.3.0
#    samtools view -bh -@ "$THREADS" -F 3340 "$WORKDIR/hapY_HiC.unsorted.sam" -o "$WORKDIR/hapY_HiC.unsorted.bam"
#    rm "$WORKDIR/hapY_HiC.unsorted.sam"
 
#    samtools sort -@ "$THREADS" -n -m 2G -T "$WORKDIR/sort_tmp/hapY" -o "$WORKDIR/hapY_HiC.bam" "$WORKDIR/hapY_HiC.unsorted.bam"
#    rm "$WORKDIR/hapY_HiC.unsorted.bam"
#fi
 
#echo "[11] Filtering hapY Hi-C BAM (MAPQ≥1, NM<3)..."
#if [[ ! -f "$WORKDIR/hapY_HiC.filtered.bam" ]]; then
#    source "${CONDA_BASE}/bin/activate"
#    conda activate haphic
    # filter_bam.py: MAPQ>=1, NM<3 (removes pairs with >=3 mismatches per end)
    # Input BAM must NOT be coordinate-sorted — chromap output is unsorted/name-sorted
#    python "$HAPHIC/utils/filter_bam.py" \
#	    "$WORKDIR/hapY_HiC.bam" 1 \
#	    --NM 3 \
#	    --remove_singletons \
#	    --threads "$THREADS" | samtools view -b -@ "$THREADS" -o "$WORKDIR/hapY_HiC.filtered.bam"
#    conda deactivate
#fi

#echo "[11] Done."

# ---------- STEP 12: Prepare Hi-C BAMs for scaffolding ----------
# Since Hi-C reads were mapped separately to hapX and hapY in Step 11,
# no haplotype assignment is needed here. Just coordinate-sort and index
# the filtered BAMs for YAHS input.
#ml SAMtools/1.22-GCC-13.3.0
 
#echo "[12] Coordinate-sorting and indexing hapX Hi-C BAM for YAHS..."
#samtools sort -@ "$THREADS" -m 2G -o "$OUTPUT_DIR/hapX_hic.sort.bam" "$HAPX_HIC_BAM"
#samtools index -c -@ "$THREADS" "$OUTPUT_DIR/hapX_hic.sort.bam"
 
#echo "[12] Coordinate-sorting and indexing hapY Hi-C BAM for YAHS..."
#samtools sort -@ "$THREADS" -m 2G -o "$OUTPUT_DIR/hapY_hic.sort.bam" "$HAPY_HIC_BAM"
#samtools index -c -@ "$THREADS" "$OUTPUT_DIR/hapY_hic.sort.bam"
 
#echo "[12] Done."

# ---------- STEP 13: Scaffold hap-X and hap-Y using YAHS ----------
# NOTE: Verify the restriction enzyme(s) for your Hi-C library:
#   DpnII / MboI  → -e GATC
#   Arima 2-enzyme → -e GATC,GANTC
#   Arima 4-enzyme → -e GATC,GANTC,CTNAG,TTAA
#
# YAHS limit: max 45,000 contigs. hapX=41,675 (OK), hapY=48,732 (exceeds limit).
# Use -l to exclude short contigs from scaffolding for hapY.
# Set HAPY_MIN_LEN to the length cutoff that reduces hapY to <45,000 contigs.
# Find cutoffs with:
#ml SAMtools/1.22-GCC-13.3.0
#samtools faidx "$OUTPUT_DIR/hapX.asm.renamed.fa"
#samtools faidx "$OUTPUT_DIR/hapY.asm.renamed.fa"
#awk '{print $2}' "$OUTPUT_DIR/hapX.asm.renamed.fa.fai" | \
#    sort -rn | \
#    awk '{n++; if(n==40000) print $1"bp"}'
#awk '{print $2}' "$OUTPUT_DIR/hapY.asm.renamed.fa.fai" | \
#    sort -rn | \
#    awk '{n++; if(n==44000 || n==45000) print "rank "n": ",$1"bp"}'
HAPX_MIN_LEN=18171  # keeps top 40,000 contigs; buffer for ~3,269 error correction breaks
HAPY_MIN_LEN=26542  # keeps top 40,000 contigs; buffer for error correction breaks (hapY has 48,732; limit is 45,000)

WORKDIR="$OUTPUT_DIR/hic_diploid"
HAPX_REF="$OUTPUT_DIR/hapX.asm.renamed.fa"
HAPY_REF="$OUTPUT_DIR/hapY.asm.renamed.fa"
HAPX_HIC_BAM="$WORKDIR/hapX_HiC.filtered.bam"
HAPY_HIC_BAM="$WORKDIR/hapY_HiC.filtered.bam"

echo "[13] Scaffolding hap-X with YAHS..."
"$YAHSDIR/yahs" \
	"$HAPX_REF" \
	"$HAPX_HIC_BAM" \
	-e GATC \
	--telo-motif AACCT \
	-l "$HAPX_MIN_LEN" \
	-o "$OUTPUT_DIR/hapX_scaffolded"

echo "[13] Scaffolding hap-Y with YAHS..."
"$YAHSDIR/yahs" \
	"$HAPY_REF" \
	"$HAPY_HIC_BAM" \
	-e GATC \
	--telo-motif AACCT \
	-l "$HAPY_MIN_LEN" \
	-o "$OUTPUT_DIR/hapY_scaffolded"

echo "[13] Done." 

# ---------- STEP 14: Assemly stats ----------
ml Perl/5.40.2-GCCcore-14.3.0
echo "[$(date +%T)] Running Stats for hapX_scaffolded.fa: assemblathon_stats_updated.pl..."
perl -I /crex/proj/snic2021-6-151/private/scripts \
     /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl \
     "$OUTPUT_DIR/hapX_scaffolded_scaffolds_final.fa" > "$OUTPUT_DIR/hapX_scaffolded_scaffolds_final.fa.stats"

echo "[$(date +%T)] Running Stats for hapY_scaffolded.fa: assemblathon_stats_updated.pl..."
perl -I /crex/proj/snic2021-6-151/private/scripts \
     /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl \
     "$OUTPUT_DIR/hapY_scaffolded_scaffolds_final.fa" > "$OUTPUT_DIR/hapY_scaffolded_scaffolds_final.fa.stats"

echo "======================================================"
echo "Pipeline complete! Outputs are in: $OUTPUT_DIR"
echo "  Hap-X scaffolded: $OUTPUT_DIR/hapX_scaffolded_scaffolds_final.fa"
echo "  Hap-Y scaffolded: $OUTPUT_DIR/hapY_scaffolded_scaffolds_final.fa"
echo "======================================================"



