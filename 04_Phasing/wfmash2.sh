#!/bin/bash -l
#SBATCH -J wfmash
#SBATCH -o wfmash.output
#SBATCH -e wfmash.error
#SBATCH --mail-user opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 00-03:00:00
#SBATCH -A uppmax2025-2-421
#SBATCH -p pelle
#SBATCH --cpus-per-task=32
#SBATCH --mem=500G

set -euo pipefail
trap 'echo "[ERROR] Script failed at line $LINENO" 1>&2' ERR

THREADS=${SLURM_CPUS_PER_TASK:-1}
CONDA_BASE="/proj/gimenezlab/backup/private/scripts/miniconda3"

# ---------- INPUT FILES ----------
REF="/proj/gimenezlab/private/nobackup/private/Octavio/SatDNAgrasshoopers/Pdechambrei/RMSK/out_JBAT.FINAL.reordered.renamed.fa.masked"
HAPX="/proj/gimenezlab/private/nobackup/private/Octavio/P_dechambrei/Phasing/phasing_pipeline_output/hapX_scaffolded_scaffolds_final.fa"
HAPY="/proj/gimenezlab/private/nobackup/private/Octavio/P_dechambrei/Phasing/phasing_pipeline_output/hapY_out_JBAT.FINAL.fa" 

# ---------- OUTPUT FILES ----------
OUTDIR="/proj/gimenezlab/private/nobackup/private/Octavio/P_dechambrei/Phasing/phasing_pipeline_output/wfmash_synteny"
mkdir -p "$OUTDIR"

# ── Step 1: Extract sequences ─────────────────────────────────────────────────
#echo "[1] Extracting sequences..."

# neo-X from masked reference
#ml SAMtools/1.22.1-GCC-13.3.0 VCFtools/0.1.17-GCC-13.3.0
#samtools faidx -@ "$THREADS" "$REF" chr_neo-X | bgzip -@ "$THREADS" -o "$OUTDIR/neoX_ref.fa.gz"
#samtools faidx -@ "$THREADS" "$OUTDIR/neoX_ref.fa.gz"

# HapX scaffold_3
#samtools faidx -@ "$THREADS" "$HAPX" scaffold_3 | bgzip -@ "$THREADS" -o "$OUTDIR/hapX_scaffold_3.fa.gz"
#samtools faidx -@ "$THREADS" "$OUTDIR/hapX_scaffold_3.fa.gz"

# HapY scaffold_3
#samtools faidx -@ "$THREADS" "$HAPY" scaffold_3 | bgzip -@ "$THREADS" -o "$OUTDIR/hapY_scaffold_3.fa.gz"
#samtools faidx -@ "$THREADS" "$OUTDIR/hapY_scaffold_3.fa.gz"
#ml purge

#echo "[1] Done."
#echo "    neoX_ref.fa.gz:         $(grep -c '^>' "$OUTDIR/neoX_ref.fa.gz") sequence(s)"
#echo "    hapX_scaffold_3.fa.gz:  $(grep -c '^>' "$OUTDIR/hapX_scaffold_3.fa.gz") sequence(s)"
#echo "    hapY_scaffold_3.fa.gz:  $(grep -c '^>' "$OUTDIR/hapY_scaffold_3.fa.gz") sequence(s)"

# ── Step 1: Align with wfmash ─────────────────────────────────────────────────
source "${CONDA_BASE}/bin/activate"
conda activate wfmash

#echo "[1] Aligning hapX scaffolds 3 (the neo-Y/autosomal part) to neo-X reference (need -mem=400G)..."
#wfmash \
#    -t "$THREADS" \
#    -p 85 \
#    -B "$SNIC_TMP" \
#    "$OUTDIR/neoX_ref.fa.gz" \
#    "$OUTDIR/hapX_scaffold_3.fa.gz" \
#    > "$OUTDIR/hapX_scaffold_3_vs_neoX.paf"
#echo "[1] Done."

#echo "[2] Aligning hapY scaffolds 3 (the neo-Y/autosomal part) to neo-X reference (--mem=500G)..."
#wfmash \
#    -t "$THREADS" \
#    -p 85 \
#    -B "$SNIC_TMP" \
#    "$OUTDIR/neoX_ref.fa.gz" \
#    "$OUTDIR/hapY_scaffold_3.fa.gz" \
#    > "$OUTDIR/hapY_scaffold_3_vs_neoX.paf"
#echo "[2] Done."

#echo "  wfmash pipeline completed."
#echo "  hapX PAF: $OUTDIR/hapX_scaffold_3_vs_neoX.paf"
#echo "  hapY PAF: $OUTDIR/hapY_scaffold_3_vs_neoX.paf"

# Based on alignments
# $OUTDIR/hapX_scaffold_3.fa.gz is the neo-Y
# $OUTDIR/hapY_scaffold_3.fa.gz is the XR
# So they need to be renaming accordingly:
# echo "[3] Rename hapX scaffold_3 → hapY_scaffold_3neoY (this is the neo-Y)..." 
#for f in "$OUTDIR"/hapX_scaffold_3.fa.gz{,.fai,.gzi}; do
#    mv "$f" "${f/hapX_scaffold_3/hapY_scaffold_3neoY}"
#done
#mv "$OUTDIR/hapX_scaffold_3_vs_neoX.paf" "$OUTDIR/hapY_scaffold_3neoY_vs_neoX.paf"
# echo "[3] Done."

# echo "[4] Rename hapY scaffold_3 → hapX_scaffold_3XR (this is the neo-XR haplotype)..."
#for f in "$OUTDIR"/hapY_scaffold_3.fa.gz{,.fai,.gzi}; do
#    mv "$f" "${f/hapY_scaffold_3/hapX_scaffold_3XR}"
#done
#mv "$OUTDIR/hapY_scaffold_3_vs_neoX.paf" "$OUTDIR/hapX_scaffold_3XR_vs_neoX.paf"
# echo "[4] Done."

#echo "[5] Align the hap neo-Y to hap XR..."
#echo "[5a] Rename hapX_scaffold_3XR.fa.gz header to distinguish it..."
#ml SAMtools/1.22.1-GCC-13.3.0 VCFtools/0.1.17-GCC-13.3.0
#zcat "$OUTDIR/hapX_scaffold_3XR.fa.gz" | \
#    sed 's/^>scaffold_3/>hapXR_scaffold_3/' | \
#    bgzip -@ "$THREADS" -o "$OUTDIR/hapX_scaffold_3XR.renamed.fa.gz"
#samtools faidx -@ "$THREADS" "$OUTDIR/hapX_scaffold_3XR.renamed.fa.gz"
#ml purge
#echo "[5a] done."

#echo "[5b] Now align — wfmash will see different names and not skip..."
#source "${CONDA_BASE}/bin/activate"
#conda activate wfmash
#wfmash \
#    -t "$THREADS" \
#    -p 85 \
#    -B "$SNIC_TMP" \
#    "$OUTDIR/hapX_scaffold_3XR.renamed.fa.gz" \
#    "$OUTDIR/hapY_scaffold_3neoY.fa.gz" \
#    > "$OUTDIR/hapX_scaffold_3XR_vs_hapY_scaffold_3neoY.paf"

#echo "[5b] Done."
#echo "PAF: $OUTDIR/hapX_scaffold_3XR_vs_hapY_scaffold_3neoY.paf"
#conda deactivate

echo "[6] Full length hapX (XR + XL)..." 
HAPXRXL="/proj/gimenezlab/private/nobackup/private/Octavio/P_dechambrei/Phasing/phasing_pipeline_output/hapY_out_JBAT2.FINAL.fa"
neoY="$OUTDIR/hapY_scaffold_3neoY.fa.gz"

echo "[6a] Extracting and renaming scaffold_3 from full hapX (XRXL)..."
ml SAMtools/1.22.1-GCC-13.3.0 VCFtools/0.1.17-GCC-13.3.0
samtools faidx -@ "$THREADS" "$HAPXRXL" scaffold_3 \
	| sed 's/^>scaffold_3/>hapXRXL_scaffold_3/' \
	| bgzip -@ "$THREADS" -o "$OUTDIR/hapX_scaffold_3XRXL.renamed.fa.gz"
samtools faidx -@ "$THREADS" "$OUTDIR/hapX_scaffold_3XRXL.renamed.fa.gz"
ml purge
echo "[6a] Done."

echo "[6b] Aligning full hapX scaffold_3 (XRXL) vs neo-Y..."
source "${CONDA_BASE}/bin/activate"
conda activate wfmash
wfmash \
    -t "$THREADS" \
    -p 85 \
    -B "$SNIC_TMP" \
    "$OUTDIR/hapX_scaffold_3XRXL.renamed.fa.gz" \
    "$OUTDIR/hapY_scaffold_3neoY.fa.gz" \
    > "$OUTDIR/hapX_scaffold_3XRXL_vs_hapY_scaffold_3neoY.paf"

conda deactivate
echo "[6b] Done."
echo "PAF: $OUTDIR/hapY_scaffold_3neoY_vs_hapX_scaffold_3XRXL.paf"



