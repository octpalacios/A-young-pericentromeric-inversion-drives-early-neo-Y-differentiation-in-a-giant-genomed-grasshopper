#!/bin/bash -l 
#SBATCH -J TEtrimmerPdec 
#SBATCH -o TEtrimmer.%j.output 
#SBATCH -e TEtrimmer.%j.error 
#SBATCH --mail-user opalacios7@gmail.com 
#SBATCH --mail-type=ALL 
#SBATCH -t 01-20:00:00                   
#SBATCH -A uppmax2025-2-6
#SBATCH -p node               
#SBATCH --cpus-per-task=20
#SBATCH --mem=120G

set -euo pipefail

echo "[$(date)] Job started on $HOSTNAME"

# Resources
THREADS=${SLURM_CPUS_PER_TASK:-1}

# Paths
SIF="/crex/proj/snic2021-6-151/private/scripts/TEtrimmer/tetrimmer_1.4.0--hdfd78af_0.sif"
TEtrimmer="/crex/proj/snic2021-6-151/private/scripts/TEtrimmer/TEtrimmer/tetrimmer/TEtrimmer.py"
PFAM="/crex/proj/snic2021-6-151/private/scripts/TEtrimmer"

# Input FASTA (compressed or decompressed)
FASTA_BASE="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/YaHS_HiC_scaffolding/HiFi_ONT_primary_purge_dups_1_sca1/out_JBAT.FINAL.reordered.renamed.fa"
WORKDIR="$(dirname "$FASTA_BASE")"

if [[ -f "${FASTA_BASE}.gz" ]]; then
    FASTA_GZ="${FASTA_BASE}.gz"
    FASTA="${FASTA_BASE}"
    if [[ ! -f "$FASTA" ]]; then
        echo "[$(date)] Decompressing genome with pigz..."
        pigz -dk -p "${THREADS:-4}" "$FASTA_GZ"
    fi
elif [[ -f "$FASTA_BASE" ]]; then
    FASTA="$FASTA_BASE"
    echo "[$(date)] Genome FASTA already decompressed: $FASTA"
else
    echo "[$(date)] ERROR: No FASTA file found (neither .fa nor .fa.gz)"
    exit 1
fi

# Input Pdec HiTE library 
HiTELib="/crex/proj/snic2021-6-151/nobackup/private/Octavio/SatDNAgrasshoopers/Pdechambrei/HiTE/HiTE_out/confident_TE.cons.fa"
SCRIPT_DIR="/crex/proj/snic2021-6-151/private/scripts"  # Script directory
TELIB="Pdec1.0_HiTE1.0.renamed.lib.fa"                      # Output file

# Rename TE library headers
echo "[$(date)] Renaming TE library..."
sed 's/^>/&Pdec-/' "$HiTELib" > "$TELIB"
echo "[$(date)] Renamed TE library saved to: $TELIB"

# Output WORKDIR for TEtrimmer
OUTWORKDIR="/crex/proj/snic2021-6-151/nobackup/private/Octavio/SatDNAgrasshoopers/Pdechambrei/TEtrimmer"
TEtrimmerOutName="TEtrimmerOut"

# Run TEtrimmer
echo "[$(date)] Running TEtrimmer..."
singularity exec --writable-tmpfs \
 --bind "$OUTWORKDIR" \
 --bind "$PFAM:/pfam" \
 "$SIF" \
python "$TEtrimmer" \
 -i "$TELIB"  \
 -g "$FASTA" \
 -o "$TEtrimmerOutName" \
 --pfam_dir /pfam \
 -t "$THREADS" \
 --classify_all \
 --continue_analysis

# Remove the FASTA '.fa' file from WORKDIR
#rm $FASTA

# Cleanup
echo "[$(date)] Cleaning up..."
rm -f $TELIB

echo "[$(date)] Job finished successfully."


