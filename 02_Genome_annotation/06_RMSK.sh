#!/bin/bash -l
#SBATCH -J RMSKZPdec
#SBATCH -o RMSK_%j.output
#SBATCH -e RMSK_%j.error
#SBATCH --mail-user opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 10-00:00:00      
#SBATCH -A uppmax2025-2-421
#SBATCH -p pelle
#SBATCH --cpus-per-task=24 
#SBATCH --mem=300G 

set -euo pipefail

THREADS=${SLURM_CPUS_PER_TASK:-1}

# ─── Paths ────────────────────────────────────────────────────────────────────

FASTA_GZ="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/YaHS_HiC_scaffolding/HiFi_ONT_primary_purge_dups_1_sca1/out_JBAT.FINAL.reordered.renamed.fa"
FASTA="${FASTA_GZ%.gz}"
BASENAME=$(basename "$FASTA")

RMSK="/crex/proj/snic2021-6-151/private/scripts/Dfam_TE_Tools"
SIF="$RMSK/dfam-tetools-latest.sif"

# Use real paths to avoid /proj symlink issues with Singularity
REALWD=$(pwd -P)
GENOME_DIR=$(dirname "$FASTA")

# Copy library to working dir (only if not already there)
LIB_SRC="/crex/proj/snic2021-6-151/nobackup/private/Octavio/SatDNAgrasshoopers/Orthoptera_MMseqs2RepeatLib/Orthoptera_clustered_rep_seq.fasta"
LIB="${REALWD}/Orthoptera_clustered_rep_seq.fasta"
[[ -f "$LIB" ]] || cp "$LIB_SRC" "$LIB"

GENOME_SIZE=11217591582

# Derived output names
ALIGN="${REALWD}/${BASENAME}.align"
DIVSUM="${ALIGN}.divsum"
ALIGN_DIV="${ALIGN}_with_div"
LANDSCAPE="${DIVSUM}.html"
KIMURA="${DIVSUM}.genome.Kimura.distance"

# Bind: working dir + genome dir, both using real /crex paths
BIND="-B ${REALWD}:${REALWD} -B ${GENOME_DIR}:${GENOME_DIR}"

# ─── Helpers ──────────────────────────────────────────────────────────────────

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die() { log "ERROR: $*" >&2; exit 1; }

# ─── Sanity checks ────────────────────────────────────────────────────────────

[[ -f "$FASTA_GZ" || -f "$FASTA" ]] || die "Neither $FASTA_GZ nor $FASTA found."
[[ -f "$SIF"      ]] || die "Singularity image not found: $SIF"
[[ -f "$LIB"      ]] || die "Repeat library not found: $LIB"
command -v singularity &>/dev/null || die "singularity not in PATH."
command -v pigz        &>/dev/null || die "pigz not in PATH."

# ─── 1. Decompress genome ─────────────────────────────────────────────────────

if [[ ! -f "$FASTA" ]]; then
    log "Decompressing genome with pigz ($THREADS threads)..."
    pigz -dk -p "$THREADS" "$FASTA_GZ"
    log "Decompression done: $FASTA"
else
    log "Genome already decompressed: $FASTA"
fi

# ─── 2. RepeatMasker ──────────────────────────────────────────────────────────

log "Starting RepeatMasker..."
singularity exec $BIND "$SIF" \
        RepeatMasker \
        -pa  "$THREADS" \
	-dir "$REALWD" \
        -a -xsmall -gccalc -norna -lcambig \
        -lib "$LIB" \
        "$FASTA"

rm -f "$LIB"
log "RepeatMasker finished."

# ─── 3. calcDivergenceFromAlign ───────────────────────────────────────────────

[[ -f "$ALIGN" ]] || die ".align file not found after RepeatMasker: $ALIGN"

log "Running calcDivergenceFromAlign..."
singularity exec $BIND "$SIF" \
        calcDivergenceFromAlign.pl \
        -s "$DIVSUM" \
        -a "$ALIGN_DIV" \
        "$ALIGN"
log "calcDivergenceFromAlign finished."

# ─── 4. createRepeatLandscape ─────────────────────────────────────────────────

[[ -f "$DIVSUM" ]] || die ".divsum file not found: $DIVSUM"

log "Creating repeat landscape..."
singularity exec $BIND "$SIF" \
        createRepeatLandscape.pl \
        -div "$DIVSUM" \
        -g   "$GENOME_SIZE" \
    > "$LANDSCAPE"
log "Repeat landscape written to $LANDSCAPE"

# ─── 5. Extract Kimura distance table ────────────────────────────────────────

log "Extracting Kimura distance table..."
tail -n 72 "$DIVSUM" > "$KIMURA"
log "Kimura distance table written to $KIMURA"

log "All steps completed successfully."


